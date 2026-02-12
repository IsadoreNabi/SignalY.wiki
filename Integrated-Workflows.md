# Integrated Workflows

## The `signal_analysis()` Orchestrator

`signal_analysis()` is SignalY's master function. It runs any combination of the seven available methods on a single dataset, generates cross-method interpretations, and returns a unified S3 object with `print`, `summary`, and `plot` methods.

### Basic Usage

```r
result <- signal_analysis(
  data = data,
  y_formula = "Y",
  methods = c("wavelet", "emd", "pca", "dfm", "unitroot"),
  verbose = TRUE
)
```

### Full Signature

```r
signal_analysis(
  data,                        # Data frame
  y_formula,                   # Character: name of the response variable in data
  time_var = NULL,             # Optional time variable name
  group_var = NULL,            # Optional grouping variable name
  methods = "all",             # Character vector or "all" for all 7 methods
  filter_config = list(),      # List of wavelet/EMD/HPGC overrides
  horseshoe_config = list(),   # List of Horseshoe parameter overrides
  pca_config = list(),         # List of PCA parameter overrides
  dfm_config = list(),         # List of DFM parameter overrides
  unitroot_tests = "all",      # Which unit root tests to run
  na_action = "interpolate",   # "interpolate", "omit", or "fail"
  standardize = TRUE,          # Standardize predictors
  first_difference = FALSE,    # First-difference Y before filtering
  verbose = TRUE,
  seed = NULL                  # Reproducibility seed
)
```

### Available Methods

| Method Key | Function Called | Requires |
|-----------|---------------|----------|
| `"wavelet"` | `filter_wavelet()` | `waveslim` |
| `"emd"` | `filter_emd()` | `EMD` |
| `"hpgc"` | `filter_hpgc()` | Base R (no CmdStan) |
| `"horseshoe"` | `fit_horseshoe()` | `cmdstanr` + CmdStan |
| `"pca"` | `pca_bootstrap()` | Base R |
| `"dfm"` | `estimate_dfm()` | Base R |
| `"unitroot"` | `test_unit_root()` | `urca` |

### Configuration Overrides

Each sub-method accepts a configuration list that overrides its defaults:

```r
result <- signal_analysis(
  data = data,
  y_formula = "Y",
  methods = c("wavelet", "pca", "dfm"),
  filter_config = list(
    wavelet_filter = "d4",       # Change wavelet family
    wavelet_J = 3,               # Change decomposition depth
    wavelet_levels = c(2, 3)     # Change detail levels
  ),
  pca_config = list(
    n_components = 5,            # Extract 5 components
    n_boot = 100,                # 100 bootstrap replications
    rotation = "varimax"
  ),
  dfm_config = list(
    max_factors = 8,             # Consider up to 8 factors
    ic = "IC1"                   # Use IC1 criterion
  )
)
```

### Output Structure

```r
result$y                 # Response vector used
result$X                 # Predictor matrix used
result$filters$wavelet   # filter_wavelet() result
result$filters$emd       # filter_emd() result
result$filters$hpgc      # filter_hpgc() result (if requested)
result$horseshoe         # fit_horseshoe() result (if requested)
result$pca               # pca_bootstrap() result (if requested)
result$dfm               # estimate_dfm() result (if requested)
result$unitroot          # test_unit_root() result (if requested)
result$interpretation    # Auto-generated cross-method interpretation
result$config            # Configuration used for each method
result$call              # Original function call
```

### S3 Methods

```r
print(result)            # Concise one-screen overview
summary(result)          # Detailed multi-section report
plot(result)             # Diagnostic plots for all active methods
plot(result, which = "filters")   # Only filter diagnostics
plot(result, which = "pca")       # Only PCA plots
```

---

## Automated Interpretation

`signal_analysis()` generates a structured interpretation that synthesizes findings across methods. The interpretation is accessible via `result$interpretation` and includes:

```r
result$interpretation$signal_characteristics
  $smoothness_interpretation     # "Smooth", "Moderately rough", etc.

result$interpretation$factor_structure
  $topology_interpretation       # "Concentrated", "Diffuse", etc.
  $pc1_entropy_normalized        # Normalized entropy of PC1 loadings
  $top_pc1_loadings              # Data frame of highest-loading variables
  $dfm_n_factors                 # Number of DFM factors selected

result$interpretation$persistence
  $interpretation                # Persistence regime description
  $persistence_type              # "stationary", "difference_stationary", etc.

result$interpretation$variable_selection
  $top_predictors                # Data frame of Horseshoe-selected variables

result$interpretation$overall_summary   # Integrated narrative summary
```

---

## Mixed Workflow: Select → Construct → Decompose

The most powerful use case chains column selection with decomposition. Here is the canonical mixed workflow:

```r
library(SignalY)
set.seed(42)

# ═══════════════════════════════════════════════════════════════
# STEP 1: Generate structured data (or load real data)
# ═══════════════════════════════════════════════════════════════
n <- 150; p <- 25
X <- matrix(rnorm(n * p), n, p)
colnames(X) <- paste0("X", 1:p)

# True structure: first 3 variables relevant, signal has embedded trend
true_weights <- c(1.0, 0.8, 0.6, rep(0, p - 3))
true_trend <- 0.03 * (1:n)
Y <- X %*% true_weights + true_trend + rnorm(n, 0, 0.3)

# ═══════════════════════════════════════════════════════════════
# STEP 2: Identify relevant variables via PCA
# ═══════════════════════════════════════════════════════════════
pca_result <- pca_bootstrap(X, n_components = 3, n_boot = 50, verbose = FALSE)

pc1_loadings_abs <- abs(pca_result$loadings[, 1])
top_vars <- names(sort(pc1_loadings_abs, decreasing = TRUE))[1:5]
cat("Top PC1 loaders:", paste(top_vars, collapse = ", "), "\n")
cat("True relevant in top 5:", sum(c("X1", "X2", "X3") %in% top_vars), "/ 3\n")

# ═══════════════════════════════════════════════════════════════
# STEP 3: Extract trend from the composite signal
# ═══════════════════════════════════════════════════════════════
wav <- filter_wavelet(as.vector(Y), wf = "la8", J = 4,
                      levels_to_combine = c(3, 4), verbose = FALSE)

cat("Trend recovery (S4 vs true):", round(cor(wav$smooth_level, true_trend), 4), "\n")

# ═══════════════════════════════════════════════════════════════
# STEP 4: Test stationarity of extracted cycle
# ═══════════════════════════════════════════════════════════════
ur_cycle <- test_unit_root(wav$trend, verbose = FALSE)
cat("Cycle stationarity:", ur_cycle$persistence_type, "\n")
```

---

## Batch Processing with `apply_to_columns()`

To apply any function (including SignalY filters) across all columns of a matrix:

```r
# Apply wavelet filter to each column of a matrix
X_filtered <- apply_to_columns(
  X,
  FUN = function(col) {
    result <- filter_wavelet(col, wf = "la8", J = 4, levels_to_combine = c(3, 4))
    result$trend  # Return only the cycle component
  },
  verbose = TRUE
)

# apply_to_columns preserves dimensions and column names
dim(X_filtered)  # Same as dim(X)
```

---

*Continue to [[Recovery Tests]] for the complete validation workflow →*
