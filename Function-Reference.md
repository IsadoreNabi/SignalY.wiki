# Function Reference

Complete reference for all exported functions in SignalY v1.1.1.

---

## Series Decomposition

### `filter_wavelet()`

MODWT wavelet decomposition using Daubechies filters.

```r
filter_wavelet(
  y,                          # Numeric vector
  wf = "la8",                 # Wavelet filter: "haar", "d4", "la8", "la16", etc.
  J = 4,                      # Decomposition depth (series must have length ≥ 2^J)
  boundary = "periodic",      # "periodic" or "reflection"
  levels_to_combine = c(3, 4),# Detail levels combined as $trend
  first_difference = FALSE,   # First-difference y before decomposition
  verbose = FALSE
)
```

**Returns** list: `trend`, `smooth_level`, `details`, `first_difference`, `diagnostics`.

### `filter_emd()`

Empirical Mode Decomposition into Intrinsic Mode Functions.

```r
filter_emd(
  y,                          # Numeric vector
  boundary = "periodic",      # "periodic", "symmetric", "none"
  max_imf = NULL,             # Max IMFs (NULL = auto)
  stop_rule = "type1",        # Sifting stop rule
  tol = NULL,                 # Sifting tolerance
  max_sift = 20,              # Max sifting iterations per IMF
  verbose = FALSE
)
```

**Returns** list: `trend`, `residue`, `imfs`, `n_imfs`, `diagnostics`.

### `filter_hpgc()`

Bayesian Hodrick-Prescott filter via Grant & Chan (2017) Gibbs sampler. Does **not** require CmdStan.

```r
filter_hpgc(
  y,                          # Numeric vector (≥ 15 observations)
  prior_config = "weak",      # "weak", "informative", "empirical", or custom list
  n_chains = 4,
  iterations = 20000,
  burnin = 5000,
  verbose = FALSE
)
```

**Returns** list: `trend`, `cycle`, `settings` (with `prior_name`, `n_chains`, `iterations`, `burnin`), `dic` (with `DIC`, `pD`, `D_bar`), `diagnostics`.

### `filter_all()`

Run Wavelet, EMD, and HP-GC on the same series.

```r
filter_all(
  y,
  wavelet_wf = "la8", wavelet_J = 4, wavelet_levels = c(3, 4),
  hpgc_prior = "weak", hpgc_chains = 4, hpgc_iterations = 20000,
  hpgc_burnin = 5000, verbose = FALSE
)
```

**Returns** list: `wavelet`, `emd`, `hpgc`.

---

## Column Selection

### `fit_horseshoe()`

Bayesian sparse regression with regularized Horseshoe prior. **Requires** `cmdstanr` + CmdStan.

```r
fit_horseshoe(
  y,                          # Numeric response vector
  X,                          # Numeric predictor matrix
  var_names = NULL,           # Variable names (default: colnames(X))
  p0 = NULL,                 # Prior number of relevant predictors
  slab_scale = 3,             # Regularized slab scale
  slab_df = 4,                # Slab degrees of freedom
  tau_scale = NULL,           # Global shrinkage scale (auto if NULL)
  use_qr = FALSE,             # QR decomposition for numerics
  standardize = TRUE,
  X_new = NULL,               # Prediction matrix
  iter_warmup = 1000, iter_sampling = 1000,
  chains = 4, adapt_delta = 0.95, max_treedepth = 12,
  seed = 123, verbose = TRUE
)
```

**Returns** list: `coefficients` (data frame), `sparsity`, `tau`, `sigma`, `loo`, `ppc`, `diagnostics`, `stanfit`.

### `select_by_shrinkage()`

Select variables by local shrinkage parameter κ.

```r
select_by_shrinkage(hs_fit, threshold = 0.5, verbose = FALSE)
```

**Returns** list: `selected` (variable names), `table` (data frame of selected), `threshold`.

### `select_by_magnitude()`

Select variables by posterior mean |β|.

```r
select_by_magnitude(hs_fit, threshold = 0.1, verbose = FALSE)
```

**Returns** list: `selected`, `table`, `threshold`.

### `select_by_credible_interval()`

Select variables whose credible interval excludes zero.

```r
select_by_credible_interval(hs_fit, prob = 0.95, verbose = FALSE)
```

**Returns** list: `selected`, `table`, `prob`.

### `pca_bootstrap()`

PCA with block bootstrap significance testing and entropy analysis.

```r
pca_bootstrap(
  X,                          # Numeric matrix
  n_components = NULL,        # NULL = auto (Kaiser criterion)
  center = TRUE, scale = TRUE,
  n_boot = 200,               # Bootstrap replications
  block_length = NULL,        # Block size (auto if NULL)
  alpha = 0.05,               # Significance level
  use_fdr = FALSE,            # FDR correction
  rotation = "varimax",       # "varimax", "none", "oblimin"
  verbose = FALSE
)
```

**Returns** list: `loadings`, `scores`, `variance_explained`, `entropy`, `n_components`, `n_boot`, `loadings_significant`, `significance_level`, `rotation`.

### `estimate_dfm()`

Dynamic Factor Model with Bai-Ng information criteria.

```r
estimate_dfm(
  X,                          # Numeric matrix
  r = NULL,                   # Factors (NULL = auto via IC)
  p = 1,                      # VAR lag order
  ic = "IC2",                 # "IC1", "IC2", "IC3"
  max_factors = NULL,         # Max factors to consider
  standardize = TRUE,
  verbose = FALSE
)
```

**Returns** list: `factors`, `loadings`, `r_selected`, `var_explained`, `ic_values`, `VAR_coefficients`, `common_component`, `idiosyncratic`.

---

## Persistence Analysis

### `test_unit_root()`

Comprehensive unit root test battery with automated synthesis.

```r
test_unit_root(
  y,                          # Numeric vector
  max_lags = NULL,            # Max lag order (NULL = auto via AIC)
  significance_level = 0.05,
  verbose = FALSE
)
```

**Returns** list: `persistence_type`, `conclusion`, `summary` (data frame), `adf`, `pp`, `kpss`, `ers`.

---

## Orchestrator

### `signal_analysis()`

Master function that runs any combination of methods with automated interpretation.

```r
signal_analysis(
  data,                       # Data frame
  y_formula,                  # Response variable name (character)
  time_var = NULL, group_var = NULL,
  methods = "all",            # Any of: "wavelet","emd","hpgc","horseshoe","pca","dfm","unitroot"
  filter_config = list(),
  horseshoe_config = list(),
  pca_config = list(),
  dfm_config = list(),
  unitroot_tests = "all",
  na_action = "interpolate",  # "interpolate", "omit", "fail"
  standardize = TRUE,
  first_difference = FALSE,
  verbose = TRUE,
  seed = NULL
)
```

**Returns** S3 object of class `"signal_analysis"` with `print`, `summary`, and `plot` methods.

---

## Utilities

### `apply_to_columns()`

Apply a function to each column of a matrix, preserving dimensions.

```r
apply_to_columns(X, FUN, extract = NULL, ..., verbose = FALSE)
```

### `compute_entropy()`

Shannon entropy of a numeric vector.

```r
compute_entropy(x, base = 2, normalize = FALSE)
```

### `iplot()`

Interactive plot for `signal_analysis` objects (requires `plotly`).

```r
iplot(x)
```

---

*Continue to [[Troubleshooting]] →*
