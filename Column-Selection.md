# Column Selection

SignalY provides three complementary methods for identifying structurally relevant variables from high-dimensional candidate sets. Each targets a different aspect of the relevance problem.

| Method | Question Answered | When to Use |
|--------|-------------------|-------------|
| **Horseshoe** | Which individual predictors have non-zero effects on Y? | Sparse regression: few relevant variables among many candidates |
| **PCA** | What is the latent factor structure of X? | Dimensionality reduction: identify orthogonal axes of variation |
| **DFM** | How many dynamic factors drive X, and what are their dynamics? | Time-structured panels: factors that evolve over time |

---

## Horseshoe Prior Regression

The Horseshoe prior (Piironen & Vehtari, 2017) applies aggressive shrinkage to irrelevant coefficients while preserving large signals. It produces a posterior distribution over coefficients with a characteristic "horseshoe" shape: most coefficients are shrunk to near-zero, while a few escape shrinkage.

### Basic Usage

```r
hs <- fit_horseshoe(
  y = Y,                    # Response vector
  X = X,                    # Predictor matrix
  p0 = 10,                  # Prior guess on number of relevant predictors
  iter_warmup = 1000,       # MCMC warmup iterations
  iter_sampling = 1000,     # MCMC sampling iterations
  chains = 4,               # Number of chains
  adapt_delta = 0.95,       # Target acceptance rate
  verbose = TRUE
)
```

### Variable Selection

Three selection methods, each with different inferential logic:

```r
# 1. Shrinkage-based: select variables with low local shrinkage (kappa)
selected_shrink <- select_by_shrinkage(hs, threshold = 0.5, verbose = TRUE)
# Variables with kappa < 0.5 are considered "escaping" the prior

# 2. Magnitude-based: select variables with large posterior mean |beta|
selected_mag <- select_by_magnitude(hs, threshold = 0.1, verbose = TRUE)

# 3. Credible interval: select variables whose CI excludes zero
selected_ci <- select_by_credible_interval(hs, prob = 0.95, verbose = TRUE)
```

### Key Output Fields

```r
hs$coefficients      # Data frame: beta_mean, beta_sd, kappa_mean, quantiles
hs$sparsity          # m_eff_mean, m_eff_sd (effective number of non-zero coefficients)
hs$tau               # Global shrinkage parameter
hs$loo               # LOO-CV fit statistics (if loo package available)
hs$ppc               # Posterior predictive checks: y_rep matrix
```

### Full Parameters

```r
fit_horseshoe(
  y,                        # Numeric response vector
  X,                        # Numeric predictor matrix
  var_names = NULL,         # Optional variable names (default: colnames(X))
  p0 = NULL,               # Prior number of relevant predictors
  slab_scale = 3,           # Scale of the regularized slab
  slab_df = 4,              # Degrees of freedom of the slab
  tau_scale = NULL,         # Global shrinkage scale (auto-calculated if NULL)
  use_qr = FALSE,           # Use QR decomposition for sampling
  standardize = TRUE,       # Standardize X before fitting
  X_new = NULL,             # New data for predictions
  iter_warmup = 1000,
  iter_sampling = 1000,
  chains = 4,
  adapt_delta = 0.95,
  max_treedepth = 12,
  seed = 123,
  verbose = TRUE
)
```

---

## PCA with Bootstrap Significance

`pca_bootstrap()` performs Principal Component Analysis with block bootstrap to assess the statistical significance of loadings, combined with entropy-based analysis of variable contribution topology.

### Basic Usage

```r
pca <- pca_bootstrap(
  X = X,                    # Numeric matrix (n x p)
  n_components = 5,         # Number of components to extract
  rotation = "varimax",     # Rotation: "varimax", "none", or "oblimin"
  n_boot = 200,             # Bootstrap replications
  alpha = 0.05,             # Significance level
  verbose = FALSE
)
```

### Key Output Fields

```r
pca$loadings               # Loading matrix (p x n_components)
pca$scores                 # Score matrix (n x n_components)
pca$variance_explained     # Proportion of variance per component
pca$entropy                # Shannon entropy of each component's loadings
pca$n_components           # Number of retained components
pca$n_boot                 # Number of bootstrap replications used
pca$loadings_significant   # Logical matrix: which loadings are significant
pca$significance_level     # Alpha used for testing
```

### Entropy Interpretation

The Shannon entropy of each component's squared loadings reveals its **topology**: whether the variance is concentrated in a few variables (low entropy → "pointed" topology) or spread across many (high entropy → "diffuse" topology).

```r
# Normalized entropy: 0 = single variable dominates, 1 = perfectly uniform
H_normalized <- pca$entropy[1] / log2(ncol(X))
```

### Full Parameters

```r
pca_bootstrap(
  X,                        # Numeric matrix
  n_components = NULL,      # NULL = auto-select via Kaiser criterion
  center = TRUE,            # Center columns
  scale = TRUE,             # Scale columns to unit variance
  n_boot = 200,             # Bootstrap replications
  block_length = NULL,      # Block bootstrap block size (auto if NULL)
  alpha = 0.05,             # Significance level for loadings
  use_fdr = FALSE,          # Apply FDR correction
  rotation = "varimax",     # "varimax", "none", or "oblimin"
  verbose = FALSE
)
```

---

## Dynamic Factor Model

`estimate_dfm()` estimates a Dynamic Factor Model with automatic selection of the number of factors via the Bai & Ng (2002) information criteria.

### Basic Usage

```r
dfm <- estimate_dfm(
  X = X,                    # Numeric matrix (n x k)
  r = NULL,                 # Number of factors (NULL = auto-select)
  p = 1,                    # VAR lag order for factor dynamics
  ic = "IC2",               # Information criterion: "IC1", "IC2", or "IC3"
  verbose = FALSE
)
```

### Key Output Fields

```r
dfm$factors                # Estimated factor matrix (n x r)
dfm$loadings               # Estimated loading matrix (k x r)
dfm$r_selected             # Number of factors selected by IC
dfm$var_explained          # Variance explained per factor
dfm$ic_values              # IC values for each candidate r
dfm$VAR_coefficients       # VAR(p) coefficient matrices for factor dynamics
```

### When to Use DFM vs PCA

| Criterion | PCA | DFM |
|-----------|-----|-----|
| **Temporal structure** | Ignores time ordering | Captures temporal dynamics via VAR |
| **Factor count selection** | Kaiser rule / scree | Bai-Ng information criteria |
| **Loadings interpretation** | Static, rotatable | Reflect dynamic relationships |
| **Use case** | Cross-sectional panels | Time-ordered panels |

### Full Parameters

```r
estimate_dfm(
  X,                        # Numeric matrix
  r = NULL,                 # Number of factors (NULL = auto-select via IC)
  p = 1,                    # VAR lag order
  ic = "IC2",               # "IC1", "IC2", or "IC3"
  max_factors = NULL,       # Maximum factors to consider (default: min(15, k/2))
  standardize = TRUE,       # Standardize X
  verbose = FALSE
)
```

---

*Continue to [[Series Decomposition]] →*
