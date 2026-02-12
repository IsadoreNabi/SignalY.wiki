# Quick Start

This page demonstrates SignalY's core capabilities through self-contained examples. Each example generates synthetic data with a known ground truth, applies the relevant SignalY method, and evaluates recovery.

## Example 1: Factor Structure Recovery with PCA and DFM

Recover the number of latent factors driving a panel of 30 observed variables.

```r
library(SignalY)
set.seed(42)

# Ground truth: 3 latent factors drive 30 variables (block-diagonal loadings)
n_obs <- 200
n_vars <- 30
n_true_factors <- 3

true_factors <- matrix(rnorm(n_obs * n_true_factors), n_obs, n_true_factors)
true_loadings <- matrix(0, n_vars, n_true_factors)
for (k in 1:n_true_factors) {
  idx <- ((k - 1) * 10 + 1):(k * 10)
  true_loadings[idx, k] <- runif(10, 0.5, 1.0) * sample(c(-1, 1), 10, replace = TRUE)
}

X <- true_factors %*% t(true_loadings) + matrix(rnorm(n_obs * n_vars, 0, 0.5), n_obs, n_vars)
colnames(X) <- paste0("V", 1:n_vars)

# PCA with bootstrap significance
pca_result <- pca_bootstrap(X, n_components = 5, rotation = "varimax",
                            n_boot = 100, alpha = 0.05, verbose = FALSE)

cat("Components extracted:", pca_result$n_components, "(TRUE:", n_true_factors, ")\n")
cat("Variance explained (first 3):",
    round(100 * sum(pca_result$variance_explained[1:3]), 1), "%\n")

# DFM with automatic factor selection
dfm_result <- estimate_dfm(X, r = NULL, p = 1, ic = "IC2", verbose = FALSE)

cat("DFM factors selected:", dfm_result$r_selected, "(TRUE:", n_true_factors, ")\n")
cat("DFM variance explained:",
    round(100 * sum(dfm_result$var_explained[1:dfm_result$r_selected]), 1), "%\n")
```

## Example 2: Wavelet Trend-Cycle Extraction

Recover a known sinusoidal cycle and linear trend from a noisy series.

```r
set.seed(42)
n <- 256

# Ground truth
t_vec <- 1:n
true_trend <- 0.02 * t_vec
true_cycle <- 1.5 * sin(2 * pi * t_vec / 20)
Y <- true_trend + true_cycle + rnorm(n, 0, 0.3)

# Wavelet decomposition: D3+D4 captures medium-term cycle
wav <- filter_wavelet(Y, wf = "la8", J = 4, levels_to_combine = c(3, 4), verbose = FALSE)

cat("Cycle recovery (D3+D4 vs true cycle):", round(cor(wav$trend, true_cycle), 4), "\n")
cat("Trend recovery (S4 vs true trend):", round(cor(wav$smooth_level, true_trend), 4), "\n")

# Variance decomposition across scales
for (i in 1:4) {
  cat(sprintf("  D%d: %.1f%%\n", i, 100 * wav$diagnostics$variance_proportion[i]))
}
```

## Example 3: Unit Root Classification

Verify that SignalY correctly classifies known persistence regimes.

```r
set.seed(42)
n <- 200

# Stationary AR(1): phi = 0.5
Y_stationary <- arima.sim(list(ar = 0.5), n = n)
ur_stat <- test_unit_root(as.numeric(Y_stationary), verbose = FALSE)
cat("AR(0.5) classified as:", toupper(ur_stat$persistence_type), "\n")

# Random walk: phi = 1
Y_rw <- cumsum(rnorm(n))
ur_rw <- test_unit_root(Y_rw, verbose = FALSE)
cat("Random walk classified as:", toupper(ur_rw$persistence_type), "\n")

# Trend-stationary
Y_ts <- 0.1 * (1:n) + rnorm(n, 0, 2)
ur_ts <- test_unit_root(Y_ts, verbose = FALSE)
cat("Trend-stationary classified as:", toupper(ur_ts$persistence_type), "\n")
```

## Example 4: Full Pipeline via `signal_analysis()`

Run all methods in a single call with automated interpretation.

```r
set.seed(42)

# Generate structured data
n <- 100; p <- 15
true_factors_full <- matrix(rnorm(n * 2), n, 2)
true_loadings_full <- matrix(runif(p * 2, -1, 1), p, 2)
X_full <- true_factors_full %*% t(true_loadings_full) +
          matrix(rnorm(n * p, 0, 0.3), n, p)
colnames(X_full) <- paste0("V", 1:p)

# Y depends on first 4 variables + has trend
true_beta <- c(rep(1, 4), rep(0, p - 4))
Y_full <- X_full %*% true_beta + 0.02 * (1:n) + rnorm(n, 0, 0.5)

data_full <- data.frame(Y = as.vector(Y_full), X_full)

# Run pipeline
result <- signal_analysis(
  data = data_full,
  y_formula = "Y",
  methods = c("wavelet", "emd", "pca", "dfm", "unitroot"),
  pca_config = list(n_components = 3, n_boot = 50),
  dfm_config = list(max_factors = 5),
  verbose = TRUE
)

# Inspect
print(result)     # Concise overview
summary(result)   # Detailed report with all subsystems
plot(result)      # Diagnostic visualizations
```

---

*For detailed documentation on each method, see [[Column Selection]], [[Series Decomposition]], and [[Unit Root Analysis]].*
