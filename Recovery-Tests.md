# Recovery Tests

## Epistemological Framework

**Recovery tests** are a validation strategy where the researcher designs *a priori* a known mathematical structure (the "ground truth") to generate synthetic data, which is then supplied to the algorithm under strict "blindness" regarding its generative laws. This procedure resolves uncertainty about the **structural identification capacity** of the methodology.

If a method can faithfully recover a signal it has never seen, solely from noisy observations, it provides evidence — though not absolute guarantee — that patterns detected in real data reflect genuine structure rather than statistical artifacts or noise memorization.

Recovery tests evaluate the **necessary condition** for valid inference: if the method fails to recover known structure under controlled conditions, it cannot be trusted on real data. Conversely, successful recovery does not guarantee causal validity (which remains subject to confounders, specification errors, and violations of untested assumptions), but it substantially raises the credibility of the methodology.

The diversity, noise level, and assumption-agnosticism of the synthetic scenarios determine the strength of the evidence: the more adversarial the test conditions, the more confidence the results warrant.

---

## Scenario Overview

The recovery test workflow covers four scenario families:

| Scenario | Tests | What Is Validated |
|----------|-------|-------------------|
| **1. Column Selection** | PCA factor recovery, DFM factor selection, Horseshoe sparse recovery | Ability to identify which variables matter |
| **2. Series Decomposition** | Wavelet cycle/trend, EMD trend, HP-GC trend+cycle, multi-filter comparison | Ability to extract known components from noise |
| **3. Unit Root Analysis** | Stationary, random walk, trend-stationary, near-unit-root | Correct classification of persistence regimes |
| **4. Mixed Workflows** | Select → construct → decompose; full `signal_analysis()` integration; utility functions | End-to-end pipeline integrity |

---

## Scenario 1: Column Selection Recovery

### Test 1.1: Factor Structure Recovery (PCA & DFM)

**Ground truth:** 3 latent factors drive 30 observed variables in a block-diagonal loading structure. Variables 1–10 load on Factor 1, 11–20 on Factor 2, 21–30 on Factor 3. Noise level σ = 0.5.

```r
set.seed(20260128)
n_obs <- 200; n_vars <- 30; n_true_factors <- 3

true_factors <- matrix(rnorm(n_obs * n_true_factors), n_obs, n_true_factors)
true_loadings <- matrix(0, n_vars, n_true_factors)
for (k in 1:n_true_factors) {
  idx <- ((k - 1) * 10 + 1):(k * 10)
  true_loadings[idx, k] <- runif(10, 0.5, 1.0) * sample(c(-1, 1), 10, replace = TRUE)
}

X_pca_test <- true_factors %*% t(true_loadings) +
              matrix(rnorm(n_obs * n_vars, 0, 0.5), n_obs, n_vars)
colnames(X_pca_test) <- paste0("V", 1:n_vars)
```

**PCA recovery:**

```r
pca_result <- pca_bootstrap(X_pca_test, n_components = 5, rotation = "varimax",
                            n_boot = 100, alpha = 0.05, verbose = FALSE)

cat("Components extracted:", pca_result$n_components, "(TRUE: 3)\n")
cat("Variance explained (first 3):",
    round(100 * sum(pca_result$variance_explained[1:3]), 1), "%\n")

# Verify block-diagonal structure is recovered
pc1_loadings <- abs(pca_result$loadings[, 1])
dominant_block <- which.max(c(
  mean(pc1_loadings[1:10]),
  mean(pc1_loadings[11:20]),
  mean(pc1_loadings[21:30])
))
cat("PC1 dominant block:", dominant_block, "(confirms structure recovery)\n")
```

**DFM recovery:**

```r
dfm_result <- estimate_dfm(X_pca_test, r = NULL, p = 1, ic = "IC2", verbose = FALSE)

cat("DFM factors selected (IC2):", dfm_result$r_selected, "(TRUE: 3)\n")
cat("Variance explained:", round(100 * sum(dfm_result$var_explained[1:dfm_result$r_selected]), 1), "%\n")

# Success criterion: within ±1 of true factor count
factor_recovery_success <- abs(dfm_result$r_selected - n_true_factors) <= 1
```

### Test 1.2: Sparse Variable Selection (Horseshoe)

*Requires CmdStan.*

**Ground truth:** Y depends on only 5 of 50 predictors with coefficients β = 1.5. The remaining 45 have β = 0. Noise σ = 0.5.

```r
n_obs_hs <- 150; n_vars_hs <- 50; n_true_relevant <- 5

X_hs_test <- matrix(rnorm(n_obs_hs * n_vars_hs), n_obs_hs, n_vars_hs)
colnames(X_hs_test) <- paste0("X", 1:n_vars_hs)

true_beta <- c(rep(1.5, n_true_relevant), rep(0, n_vars_hs - n_true_relevant))
Y_hs_test <- X_hs_test %*% true_beta + rnorm(n_obs_hs, 0, 0.5)

hs_result <- fit_horseshoe(
  y = as.vector(Y_hs_test), X = X_hs_test,
  p0 = 10, iter_warmup = 500, iter_sampling = 500,
  chains = 2, adapt_delta = 0.95, verbose = FALSE
)

selected <- select_by_shrinkage(hs_result, threshold = 0.3, verbose = FALSE)

# Evaluate precision, recall, F1
true_relevant_names <- paste0("X", 1:n_true_relevant)
tp <- sum(selected$selected %in% true_relevant_names)
precision <- tp / max(1, length(selected$selected))
recall <- tp / n_true_relevant
f1 <- 2 * precision * recall / max(0.001, precision + recall)

cat(sprintf("Precision: %.3f, Recall: %.3f, F1: %.3f\n", precision, recall, f1))
```

---

## Scenario 2: Series Decomposition Recovery

### Test 2.1: Wavelet Cycle Extraction

**Ground truth:** Linear trend (slope = 0.02) + sinusoidal cycle (period = 20, amplitude = 1.5) + Gaussian noise (σ = 0.3).

```r
n_wav <- 256
t_wav <- 1:n_wav
true_trend_wav <- 0.02 * t_wav
true_cycle_wav <- 1.5 * sin(2 * pi * t_wav / 20)
Y_wav <- true_trend_wav + true_cycle_wav + rnorm(n_wav, 0, 0.3)

wav_result <- filter_wavelet(Y_wav, wf = "la8", J = 4,
                              levels_to_combine = c(3, 4), verbose = FALSE)

cycle_corr <- cor(wav_result$trend, true_cycle_wav)
trend_corr <- cor(wav_result$smooth_level, true_trend_wav)
cat(sprintf("D3+D4 ↔ true cycle: r = %.4f\n", cycle_corr))
cat(sprintf("S4 ↔ true trend: r = %.4f\n", trend_corr))

# Variance decomposition
for (i in 1:4) {
  cat(sprintf("  D%d: %.1f%%\n", i, 100 * wav_result$diagnostics$variance_proportion[i]))
}
```

### Test 2.2: EMD Trend Extraction

**Ground truth:** Logarithmic trend + three sinusoidal IMFs (periods 8, 25, 60) + noise (σ = 0.2).

```r
n_emd <- 200
t_emd <- 1:n_emd
true_trend_emd <- 2 * log(t_emd + 1)
true_imf1 <- 0.5 * sin(2 * pi * t_emd / 8)
true_imf2 <- 1.0 * sin(2 * pi * t_emd / 25)
true_imf3 <- 0.8 * sin(2 * pi * t_emd / 60)
Y_emd <- true_trend_emd + true_imf1 + true_imf2 + true_imf3 + rnorm(n_emd, 0, 0.2)

emd_result <- filter_emd(Y_emd, boundary = "periodic", verbose = FALSE)

trend_corr_emd <- cor(emd_result$residue, true_trend_emd)
cat(sprintf("EMD residue ↔ true trend: r = %.4f\n", trend_corr_emd))
cat("IMFs extracted:", emd_result$n_imfs, "\n")
```

### Test 2.3: HP-GC Bayesian Trend-Cycle Recovery

*Does not require CmdStan.*

**Ground truth:** Stochastic trend (random walk with drift) + AR(2) cycle (φ₁ = 1.3, φ₂ = −0.5).

```r
n_hpgc <- 120
true_trend_hpgc <- cumsum(rnorm(n_hpgc, 0.1, 0.15))

true_cycle_hpgc <- numeric(n_hpgc)
for (i in 3:n_hpgc) {
  true_cycle_hpgc[i] <- 1.3 * true_cycle_hpgc[i-1] - 0.5 * true_cycle_hpgc[i-2] +
                         rnorm(1, 0, 0.3)
}
Y_hpgc <- true_trend_hpgc + true_cycle_hpgc

hpgc_result <- filter_hpgc(Y_hpgc, prior_config = "weak", n_chains = 2,
                            iterations = 5000, burnin = 2000, verbose = FALSE)

trend_corr <- cor(hpgc_result$trend, true_trend_hpgc)
cycle_corr <- cor(hpgc_result$cycle, true_cycle_hpgc)
cat(sprintf("Trend: r = %.4f, Cycle: r = %.4f\n", trend_corr, cycle_corr))
cat(sprintf("DIC: %.2f\n", hpgc_result$dic$DIC))
```

### Test 2.4: Multi-Filter Comparison

Apply all decomposition methods to the same signal and compare recovery metrics:

```r
n_comp <- 128
t_comp <- 1:n_comp
true_trend_comp <- 0.05 * t_comp
true_cycle_comp <- 2 * sin(2 * pi * t_comp / 24)
Y_comp <- true_trend_comp + true_cycle_comp + rnorm(n_comp, 0, 0.4)

wav_comp <- filter_wavelet(Y_comp, wf = "la8", J = 4,
                           levels_to_combine = c(3, 4), verbose = FALSE)
emd_comp <- filter_emd(Y_comp, verbose = FALSE)

cat("Method           | Cycle Recovery | Trend Recovery\n")
cat("-----------------|----------------|----------------\n")
cat(sprintf("Wavelet D3+D4    | %.4f          |\n",
            cor(wav_comp$trend, true_cycle_comp)))
cat(sprintf("Wavelet S4       |                | %.4f\n",
            cor(wav_comp$smooth_level, true_trend_comp)))
cat(sprintf("EMD Residue      |                | %.4f\n",
            cor(emd_comp$residue, true_trend_comp)))
```

---

## Scenario 3: Unit Root Classification

Four synthetic series with known persistence regimes:

```r
n_ur <- 200

# Case 1: Stationary AR(1), phi = 0.5
Y_stationary <- arima.sim(list(ar = 0.5), n = n_ur)
ur_stat <- test_unit_root(as.numeric(Y_stationary), verbose = FALSE)
cat("AR(0.5)     → ", ur_stat$persistence_type, "\n")

# Case 2: Random walk (unit root)
Y_rw <- cumsum(rnorm(n_ur))
ur_rw <- test_unit_root(Y_rw, verbose = FALSE)
cat("Random walk → ", ur_rw$persistence_type, "\n")

# Case 3: Trend-stationary
Y_ts <- 0.1 * (1:n_ur) + rnorm(n_ur, 0, 2)
ur_ts <- test_unit_root(Y_ts, verbose = FALSE)
cat("Trend+noise → ", ur_ts$persistence_type, "\n")

# Case 4: Near unit root (phi = 0.95) — challenging
Y_near <- arima.sim(list(ar = 0.95), n = n_ur)
ur_near <- test_unit_root(as.numeric(Y_near), verbose = FALSE)
cat("AR(0.95)    → ", ur_near$persistence_type, " (known difficult case)\n")
```

---

## Scenario 4: Mixed Workflows

### Test 4.1: Select → Construct → Decompose

Full pipeline: identify relevant variables via PCA, then extract the trend from the composite signal and test cycle stationarity.

```r
n_mixed <- 150; p_mixed <- 25
X_mixed <- matrix(rnorm(n_mixed * p_mixed), n_mixed, p_mixed)
colnames(X_mixed) <- paste0("X", 1:p_mixed)

true_weights <- c(1.0, 0.8, 0.6, rep(0, p_mixed - 3))
true_trend_mixed <- 0.03 * (1:n_mixed)
Y_mixed <- X_mixed %*% true_weights + true_trend_mixed + rnorm(n_mixed, 0, 0.3)

# Step 1: PCA to identify relevant structure
pca_mixed <- pca_bootstrap(X_mixed, n_components = 3, n_boot = 50, verbose = FALSE)
top_vars <- names(sort(abs(pca_mixed$loadings[, 1]), decreasing = TRUE))[1:5]
cat("PC1 top loaders:", paste(top_vars, collapse = ", "), "\n")

# Step 2: Wavelet trend extraction
wav_mixed <- filter_wavelet(as.vector(Y_mixed), wf = "la8", J = 4,
                            levels_to_combine = c(3, 4), verbose = FALSE)
cat("Trend recovery:", round(cor(wav_mixed$smooth_level, true_trend_mixed), 4), "\n")

# Step 3: Stationarity of cycle
ur_cycle <- test_unit_root(wav_mixed$trend, verbose = FALSE)
cat("Cycle stationarity:", ur_cycle$persistence_type, "\n")
```

### Test 4.2: Full `signal_analysis()` Integration

```r
n_full <- 100; p_full <- 15
true_factors_full <- matrix(rnorm(n_full * 2), n_full, 2)
true_loadings_full <- matrix(runif(p_full * 2, -1, 1), p_full, 2)
X_full <- true_factors_full %*% t(true_loadings_full) +
          matrix(rnorm(n_full * p_full, 0, 0.3), n_full, p_full)
colnames(X_full) <- paste0("V", 1:p_full)

true_beta_full <- c(rep(1, 4), rep(0, p_full - 4))
Y_full <- X_full %*% true_beta_full + 0.02 * (1:n_full) + rnorm(n_full, 0, 0.5)
data_full <- data.frame(Y = as.vector(Y_full), X_full)

result <- signal_analysis(
  data = data_full, y_formula = "Y",
  methods = c("wavelet", "emd", "pca", "dfm", "unitroot"),
  filter_config = list(wavelet_filter = "la8", wavelet_levels = c(3, 4)),
  pca_config = list(n_components = 3, n_boot = 50),
  dfm_config = list(max_factors = 5),
  verbose = FALSE
)

cat("PCA components:", result$pca$n_components, "\n")
cat("DFM factors:", result$dfm$r_selected, "\n")
cat("Persistence:", result$unitroot$persistence_type, "\n")
cat("Interpretation generated:", !is.null(result$interpretation$overall_summary), "\n")
```

### Test 4.3: Utility Functions

```r
# apply_to_columns
X_util <- matrix(rnorm(100 * 5), 100, 5)
colnames(X_util) <- paste0("Ser", 1:5)
result_util <- apply_to_columns(X_util, FUN = function(x) cumsum(x), verbose = FALSE)
cat("apply_to_columns OK:", all(dim(result_util) == dim(X_util)), "\n")

# interpolate_na (internal function)
x_na <- c(1, 2, NA, NA, 5, 6, NA, 8)
x_fixed <- SignalY:::interpolate_na(x_na)
cat("interpolate_na OK:", !any(is.na(x_fixed)), "\n")
```

---

## Running the Complete Workflow

The full recovery test script is provided as `SignalY_Complete_Workflow_Recovery_Tests.R`. To execute:

```r
source("SignalY_Complete_Workflow_Recovery_Tests.R")
```

The script automatically detects whether CmdStan is available and conditionally runs Horseshoe and HP-GC Bayesian tests. At completion, it prints a summary matrix with pass/fail status for all tests and an overall success rate. Results are stored in the `RESULTS` list object for programmatic inspection.

---

*Continue to [[Function Reference]] →*
