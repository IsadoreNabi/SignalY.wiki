# Installation

## Prerequisites

- **R** (>= 4.1.0)
- Required packages: `waveslim` (>= 1.8.4), `EMD` (>= 1.5.9), `urca` (>= 1.3.3)
- Optional (for Bayesian methods): `cmdstanr` (>= 0.7.0) with CmdStan installed

## Install from Source

```r
# Install from local .tar.gz
install.packages("SignalY_1.1.1.tar.gz", repos = NULL, type = "source")
```

Or from GitHub:

```r
# install.packages("devtools")
devtools::install_github("IsadoreNabi/SignalY")
```

## Dependencies

Core dependencies are installed automatically:

```r
# These are imported and installed with the package:
# waveslim  — MODWT wavelet transforms
# EMD       — Empirical Mode Decomposition
# urca      — Unit root and cointegration tests
```

## Optional: Bayesian Methods (Horseshoe + HP-GC)

The Horseshoe regression (`fit_horseshoe()`) requires `cmdstanr` with a working CmdStan installation. The HP-GC filter (`filter_hpgc()`) uses a pure R Gibbs sampler and does **not** require CmdStan.

```r
# Install cmdstanr
install.packages("cmdstanr", repos = c(
  "https://mc-stan.org/r-packages/",
  getOption("repos")
))

# Install CmdStan (one-time, may take several minutes)
library(cmdstanr)
install_cmdstan()

# Verify installation
cmdstan_path()
```

Additional suggested packages for enhanced diagnostics and visualization:

```r
install.packages(c(
  "posterior",   # Posterior summaries for Bayesian fits
  "bayesplot",   # MCMC visualization
  "loo",         # LOO-CV model comparison
  "projpred",    # Projective predictive variable selection
  "plotly",      # Interactive plots via iplot()
  "patchwork"    # Plot composition
))
```

## Verify Installation

```r
library(SignalY)

# Quick smoke test — wavelet filter on white noise
y <- rnorm(128)
result <- filter_wavelet(y, wf = "la8", J = 4)
cat("Wavelet filter OK. Trend length:", length(result$trend), "\n")

# Quick smoke test — PCA
X <- matrix(rnorm(200 * 10), 200, 10)
pca <- pca_bootstrap(X, n_components = 3, n_boot = 50, verbose = FALSE)
cat("PCA OK. Components:", pca$n_components, "\n")

# Check if CmdStan is available for Horseshoe
if (requireNamespace("cmdstanr", quietly = TRUE)) {
  path <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)
  if (!is.null(path)) {
    cat("CmdStan available at:", path, "\n")
  } else {
    cat("cmdstanr installed but CmdStan not found. Run cmdstanr::install_cmdstan()\n")
  }
} else {
  cat("cmdstanr not installed. Horseshoe regression unavailable.\n")
}
```

---

*Continue to [[Quick Start]] →*
