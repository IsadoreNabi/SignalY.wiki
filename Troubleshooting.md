# Troubleshooting

## CmdStan Not Found

**Symptom:** `fit_horseshoe()` fails with *"Package 'cmdstanr' is required"* or CmdStan path errors.

**Solution:**

```r
# 1. Install cmdstanr
install.packages("cmdstanr", repos = c(
  "https://mc-stan.org/r-packages/",
  getOption("repos")
))

# 2. Install CmdStan binary
library(cmdstanr)
install_cmdstan()

# 3. Verify
cmdstan_path()  # Should return a valid path
```

> **Note:** `filter_hpgc()` does **not** require CmdStan. It uses a pure R Gibbs sampler. Only `fit_horseshoe()` depends on CmdStan.

---

## Series Too Short for Wavelet

**Symptom:** `filter_wavelet()` throws *"Series length (n) must be at least 2^J"*.

**Solution:** Reduce `J` or use a different method.

```r
# For n = 100, maximum J is 6 (2^6 = 64 < 100)
# But J = 4 (2^4 = 16) is usually sufficient
wav <- filter_wavelet(y, J = 4)

# For very short series (n < 32), use EMD instead
emd <- filter_emd(y)
```

---

## EMD Produces Few IMFs

**Symptom:** `filter_emd()` extracts fewer IMFs than expected.

**Cause:** The series may be too smooth or too short for the sifting process to find multiple oscillatory modes.

**Solutions:**

```r
# Increase max sifting iterations
emd <- filter_emd(y, max_sift = 50)

# Try different boundary conditions
emd <- filter_emd(y, boundary = "symmetric")
```

---

## HP-GC Convergence Warnings

**Symptom:** `filter_hpgc()` runs slowly or produces unreliable estimates.

**Solutions:**

```r
# Increase iterations and burn-in
hpgc <- filter_hpgc(y, iterations = 50000, burnin = 15000)

# Use more chains for better convergence diagnostics
hpgc <- filter_hpgc(y, n_chains = 4)

# Check diagnostics
hpgc$diagnostics$mean_acceptance  # Should be > 0.15
```

---

## Horseshoe: Divergent Transitions

**Symptom:** Stan warns about divergent transitions during Horseshoe fitting.

**Solutions:**

```r
# Increase adapt_delta (at the cost of slower sampling)
hs <- fit_horseshoe(y, X, adapt_delta = 0.99)

# Increase max_treedepth
hs <- fit_horseshoe(y, X, max_treedepth = 15)

# Use QR decomposition (helps with correlated predictors)
hs <- fit_horseshoe(y, X, use_qr = TRUE)
```

---

## PCA: Bootstrap Takes Too Long

**Symptom:** `pca_bootstrap()` is slow with large matrices.

**Solutions:**

```r
# Reduce bootstrap replications
pca <- pca_bootstrap(X, n_boot = 50)

# Or skip bootstrap and use standard PCA
pca <- pca_bootstrap(X, n_boot = 0)  # Falls back to analytical PCA
```

---

## `signal_analysis()` Shows N/A in Output

**Symptom:** `print()` or `summary()` of a `signal_analysis` result displays "N/A" for fields that should have values.

**Cause (fixed in v1.1.1):** Earlier versions had field name mismatches between internal functions and the presentation layer. These were corrected in the latest `signal_analysis.R`. Ensure you are using the latest version.

**Verification:**

```r
# These should all display real values, not N/A
result <- signal_analysis(data, "Y", methods = c("emd", "dfm", "unitroot"))

# EMD: should show number of IMFs
# DFM: should show optimal factors and variance explained
# Unit root: should show classification and test statistics
summary(result)
```

---

## Unit Root: Inconclusive Results

**Symptom:** `test_unit_root()` classifies the series as "inconclusive".

**Cause:** This occurs when the ADF/PP and KPSS tests give conflicting signals, typically for near-unit-root processes (φ ≈ 0.9–0.99) or short series where all tests lack power.

**Solutions:**

```r
# Use a longer series if possible
# Lower the significance level for more conservative testing
ur <- test_unit_root(y, significance_level = 0.10)

# Inspect individual test results for manual judgment
print(ur$summary)
summary(ur$adf)
summary(ur$kpss)
```

---

## NA Handling in `signal_analysis()`

The `na_action` parameter controls how missing values are handled:

| Value | Behavior |
|-------|----------|
| `"interpolate"` | Linear interpolation of internal NAs (default) |
| `"omit"` | Remove rows with any NA |
| `"fail"` | Stop with an error if any NAs are present |

```r
# For data with missing values
result <- signal_analysis(data, "Y", na_action = "interpolate")
```

---

## Getting Help

- **Bug reports:** [GitHub Issues](https://github.com/IsadoreNabi/SignalY/issues)
- **Contact:** isadore.nabi@pm.me

---

*← Back to [[Home]]*
