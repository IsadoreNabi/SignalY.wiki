# Unit Root Analysis

`test_unit_root()` runs a comprehensive battery of unit root and stationarity tests, then synthesizes the results into a unified persistence classification. The battery is designed to cross-validate findings across tests with different null hypotheses, reducing the risk of misclassification.

## Test Battery

| Test | Null Hypothesis | Package | Interpretation |
|------|----------------|---------|----------------|
| **ADF** (Augmented Dickey-Fuller) | Unit root (H₀: φ = 1) | `urca` | Reject → evidence of stationarity |
| **PP** (Phillips-Perron) | Unit root (H₀: φ = 1) | `urca` | Non-parametric correction for serial correlation |
| **KPSS** | Stationarity (H₀: stationary) | `urca` | Reject → evidence of unit root |
| **ERS** (Elliott-Rothenberg-Stock) | Unit root (H₀: φ = 1) | `urca` | GLS-detrended ADF; higher power |

The logic of combining ADF/PP (null = unit root) with KPSS (null = stationarity) provides a natural two-sided check: when both ADF rejects and KPSS fails to reject, the evidence for stationarity is strong. When both fail to reject their respective nulls, the situation is ambiguous (near unit root or low power).

---

## Basic Usage

```r
ur <- test_unit_root(
  y = Y,                     # Numeric vector
  max_lags = NULL,           # Maximum lag order (NULL = auto via AIC)
  significance_level = 0.05, # Alpha for hypothesis tests
  verbose = FALSE
)
```

## Output Structure

```r
ur$persistence_type    # Classification: "stationary", "trend_stationary",
                       #   "difference_stationary", or "inconclusive"

ur$conclusion          # Full-text interpretive conclusion

ur$summary             # Data frame with test results:
                       #   test, statistic, critical_value, reject_null

ur$adf                 # Raw urca ADF test object
ur$pp                  # Raw urca PP test object
ur$kpss                # Raw urca KPSS test object
ur$ers                 # Raw urca ERS test object
```

## Synthesis Logic

The `persistence_type` is determined by the following decision tree:

```
ADF rejects AND KPSS does not reject
  → "stationary" (or "trend_stationary" if trend term is significant)

ADF does not reject AND KPSS rejects
  → "difference_stationary" (unit root)

ADF rejects AND KPSS rejects
  → Check ERS and PP for tiebreaking

Neither rejects
  → "inconclusive" (likely near-unit-root or low power)
```

The `conclusion` field contains a human-readable summary of the evidence, including the specific test statistics and critical values that drove the classification.

---

## Worked Example: Classifying Known Processes

```r
library(SignalY)
set.seed(42)
n <- 200

# ═══════════════════════════════════════════════════
# Case 1: Stationary AR(1), phi = 0.5
# ═══════════════════════════════════════════════════
Y_stat <- arima.sim(list(ar = 0.5), n = n)
ur_stat <- test_unit_root(as.numeric(Y_stat), verbose = FALSE)

cat("=== STATIONARY AR(1) ===\n")
cat("Classification:", ur_stat$persistence_type, "\n")
cat("Conclusion:", substr(ur_stat$conclusion, 1, 80), "...\n\n")

# ═══════════════════════════════════════════════════
# Case 2: Random Walk (unit root)
# ═══════════════════════════════════════════════════
Y_rw <- cumsum(rnorm(n))
ur_rw <- test_unit_root(Y_rw, verbose = FALSE)

cat("=== RANDOM WALK ===\n")
cat("Classification:", ur_rw$persistence_type, "\n")
cat("Conclusion:", substr(ur_rw$conclusion, 1, 80), "...\n\n")

# ═══════════════════════════════════════════════════
# Case 3: Trend-Stationary
# ═══════════════════════════════════════════════════
Y_ts <- 0.1 * (1:n) + rnorm(n, 0, 2)
ur_ts <- test_unit_root(Y_ts, verbose = FALSE)

cat("=== TREND-STATIONARY ===\n")
cat("Classification:", ur_ts$persistence_type, "\n")
cat("Conclusion:", substr(ur_ts$conclusion, 1, 80), "...\n\n")

# ═══════════════════════════════════════════════════
# Case 4: Near Unit Root (phi = 0.95) — challenging
# ═══════════════════════════════════════════════════
Y_near <- arima.sim(list(ar = 0.95), n = n)
ur_near <- test_unit_root(as.numeric(Y_near), verbose = FALSE)

cat("=== NEAR UNIT ROOT (phi = 0.95) ===\n")
cat("Classification:", ur_near$persistence_type, "\n")
cat("Note: This is a known difficult case where tests have low power.\n\n")
```

## Inspecting Individual Test Results

```r
# Access the summary data.frame
print(ur$summary)
#        test  statistic critical_value reject_null
# 1      ADF     -3.421         -2.880        TRUE
# 2       PP     -3.156         -2.880        TRUE
# 3     KPSS      0.132          0.463       FALSE
# 4      ERS      2.891          3.260        TRUE

# Access raw urca objects for detailed inspection
summary(ur$adf)  # Full ADF output with lag selection
summary(ur$kpss) # KPSS with bandwidth information
```

## Usage with Decomposed Components

A common workflow is to test stationarity of extracted components:

```r
# Decompose, then test components
wav <- filter_wavelet(Y, wf = "la8", J = 4, levels_to_combine = c(3, 4))

# The cycle component (D3+D4) should be stationary
ur_cycle <- test_unit_root(wav$trend, verbose = FALSE)
cat("Cycle stationarity:", ur_cycle$persistence_type, "\n")

# The smooth component (S4) captures trend — likely non-stationary
ur_trend <- test_unit_root(wav$smooth_level, verbose = FALSE)
cat("Trend persistence:", ur_trend$persistence_type, "\n")
```

---

*Continue to [[Integrated Workflows]] →*
