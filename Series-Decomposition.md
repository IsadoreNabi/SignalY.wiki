# Series Decomposition

SignalY implements three spectral decomposition methods for extracting trend, cycle, and residual components from univariate time series. Each method embodies different assumptions about the data-generating process.

| Method | Assumption | Strength | Limitation |
|--------|-----------|----------|------------|
| **Wavelet (MODWT)** | Multi-scale superposition | Rigorous variance decomposition by frequency | Requires series length ≥ 2^J |
| **EMD** | Non-linear, non-stationary oscillation | Fully data-adaptive, no basis functions | Sensitivity to boundary conditions |
| **HP-GC** | Unobserved components with Bayesian priors | Data-driven λ estimation via MCMC | Computationally intensive (Gibbs sampler) |

---

## Wavelet Decomposition (MODWT)

`filter_wavelet()` performs Maximal Overlap Discrete Wavelet Transform using Daubechies wavelets (Percival & Walden, 2000). The signal is decomposed into detail levels D₁, D₂, ..., D_J capturing progressively lower-frequency oscillations, plus a smooth component S_J capturing the long-run trend.

### Basic Usage

```r
wav <- filter_wavelet(
  y = Y,                      # Numeric vector
  wf = "la8",                 # Wavelet filter: "la8", "haar", "d4", etc.
  J = 4,                      # Number of decomposition levels
  levels_to_combine = c(3, 4),# Detail levels to combine as "trend"
  first_difference = FALSE,   # Difference before decomposing
  verbose = FALSE
)
```

### Output Structure

```r
wav$trend              # Combined signal from selected detail levels (D3+D4)
wav$smooth_level       # Smooth component S_J (long-run trend)
wav$details            # List of all detail levels D1, ..., D_J
wav$first_difference   # Whether first-differencing was applied
wav$diagnostics        # List containing:
  $variance_proportion # Proportion of variance at each detail level
  $total_variance      # Total signal variance
```

### Scale-Frequency Correspondence

For quarterly data (4 observations/year) with `J = 4`:

| Level | Period Range | Economic Interpretation |
|-------|-------------|------------------------|
| D1 | 2–4 quarters | Noise, very short-term |
| D2 | 4–8 quarters | Short-term fluctuations |
| D3 | 8–16 quarters | Business cycle (2–4 years) |
| D4 | 16–32 quarters | Medium-term cycle (4–8 years) |
| S4 | > 32 quarters | Long-run trend |

Combining D3+D4 via `levels_to_combine = c(3, 4)` captures the conventional business cycle band.

### Full Parameters

```r
filter_wavelet(
  y,                          # Numeric vector
  wf = "la8",                 # Wavelet filter family
  J = 4,                      # Decomposition depth
  boundary = "periodic",      # Boundary handling: "periodic" or "reflection"
  levels_to_combine = c(3, 4),# Detail levels for combined trend
  first_difference = FALSE,   # Apply first-differencing
  verbose = FALSE
)
```

---

## Empirical Mode Decomposition (EMD)

`filter_emd()` implements the Huang et al. (1998) algorithm for decomposing a signal into Intrinsic Mode Functions (IMFs) ordered from highest to lowest frequency, plus a residue that captures the monotonic trend. Unlike wavelet methods, EMD is fully **data-adaptive**: no pre-specified basis functions or frequency bands.

### Basic Usage

```r
emd <- filter_emd(
  y = Y,                      # Numeric vector
  boundary = "periodic",      # Boundary condition
  verbose = FALSE
)
```

### Output Structure

```r
emd$trend              # Alias for the residue (long-run trend)
emd$residue            # The monotonic residue component
emd$imfs               # Matrix of IMFs (n x n_imfs), columns ordered fast → slow
emd$n_imfs             # Number of IMFs extracted
emd$diagnostics        # List containing:
  $imf_periods         # Estimated dominant period of each IMF
  $imf_variances       # Variance of each IMF
  $variance_proportions# Proportion of total variance per IMF
```

### IMF Interpretation

- **IMF 1**: Highest-frequency oscillation (noise + short-term dynamics)
- **IMF 2, 3, ...**: Progressively lower-frequency oscillatory modes
- **Residue**: The non-oscillatory trend (monotonic at convergence)

The residue is the natural analog of the wavelet smooth component S_J and typically has the strongest correlation with any embedded deterministic trend.

### Full Parameters

```r
filter_emd(
  y,                          # Numeric vector
  boundary = "periodic",      # "periodic", "symmetric", "none"
  max_imf = NULL,             # Maximum number of IMFs (NULL = auto)
  stop_rule = "type1",        # Sifting stop rule
  tol = NULL,                 # Sifting tolerance
  max_sift = 20,              # Maximum sifting iterations per IMF
  verbose = FALSE
)
```

---

## HP-GC Bayesian Filter

`filter_hpgc()` implements the Grant & Chan (2017) embedded Hodrick-Prescott filter within an unobserved-components framework. Unlike the classical HP filter with a fixed λ, this approach estimates the smoothing parameter from the data using a Gibbs sampler with configurable priors.

### Basic Usage

```r
hpgc <- filter_hpgc(
  y = Y,                      # Numeric vector
  prior_config = "weak",      # Prior: "weak", "informative", or "empirical"
  n_chains = 4,               # Number of Gibbs sampler chains
  iterations = 20000,         # Total iterations per chain
  burnin = 5000,              # Burn-in iterations to discard
  verbose = FALSE
)
```

### Output Structure

```r
hpgc$trend             # Posterior mean of the trend component
hpgc$cycle             # Posterior mean of the cycle component (y - trend)
hpgc$settings          # List containing:
  $prior_name          # Prior configuration used
  $n_chains            # Number of chains run
  $iterations          # Iterations per chain
  $burnin              # Burn-in discarded
hpgc$dic               # List containing:
  $DIC                 # Deviance Information Criterion
  $pD                  # Effective number of parameters
  $D_bar               # Posterior mean deviance
hpgc$diagnostics       # List containing:
  $mean_acceptance     # Mean acceptance rate across chains
  $convergence_check   # Gelman-Rubin diagnostic information
```

### Prior Configurations

| Prior | λ Behavior | Use Case |
|-------|-----------|----------|
| **`"weak"`** | Wide prior; λ learned almost entirely from data | Default for exploratory analysis |
| **`"informative"`** | Centered on conventional values (e.g., 1600 for quarterly) | When economic theory guides smoothing |
| **`"empirical"`** | Prior calibrated from signal-to-noise ratio | Data-driven alternative |

### Full Parameters

```r
filter_hpgc(
  y,                          # Numeric vector (minimum 15 observations)
  prior_config = "weak",      # "weak", "informative", "empirical", or custom list
  n_chains = 4,               # Number of Gibbs sampler chains
  iterations = 20000,         # Iterations per chain
  burnin = 5000,              # Burn-in to discard
  verbose = FALSE
)
```

> **Note:** `filter_hpgc()` uses a pure R Gibbs sampler and does **not** require CmdStan. It is available on any system with base R.

---

## Applying All Filters Simultaneously

`filter_all()` runs Wavelet, EMD, and HP-GC on the same series and returns all three results:

```r
all_filters <- filter_all(
  y = Y,
  wavelet_wf = "la8",
  wavelet_J = 4,
  wavelet_levels = c(3, 4),
  hpgc_prior = "weak",
  verbose = TRUE
)

# Access individual results
all_filters$wavelet   # filter_wavelet() result
all_filters$emd       # filter_emd() result
all_filters$hpgc      # filter_hpgc() result
```

---

## Choosing a Decomposition Method

| Scenario | Recommended Method |
|----------|-------------------|
| Series is approximately stationary within bands | Wavelet |
| Highly non-stationary, non-linear dynamics | EMD |
| Classical trend-cycle with uncertain λ | HP-GC |
| Need formal variance decomposition by scale | Wavelet |
| No frequency-band assumptions; let data speak | EMD |
| Want Bayesian credibility intervals on trend | HP-GC |
| Comparing multiple decompositions | `filter_all()` |

---

*Continue to [[Unit Root Analysis]] →*
