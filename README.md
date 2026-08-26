# Environmental determinants of hepatitis E incidence and the protective association of wastewater treatment: a nationwide Bayesian spatiotemporal analysis of South Korea, 2020–2024

Reproducible analysis code for the Bayesian spatiotemporal study of hepatitis E virus (HEV)
incidence across 223 contiguous districts of South Korea, 2020–2024.

## Analytic approach

District-year HEV notification counts are modeled with a negative binomial likelihood and a
log-population offset, combining 30 pre-specified district-level covariates with a
Besag-York-Mollié (BYM) spatial random effect, a first-order temporal random walk (RW1), and a
Type I space–time interaction, fitted by integrated nested Laplace approximation (R-INLA).

### Integrity statement

The covariate set is **pre-specified and forced into the model**. The only data-driven step is
variance-inflation-factor (VIF < 10) collinearity pruning. **No outcome-driven or
direction-based variable selection is performed** at any stage. The full multiverse
(specification-curve / vibration-of-effects) analysis enumerates 576 pre-specified
specifications and reports the entire distribution of effect estimates, not a selected subset.

## Repository contents

| Path | Description |
|------|-------------|
| `HEV_spatial_reproducible.R` | Main script: data preparation, the M1–M6 model ladder, the selected BYM + RW1 + space–time model, global/residual Moran's I, and the 576-specification multiverse (specification-curve) analysis. |
| `sensitivity/swine_decomposition.R` | Swine farm-count vs. head-count decomposition (specifications SW1–SW4; Additional file 1: Table S4). |
| `sensitivity/partial_year_2020.R` | Refit excluding the partial notification year 2020 (Additional file 1: Table S7). |

The additional sensitivity analyses described in Additional file 1 — the eight-graph neighborhood
robustness classification, the BYM2 reparameterization, restricted spatial regression, the
coastal-distance covariate, Moran-eigenvector spatial filtering, the count-likelihood
comparison (Poisson / negative binomial / zero-inflated), and the multicollinearity
diagnostics — reuse the same data-preparation preamble and standard `R-INLA` / `spdep` calls.

## Data

All covariates derive from publicly accessible official Korean government statistics
(KDCA Infectious Disease Portal; Statistics Korea KOSIS; Ministry of Climate, Energy and
Environment; Ministry of Land, Infrastructure and Transport; HIRA Healthcare Bigdata Hub;
KDCA Community Health Survey). The de-identified district-level analytic dataset is available
from the corresponding author on reasonable request; raw source tables are available from the
cited agencies.

## Reproducing the results

```r
# Requirements: R >= 4.3, packages: INLA (R-INLA), spdep, sf, dplyr
# install.packages("INLA", repos = c(INLA = "https://inla.r-inla-download.org/R/stable"))

# Point to the directory containing the source data files, then:
Sys.setenv(HEV_DATA_DIR = "/path/to/source_data")
source("HEV_spatial_reproducible.R")
```

Determinism: INLA is run single-threaded (`num.threads = "1:1"`) with `set.seed(2024)`. The
deviance information criterion may shift by a few points across INLA versions; the incidence
rate ratios are invariant.

## Citation

Kim S, Chun BC. Environmental determinants of hepatitis E incidence and the protective
association of wastewater treatment: a nationwide Bayesian spatiotemporal analysis of
South Korea, 2020–2024. (Manuscript under review.)

The code archived for this study is deposited in Zenodo:

Kim S, Chun BC. HEV-spatial-Korea: reproducible analysis code for the Bayesian spatiotemporal
analysis of hepatitis E in South Korea, 2020–2024. Zenodo; 2026. https://zenodo.org/records/20805738
(all-versions DOI 10.5281/zenodo.20805737)

## License

Code is released under the MIT License (`LICENSE`).
