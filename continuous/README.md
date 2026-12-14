# Continuous EEG: mgcv reference

[Project overview](../README.md)

For continuous EEG, Unfold time-expands the design matrix: every spline column is copied once per lag, and overlapping events write into the same rows. [UnfoldPenalizedSplines.jl](https://github.com/Mango-Wang2024/UnfoldPenalizedSplines.jl) gives each spline one smoothing strength λ, shared by all lags. This folder checks that λ against mgcv on simulated continuous EEG with overlap.

## Data and model

[fit_package.jl](scripts/fit_package.jl) simulates one channel at 100 Hz: 300 events, 0.25–0.45 s apart, so the windows (−0.1 … 0.5 s) of neighbouring events overlap; the response has an early peak that does not depend on x and a late peak whose size is a curve in x; white noise with SD 2. It fits `1 + pspl(x, 8)` with the package (package main 01c2267, registered Unfold 0.8.14) and saves the time-expanded design matrix (10543 rows × 488 columns, 366 penalized) and the fit.

[reference.R](scripts/reference.R) fits the same design matrix with `gam(y ~ 0 + Xf + Z, paraPen = list(Z = list(I)), method = "REML")`. In the package's matrix the spline columns of every lag are already split into unpenalized columns and penalized columns with an identity penalty, so one `paraPen` term with one smoothing parameter for all lags is exactly the package's model.

```sh
julia --project=continuous continuous/scripts/fit_package.jl continuous/data
Rscript continuous/scripts/reference.R continuous/data continuous/outputs
```

## Result

| | mgcv 1.9-4 | package | difference |
| --- | --- | --- | --- |
| λ | 269.4337 | 269.4337 | 2.1 × 10⁻⁹ relative |
| σ² | 3.927047 | 3.927047 | |
| fitted values | | | at most 1.1 × 10⁻⁹ |

This checks the REML fit on a time-expanded matrix with overlap. The spline basis and penalty themselves are checked against mgcv in the five reference cases (Stage 2).
