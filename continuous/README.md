# Continuous EEG: mgcv reference

[Project overview](../README.md)

For continuous EEG, Unfold time-expands the design matrix: every spline column is copied once per lag, and overlapping events write into the same rows. [UnfoldPenalizedSplines.jl](https://github.com/Mango-Wang2024/UnfoldPenalizedSplines.jl) gives each spline one smoothing strength λ, shared by all lags. This folder checks that λ against mgcv on simulated continuous EEG with overlap.

## Tutorial data (Pluto notebook)

[comparison.jl](comparison.jl) is a Pluto notebook, built like [the epoched one](../epoched/comparison.jl): it simulates the package tutorial's continuous EEG (2000 events, pink noise), fits `1 + pspl(x1, 20) + pspl(x2, 20)` over the lags −0.1 … 0.5 s with the package, writes the time-expanded design matrix (120 198 × 2379), and runs [reference\_tutorial.R](reference_tutorial.R): `bam(y ~ 0 + Xf + Z1 + Z2, paraPen = …, method = "fREML")`, one smoothing parameter per spline for all lags. It then compares λ and the fitted effects (mgcv's coefficients put into a copy of the model). Open [comparison.html](comparison.html) to see the result without running it; mgcv needs about 13 minutes and up to 18 GB (with R's reference BLAS).

![Fitted effects over time: UnfoldPenalizedSplines (lines) and mgcv (circles), for the x₁ spline (x₁ from −5 to 5) and the x₂ spline (x₂ from 0.1 to 0.9)](effects_comparison.png)

| Spline | λ (package) | λ (mgcv 1.9-4) | Relative difference |
| --- | --- | --- | --- |
| x₁ | 1.5802 × 10⁵ | 1.5802 × 10⁵ | 1.3 × 10⁻⁶ |
| x₂ | 6.5659 × 10⁶ | 6.5654 × 10⁶ | 8.2 × 10⁻⁵ |

The fitted effects differ by at most 8.0 × 10⁻⁶ µV. x₂ has no true effect, so its λ is large and REML is nearly flat there; the difference stays below the project's 1e-4 threshold for parameters.

## Small example: data and model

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
