# Epoched EEG: mgcv reference

[Project overview](../README.md)

For epoched EEG, [UnfoldPenalizedSplines.jl](https://github.com/Mango-Wang2024/UnfoldPenalizedSplines.jl) fits every time point on its own, so each spline gets one smoothing strength λ per time point. This folder checks those λ against mgcv on the package tutorial's epoched data (1999 epochs × 61 time points, two splines with k = 20).

- [reference.R](reference.R) fits `gam(y ~ s(x1, bs="bs", m=c(3,2), k=20) + s(x2, bs="bs", m=c(3,2), k=20), method="REML")` at each time point, with the package's knots.
- [comparison.jl](comparison.jl) is a Pluto notebook: it simulates the data as the tutorial does, fits the package, runs reference.R and compares. Open [comparison.html](comparison.html) to see the result without running it.

## Result

![λ per time point: UnfoldPenalizedSplines (line) and mgcv (circles), for the x₁ and x₂ splines; λ ≥ 10⁸ is drawn at the dashed line](lambda_comparison.png)

- 80 of 122 λ (2 splines × 61 time points) are below 10⁸ and agree with mgcv within a relative difference of 2.6e-4.
- The other 42 are at least 10⁸ in both programs (27 are Inf in the package; mgcv gives at least 3.6e12). There the spline is a straight line and REML is flat in λ, so the exact value is arbitrary.

mgcv's default convergence tolerance gives differences of a few percent for λ above about 10⁶, where REML is nearly flat, so reference.R tightens it.
