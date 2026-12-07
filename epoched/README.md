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

## One smooth over time: `s(time, x1)`

[joint_smooth.jl](joint_smooth.jl) (Pluto notebook, see [joint_smooth.html](joint_smooth.html)) asks a different question: is one smooth over time and x₁ together, mgcv's `s(time, x1)` as fitted by [joint_smooth.R](joint_smooth.R), closer to the true effect than the package's spline per time point? Both use the same tutorial epochs with x₁ only (`s(time, x1) + s(time, x2)` is not identifiable in mgcv). The truth is known from the simulation.

![Truth, per-time-point fit and joint smooth s(time, x1): one line per x₁ value](joint_smooth_comparison.png)

| Root-mean-square error to the truth (µV) | Per time point | Joint smooth |
| --- | --- | --- |
| All time points | 0.50 | 0.76 |
| Baseline (< 0 s) | 0.41 | 0.76 |
| P100 + N170 (0–0.2 s) | 0.56 | 0.86 |
| P300 (0.2–0.5 s) | 0.49 | 0.68 |

The per-time-point fit is closer to the truth in every window. The joint smooth spreads across x₁ where the truth has none. This is one data set with one choice of settings (axes scaled to [0, 1], k = 300).
