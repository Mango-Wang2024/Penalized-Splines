# Time smoothing (t2): mgcv reference

[Project overview](../README.md)

This folder checks the t2 time smoothing of [UnfoldPenalizedSplines.jl](https://github.com/Mango-Wang2024/UnfoldPenalizedSplines.jl) against mgcv. In a continuous Unfold model, each spline column is repeated once per lag. t2 also smooths the spline across lags, as a tensor product of two marginals (Wood, Scheipl & Faraway 2013, [Stat. Comput. 23:341–360](https://doi.org/10.1007/s11222-012-9314-z)):

- **x**: the cubic B-spline over predictor values with its curvature penalty, centered;
- **lag**: Unfold's FIR basis (one indicator per lag) with a second-difference penalty.

Each marginal penalty is split into penalized directions $R$ and unpenalized directions $N$, as in [DERIVATION.md](../DERIVATION.md) section 3. For the lag marginal, $N$ is a constant and a linear trend over lags. The tensor product then has four blocks:

| Block | Name in `smoothing_parameters` | Meaning |
| --- | --- | --- |
| $N_x\otimes N_t$ | (unpenalized) | Linear slope with a constant or linear time course |
| $R_x\otimes N_t$ | `x` | Curve with a constant or linear time course |
| $N_x\otimes R_t$ | `time` | Linear slope changing smoothly over time |
| $R_x\otimes R_t$ | `x × time` | Curve changing smoothly over time |

Each penalized block has an identity penalty and its own variance, so REML estimates three smoothing strengths per spline.

## Data

[generate.jl](scripts/generate.jl) simulates one channel: 150 events × 13 lags (0–120 ms at 100 Hz), noise SD 0.5. Events follow each other without gaps, so the continuous recording that Unfold fits and the long table that mgcv fits contain the same rows. The predictor's curve and its linear slope both change over time, so each block has something to estimate. The spline has $k=8$ basis functions with the package's default knots, as in Unfold's `spl`: breakpoints at equally spaced quantiles of the events' predictor values, end knots repeated.

## Reference

[reference.R](scripts/reference.R) fits `gamm(y ~ 0 + factor(lag) + t2(event, lag, bs=c("given","fir")), method="REML")`. The two custom marginal classes give mgcv exactly the marginals above; `factor(lag)` is Unfold's intercept ERP. mgcv rescales each marginal (`nat.param`, `unit.fnorm`), so the script maps each block onto ours and checks that the two differ only by a scale times an orthogonal rotation (errors below 1e-13). It then converts mgcv's smoothing parameters to ours.

Run from the repository root:

```sh
julia --startup-file=no --project=. time_smoothing/scripts/generate.jl time_smoothing/data
Rscript time_smoothing/scripts/reference.R time_smoothing/data time_smoothing/outputs/r_reference
```

## Result

The package's test `test/test-time.jl` fits the same data through Unfold and compares with [outputs/r_reference](outputs/r_reference) (mgcv 1.9-4):

| Block | λ (mgcv) | Relative λ difference |
| --- | --- | --- |
| `x` | 14.554 | 3.4 × 10⁻⁶ |
| `time` | 0.48105 | 7.7 × 10⁻⁶ |
| `x × time` | 363.98 | 1.8 × 10⁻⁶ |

Fitted values agree within 4.2 × 10⁻⁷ and the REML criterion within 3 × 10⁻¹⁰.
