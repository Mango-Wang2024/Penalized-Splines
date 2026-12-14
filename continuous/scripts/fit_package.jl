# Continuous (time-expanded) mgcv check, package side.
# Simulates one channel of continuous EEG with overlapping events, fits
# 1 + pspl(x, 8) over the lags −0.1 … 0.5 s with UnfoldPenalizedSplines (one λ shared
# by all lags), and saves the design matrix, the data and the package's fit for reference.R.
#
#   julia --project=continuous continuous/scripts/fit_package.jl continuous/data
using Unfold, UnfoldPenalizedSplines, DataFrames, DelimitedFiles, Random, SparseArrays

out = only(ARGS); mkpath(out)
rng = MersenneTwister(1)
sfreq, nevents = 100, 300
τ = (-0.1, 0.5)
# Onsets 0.25–0.45 s apart, shorter than the 0.6 s window, so neighbouring responses overlap.
onsets = 50 .+ cumsum(rand(rng, 25:45, nevents))
x = rand(rng, nevents) .* 10 .- 5
# Response: an early peak that does not depend on x, and a late peak whose size is a curve in x.
bump(t, c, w) = exp(-((t - c) / w)^2)
response(t, x) = 4bump(t, 0.1, 0.03) + (2 + 3sin(x / 2) + 0.1x^2) * bump(t, 0.3, 0.06)
n = last(onsets) + 80
y = 2randn(rng, n)                                  # white noise, SD 2
for (o, xe) in zip(onsets, x), l in -10:50
    y[o + l] += response(l / sfreq, xe)
end
evts = DataFrame(latency=onsets, x=x)

basis = firbasis(τ=τ, sfreq=sfreq; interpolate=false)
m = fit(UnfoldModel, [Any => (@formula(0 ~ 1 + pspl(x, 8)), basis)], evts, reshape(y, 1, :))
adapter = Unfold.prepare_solver_matrix(Unfold.formulas(m), Unfold.modelmatrix(m))
X = sparse(adapter.X)
rows = size(X, 1)                                   # Unfold fits the rows that X covers
fitinfo = only(Unfold.modelfit(m).info.fits)
coef = vec(Unfold.coef(m))

I, J, V = findnz(X)
writedlm(joinpath(out, "X_triplets.csv"), [["i" "j" "v"]; hcat(I, J, V)], ',')
writedlm(joinpath(out, "y.csv"), [["y"]; y[1:rows]], ',')
writedlm(joinpath(out, "penalized_columns.csv"), [["column"]; only(adapter.random)], ',')
writedlm(joinpath(out, "package_fit.csv"),
         [["lambda" "sigma2" "objective"]; fitinfo.lambda[1] fitinfo.sigma2 fitinfo.objective], ',')
writedlm(joinpath(out, "package_fitted.csv"), [["fitted"]; X * coef], ',')
println("rows $rows, columns $(size(X, 2)), penalized $(length(only(adapter.random))), λ $(fitinfo.lambda[1])")
