# Simulate one channel of non-overlapping EEG for the t2 time-smoothing check.
# Events follow each other with no gap, so the continuous recording and the
# long table (one row per event and lag) contain exactly the same rows.
using DelimitedFiles, Random, Statistics

out = only(ARGS)
isdir(out) && !isempty(readdir(out)) && error("Output directory is not empty")
mkpath(out)

rng = Xoshiro(20261202)
n, L = 150, 13                       # events and lags (0–120 ms at 100 Hz)
x = 4 .* rand(rng, n) .- 2           # predictor in [-2, 2]
lags = 0:L-1
bump(l, centre, width) = exp(-((l - centre) / width)^2)
# The intercept is the ERP. The predictor's curve and its linear slope both change
# over time, so each of the three t2 blocks has something to estimate.
truth(xi, l) = 2bump(l, 3, 2) + sin(1.5xi) * bump(l, 6, 2.5) + 0.8xi * bump(l, 9, 1.5) + 0.4xi * l / (L - 1)

rows = [(e, x[e], l, truth(x[e], l)) for e in 1:n for l in lags]
y = [r[4] + 0.5randn(rng) for r in rows]
open(joinpath(out, "long.csv"), "w") do io
    println(io, "event,x,lag,y,truth")
    for ((e, xe, l, t), ye) in zip(rows, y)
        println(io, join((e, xe, l, ye, t), ','))
    end
end
# UnfoldPenalizedSplines' default knots for k = 8 (as Unfold's spl): breakpoints at
# k - 2 equally spaced quantiles of the event predictor, end knots repeated.
k = 8
breaks = quantile(x, range(0, 1; length=k - 2))
writedlm(joinpath(out, "knots_x.csv"), vcat(fill(breaks[1], 3), breaks, fill(breaks[end], 3)), ',')
println("Wrote $(length(rows)) rows: $n events × $L lags")
