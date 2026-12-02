# Simulate one channel of non-overlapping EEG for the t2 time-smoothing check.
# Events follow each other with no gap, so the continuous recording and the
# long table (one row per event and lag) contain exactly the same rows.
using DelimitedFiles, Random

out = only(ARGS)
isdir(out) && !isempty(readdir(out)) && error("Output directory is not empty")
mkpath(out)

rng = Xoshiro(20261202)
n, L = 150, 13                       # events and lags (0–120 ms at 100 Hz)
x = 4 .* rand(rng, n) .- 2           # predictor, inside the knot interval [-2, 2]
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
# Uniform cubic knots for k = 8 basis functions over [-2, 2] (mgcv's bs layout).
writedlm(joinpath(out, "knots_x.csv"), collect(range(-4.4, 4.4; length=12)), ',')
println("Wrote $(length(rows)) rows: $n events × $L lags")
