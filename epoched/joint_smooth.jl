### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 0828edba-890a-441e-8354-30bd82439366
begin
    using Pkg
    Pkg.activate(mktempdir())
    Pkg.add([
        Pkg.PackageSpec(url="https://github.com/Mango-Wang2024/Unfold.jl.git"),
        Pkg.PackageSpec(url="https://github.com/unfoldtoolbox/UnfoldSim.jl",
                        rev="994f253c2fa0d918357c94180b206732e0b7b2ae"),
        # branch with the roundoff fix (PR #3); switch back to main once it is merged
        Pkg.PackageSpec(url="https://github.com/Mango-Wang2024/UnfoldPenalizedSplines.jl",
                        rev="accept-roundoff-limited"),
        Pkg.PackageSpec(name="CSV"),
        Pkg.PackageSpec(name="DataFrames"),
        Pkg.PackageSpec(name="CairoMakie"),
    ])
end

# ╔═╡ 18d4713b-2f3a-4806-9963-01e36e89576f
using Unfold, UnfoldSim, UnfoldPenalizedSplines, CSV, DataFrames, CairoMakie, Statistics

# ╔═╡ 10d866aa-77a6-4854-8c54-22edceeb8629
md"""
# Epoched EEG: one spline per time point vs one smooth over time

There are two ways to fit a non-linear effect of x₁ in epoched EEG:

| | Model | λ |
| --- | --- | --- |
| **Per time point** (our package now) | a separate spline of x₁ at every time point | one λ per time point (61) |
| **Joint smooth** (mgcv `s(time, x1)`) | one smooth surface over time and x₁ together | one λ for the whole surface |

The joint smooth borrows strength from neighbouring time points, so it could be less noisy. It could also blunt sharp ERP peaks.

**Question:** which one is closer to the true effect? We fit both on the tutorial's simulated data, where the truth is known.
"""

# ╔═╡ 05d14de2-2136-4a09-8f15-c6ac5b079ede
md"""
## 1. Simulate the data (as in the tutorial)

40 values of x₁ × 2 conditions × 25 repetitions = 2000 events. x₁ changes the P300 amplitude by x₁ + 0.2 x₁². The tutorial also has x₂, which has no effect; it is left out here (see the note at the end).
"""

# ╔═╡ ece2f92c-f1b0-40d2-b374-34b28d96023b
begin
    design = UnfoldSim.RepeatDesign(
        UnfoldSim.SingleSubjectDesign(;
            conditions = Dict(
                :condition => ["car", "face"],
                :continuous => collect(range(-5, 5; length=40)),
            ),
            event_order_function = UnfoldSim.shuffle,
        ),
        25,
    )
    p1 = (p100(; sfreq=100), @formula(0 ~ 1), [5], Dict(), 0)
    n1 = (n170(; sfreq=100), @formula(0 ~ 1 + condition), [5, 3], Dict(), 0)
    p3 = (p300(; sfreq=100), @formula(0 ~ 1 + continuous + continuous^2), [5, 1, 0.2], Dict(), 0)
    data, evts = UnfoldSim.predef_eeg(
        UnfoldSim.MersenneTwister(1), design, UnfoldSim.LinearModelComponent, [p1, n1, p3];
        noiselevel=8,
    )
    evts.x1 = evts.continuous
end;

# ╔═╡ 798ae780-bec9-4277-bfa5-ef7eef763693
md"""
Cut the recording into epochs from −0.1 to 0.5 s (the last epoch runs past the end and is dropped):
"""

# ╔═╡ 90b7b9ab-7644-49e5-88bb-85de1805ef6a
begin
    data_epochs, times = Unfold.epoch(data=data, tbl=evts, τ=(-0.1, 0.5), sfreq=100)
    evts_epochs, data_epochs = Unfold.drop_missing_epochs(evts, data_epochs)
    size(data_epochs)  # channels × time points × epochs
end

# ╔═╡ d00b0a6b-085f-4c5f-9570-ad239a8a1969
md"""
## 2. The true effect

Each event's response is the sum of the three simulated components. Averaged over the two conditions (the model has no condition term):

true(t, x₁) = 5 · P100(t) + 6.5 · N170(t) + (5 + x₁ + 0.2 x₁²) · P300(t)

We compare all fits on the same grid as the tutorial plot: x₁ from −2 to 2.
"""

# ╔═╡ 6ac5b7f4-48d6-4bf0-80f3-8fa23b6ca1ad
begin
    x1_grid = collect(range(-2, 2; length=21))
    # component shape at time t (zero before the event and after the component ends)
    shape(b, t) = t < 0 || round(Int, 100t) + 1 > length(b) ? 0.0 : b[round(Int, 100t) + 1]
    true_effect(t, x) = 5shape(p1[1], t) + (5 + 3 * 0.5) * shape(n1[1], t) +
                        (5 + x + 0.2x^2) * shape(p3[1], t)
    truth = DataFrame([(time=t, x1=x, yhat=true_effect(t, x)) for x in x1_grid for t in times])
end

# ╔═╡ 741ab16e-873d-4d74-9c73-8e85aa55a3f2
md"""
## 3. Fit A: one spline per time point (UnfoldPenalizedSplines)

The tutorial's epoched model, with x₁ only.
"""

# ╔═╡ e045908d-57e5-4578-bb4e-b5dc95d2d0a0
per_time_point = let
    model = fit(UnfoldModel, [Any => (@formula(0 ~ 1 + pspl(x1, 20)), times)], evts_epochs, data_epochs)
    e = effects(Dict(:x1 => x1_grid), model)
    select(e, :time, :x1, :yhat)
end

# ╔═╡ 54789042-ce68-42e8-8e53-57e65af924b2
md"""
## 4. Fit B: one smooth over time and x₁ (mgcv)

All epochs go into one long table (one row per epoch and time point), and [joint_smooth.R](joint_smooth.R) fits

`bam(y ~ s(time, x1, k = 300), method = "fREML")`

- `s(time, x1)` treats both axes alike, so time and x₁ are first scaled to [0, 1].
- `k = 300` basis functions; mgcv's default (30) is far too few for the sharp ERP peaks.
- `bam` is mgcv's `gam` for large data. This step takes about 3 minutes.
"""

# ╔═╡ 937fb48f-5489-4a6f-9512-b96279317368
joint_smooth = let dir = mktempdir()
    ntimes = length(times)
    long = DataFrame(
        time = repeat(times, size(evts_epochs, 1)),
        x1 = repeat(evts_epochs.x1, inner=ntimes),
        y = vec(data_epochs[1, :, :]),
    )
    CSV.write(joinpath(dir, "long.csv"), long)
    CSV.write(joinpath(dir, "grid.csv"), select(truth, :time, :x1))
    run(`Rscript $(joinpath(@__DIR__, "joint_smooth.R")) $dir/long.csv $dir/grid.csv $dir/out.csv 300`)
    CSV.read(joinpath(dir, "out.csv"), DataFrame)
end

# ╔═╡ bffbfa4c-b583-4981-afcb-a9d6f5987e92
md"""
## 5. Compare with the truth

Same colours as the tutorial: one line per x₁ value.
"""

# ╔═╡ 78c280e2-1bc0-4339-b139-4838e6d18305
let
    fits = ["Truth" => truth, "A: per time point" => per_time_point, "B: joint smooth s(time, x1)" => joint_smooth]
    fig = Figure(size=(1000, 360))
    for (i, (name, d)) in enumerate(fits)
        ax = Axis(fig[1, i]; title=name, xlabel="time (s)", ylabel=i == 1 ? "µV" : "")
        for x in x1_grid
            r = d[isapprox.(d.x1, x), :]
            lines!(ax, r.time, r.yhat; color=x, colormap=:roma, colorrange=(-2, 2))
        end
        ylims!(ax, -8, 10)
    end
    Colorbar(fig[1, 4]; colormap=:roma, colorrange=(-2, 2), label="x₁")
    save(joinpath(@__DIR__, "joint_smooth_comparison.png"), fig)  # shown in README.md
    fig
end

# ╔═╡ 37af94c2-0765-4d57-bacd-934e7fdd4d55
md"""
How far is each fit from the truth? Root-mean-square error over all time points and x₁ values of the grid, overall and in three time windows:
"""

# ╔═╡ 0e70507e-626b-4c8e-93e8-eb5059df70e6
errors = let
    windows = ["all" => (-0.1, 0.5), "baseline (< 0 s)" => (-0.1, -0.01),
               "P100 + N170 (0–0.2 s)" => (0.0, 0.2), "P300 (0.2–0.5 s)" => (0.2, 0.5)]
    function rmse(d, (a, b))
        # all three tables have the same rows (time × x1 grid); sort to be sure
        e = sort(d, [:x1, :time]); t = sort(truth, [:x1, :time])
        m = a - 1e-9 .<= t.time .<= b + 1e-9
        sqrt(mean((e.yhat[m] .- t.yhat[m]) .^ 2))
    end
    DataFrame(window = first.(windows),
              A_per_time_point = [round(rmse(per_time_point, w); digits=2) for w in last.(windows)],
              B_joint_smooth = [round(rmse(joint_smooth, w); digits=2) for w in last.(windows)])
end

# ╔═╡ 2385ffcf-042e-47ca-aeb6-a2276529f807
md"""
**Result.** The per-time-point fit (A) is closer to the truth in every window: overall error $(errors.A_per_time_point[1]) µV vs $(errors.B_joint_smooth[1]) µV for the joint smooth (B).

The joint smooth shows spread across x₁ where the truth has none (baseline, N170, after 0.4 s). A likely reason: it has one λ for the whole surface, so the bending it needs for the P300 is allowed everywhere else too.

This is one simulated data set with one choice of settings (axes scaled to [0, 1], k = 300).
"""

# ╔═╡ d760ea0e-81e7-432b-9f51-c33f1d23b7a9
md"""
## Notes

- **Overlap.** Neighbouring events are 0.5–0.7 s apart, so in some epochs the baseline still contains the end of the previous event's P300. Both fits ignore this in the same way (only the continuous model removes overlap), so the comparison between them is fair.
- **Why no x₂.** With two terms, `s(time, x1) + s(time, x2)`, both surfaces contain a curve of time alone, so the model is not identifiable and mgcv stops with an error. A proper version needs `te`/`ti` terms, which are not part of this check.
"""

# ╔═╡ Cell order:
# ╠═0828edba-890a-441e-8354-30bd82439366
# ╠═18d4713b-2f3a-4806-9963-01e36e89576f
# ╠═10d866aa-77a6-4854-8c54-22edceeb8629
# ╠═05d14de2-2136-4a09-8f15-c6ac5b079ede
# ╠═ece2f92c-f1b0-40d2-b374-34b28d96023b
# ╠═798ae780-bec9-4277-bfa5-ef7eef763693
# ╠═90b7b9ab-7644-49e5-88bb-85de1805ef6a
# ╠═d00b0a6b-085f-4c5f-9570-ad239a8a1969
# ╠═6ac5b7f4-48d6-4bf0-80f3-8fa23b6ca1ad
# ╠═741ab16e-873d-4d74-9c73-8e85aa55a3f2
# ╠═e045908d-57e5-4578-bb4e-b5dc95d2d0a0
# ╠═54789042-ce68-42e8-8e53-57e65af924b2
# ╠═937fb48f-5489-4a6f-9512-b96279317368
# ╠═bffbfa4c-b583-4981-afcb-a9d6f5987e92
# ╠═78c280e2-1bc0-4339-b139-4838e6d18305
# ╠═37af94c2-0765-4d57-bacd-934e7fdd4d55
# ╠═0e70507e-626b-4c8e-93e8-eb5059df70e6
# ╠═2385ffcf-042e-47ca-aeb6-a2276529f807
# ╠═d760ea0e-81e7-432b-9f51-c33f1d23b7a9
