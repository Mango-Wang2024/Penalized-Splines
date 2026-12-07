### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 6af1fc34-c52b-4e8c-bba8-32ee1a154490
begin
    using Pkg
    Pkg.activate(mktempdir())
    Pkg.add([
        Pkg.PackageSpec(url="https://github.com/Mango-Wang2024/Unfold.jl.git"),
        Pkg.PackageSpec(url="https://github.com/unfoldtoolbox/UnfoldSim.jl",
                        rev="994f253c2fa0d918357c94180b206732e0b7b2ae"),
        Pkg.PackageSpec(url="https://github.com/Mango-Wang2024/UnfoldPenalizedSplines.jl"),
        Pkg.PackageSpec(name="CSV"),
        Pkg.PackageSpec(name="DataFrames"),
        Pkg.PackageSpec(name="CairoMakie"),
    ])
end

# ╔═╡ a6aef908-2a9c-4a78-b996-35896c42c44e
using Unfold, UnfoldSim, UnfoldPenalizedSplines, CSV, DataFrames, CairoMakie

# ╔═╡ 96cb2e22-4690-4bba-b210-16f2d546ef65
md"""
# Epoched EEG: UnfoldPenalizedSplines vs mgcv

For epoched EEG, UnfoldPenalizedSplines fits every time point on its own, so each spline gets one smoothing strength λ per time point.

This notebook checks those λ against R's mgcv: same data, same spline basis, one REML fit per time point in both.
"""

# ╔═╡ bc013078-9826-42a2-82c6-26e7380e1b5a
md"""
## 1. The tutorial's epoched data

The simulation and the epoching are copied from the tutorial: 2000 events, x₁ has a quadratic effect on the P300, x₂ has no effect. The last epoch runs past the end of the recording and is dropped.
"""

# ╔═╡ dea0ad78-cbb7-4bb8-91fd-d59a256d5785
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
    evts.x2 = rand(UnfoldSim.MersenneTwister(1), size(evts, 1))

    data_epochs, times = Unfold.epoch(data=data, tbl=evts, τ=(-0.1, 0.5), sfreq=100)
    evts_epochs, data_epochs = Unfold.drop_missing_epochs(evts, data_epochs)
    size(data_epochs)  # channels × time points × epochs
end

# ╔═╡ 95116f6f-191c-45e9-bcc2-6eb73cfa7656
md"""
## 2. Fit with UnfoldPenalizedSplines

The tutorial's model. `smoothing_parameters` gives one λ per spline and time point.
"""

# ╔═╡ f0b7b9aa-20a9-4a34-a448-724edff082d4
begin
    formula = @formula(0 ~ 1 + pspl(x1, 20) + pspl(x2, 20))
    model = fit(UnfoldModel, [Any => (formula, times)], evts_epochs, data_epochs)
    ours = smoothing_parameters(model)
end

# ╔═╡ 3a9c6ce6-068d-4c9c-8f7f-18d05bd85724
md"""
## 3. Fit the same data with mgcv

The epochs are written as one long table (one row per epoch and time point), together with the package's knots. [reference.R](reference.R) then fits, at each time point,

`gam(y ~ s(x1, bs="bs", m=c(3,2), k=20) + s(x2, bs="bs", m=c(3,2), k=20), method="REML")`

which is the same cubic B-spline with the same curvature penalty.
"""

# ╔═╡ 3bed6824-362b-446d-b6cb-92602ab24402
mgcv = let dir = mktempdir()
    ntimes = length(times)
    long = DataFrame(
        time = repeat(times, size(evts_epochs, 1)),
        x1 = repeat(evts_epochs.x1, inner=ntimes),
        x2 = repeat(evts_epochs.x2, inner=ntimes),
        y = vec(data_epochs[1, :, :]),
    )
    knots = DataFrame(
        x1 = UnfoldPenalizedSplines.default_knots(evts_epochs.x1, 20),
        x2 = UnfoldPenalizedSplines.default_knots(evts_epochs.x2, 20),
    )
    CSV.write(joinpath(dir, "long.csv"), long)
    CSV.write(joinpath(dir, "knots.csv"), knots)
    run(`Rscript $(joinpath(@__DIR__, "reference.R")) $dir/long.csv $dir/knots.csv $dir/mgcv.tsv`)
    CSV.read(joinpath(dir, "mgcv.tsv"), DataFrame; delim='\t')
end

# ╔═╡ e0f26d9e-62e3-49e3-80d0-98f9e1976885
md"""
## 4. Compare
"""

# ╔═╡ 460600af-894f-48b3-ba36-b42235faaa8a
comparison = let
    r = stack(mgcv, [:lambda_x1, :lambda_x2]; variable_name=:predictor, value_name=:lambda_mgcv)
    r.predictor = replace.(r.predictor, "lambda_" => "")
    j = select(ours, :time, :predictor, :lambda => :lambda_julia)
    # times went through text files, so match them after rounding
    j.time = round.(j.time; digits=3); r.time = round.(r.time; digits=3)
    c = innerjoin(j, r[:, [:time, :predictor, :lambda_mgcv]]; on=[:time, :predictor])
    c.relative_difference = abs.(c.lambda_mgcv ./ c.lambda_julia .- 1)
    c
end

# ╔═╡ 5ca7efe2-6577-44d9-94cb-8d4b705ecf16
let
    fig = Figure(size=(900, 400))
    cap = 9  # λ ≥ 10⁸ (straight line, including Inf) is drawn at this height
    show(λ) = λ >= 1e8 ? cap : log10(λ)
    for (i, p) in enumerate(["x1", "x2"])
        c = comparison[comparison.predictor .== p, :]
        ax = Axis(fig[1, i]; title="$(p == "x1" ? "x₁" : "x₂") spline", xlabel="time (s)", ylabel="log₁₀ λ")
        lines!(ax, c.time, show.(c.lambda_julia); color=:steelblue, label="UnfoldPenalizedSplines")
        scatter!(ax, c.time, show.(c.lambda_mgcv); color=:transparent,
                 strokecolor=:darkorange, strokewidth=1.5, markersize=8, label="mgcv")
        hlines!(ax, [cap]; color=:gray, linestyle=:dash)
        text!(ax, 0.5, cap + 0.15; text="λ ≥ 10⁸: straight line", align=(:right, :bottom), fontsize=12, color=:gray)
        ylims!(ax, 4, cap + 0.8)
    end
    Legend(fig[2, 1:2], fig.content[1]; orientation=:horizontal, framevisible=false)
    save(joinpath(@__DIR__, "lambda_comparison.png"), fig)  # shown in README.md
    fig
end

# ╔═╡ 599e3a2f-6568-4926-b001-3913f3122063
begin
    smooth = comparison[comparison.lambda_julia .< 1e8, :]
    straight = comparison[comparison.lambda_julia .>= 1e8, :]
    md"""
**Result**

- **Curved splines** (λ < 10⁸ in our fit): $(nrow(smooth)) of $(nrow(comparison)). The largest relative λ difference from mgcv is $(round(maximum(smooth.relative_difference); sigdigits=2)).
- **Straight splines** (λ ≥ 10⁸): $(nrow(straight)) of $(nrow(comparison)), $(sum(isinf, straight.lambda_julia)) of them with λ = Inf. mgcv puts all of them at λ ≥ $(round(minimum(straight.lambda_mgcv); sigdigits=2)). At such λ the spline is a straight line, and REML is flat in λ, so the exact number is arbitrary in both programs.

So, at every time point, the package and mgcv estimate the same smoothing.
"""
end

# ╔═╡ Cell order:
# ╠═6af1fc34-c52b-4e8c-bba8-32ee1a154490
# ╠═a6aef908-2a9c-4a78-b996-35896c42c44e
# ╠═96cb2e22-4690-4bba-b210-16f2d546ef65
# ╠═bc013078-9826-42a2-82c6-26e7380e1b5a
# ╠═dea0ad78-cbb7-4bb8-91fd-d59a256d5785
# ╠═95116f6f-191c-45e9-bcc2-6eb73cfa7656
# ╠═f0b7b9aa-20a9-4a34-a448-724edff082d4
# ╠═3a9c6ce6-068d-4c9c-8f7f-18d05bd85724
# ╠═3bed6824-362b-446d-b6cb-92602ab24402
# ╠═e0f26d9e-62e3-49e3-80d0-98f9e1976885
# ╠═460600af-894f-48b3-ba36-b42235faaa8a
# ╠═5ca7efe2-6577-44d9-94cb-8d4b705ecf16
# ╠═599e3a2f-6568-4926-b001-3913f3122063
