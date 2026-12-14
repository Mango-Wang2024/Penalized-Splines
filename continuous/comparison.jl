### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 56fa69e7-b733-4e3d-998f-7723575ab92c
begin
    using Pkg
    Pkg.activate(mktempdir())
    Pkg.add([
        Pkg.PackageSpec(name="Unfold", version="0.8.14"),
        Pkg.PackageSpec(url="https://github.com/unfoldtoolbox/UnfoldSim.jl",
                        rev="994f253c2fa0d918357c94180b206732e0b7b2ae"),
        Pkg.PackageSpec(url="https://github.com/Mango-Wang2024/UnfoldPenalizedSplines.jl", rev="main"),
        Pkg.PackageSpec(name="CSV"),
        Pkg.PackageSpec(name="DataFrames"),
        Pkg.PackageSpec(name="CairoMakie"),
    ])
end

# ╔═╡ 78ad4b3d-a305-4820-ae93-1837aed35c6f
using Unfold, UnfoldSim, UnfoldPenalizedSplines, CSV, DataFrames, CairoMakie, SparseArrays

# ╔═╡ ca2717cd-5f3f-4f4b-92b5-effacba8bc0c
md"""
# Continuous EEG: UnfoldPenalizedSplines vs mgcv

For continuous EEG, Unfold time-expands the design matrix: every column is copied once per lag, and events that come close together write into the same rows. A joint fit of all columns separates their responses (overlap correction). UnfoldPenalizedSplines gives each spline **one** smoothing strength λ, shared by all lags.

This notebook checks those λ, and the fitted effects, against R's mgcv on the tutorial data: the same time-expanded design matrix, REML in both.
"""

# ╔═╡ c1f75d5e-6885-441f-816a-96324ff21941
md"""
## 1. The tutorial's continuous data

The simulation is copied from the tutorial: 2000 events about 0.6 s apart, x₁ has a quadratic effect on the P300, x₂ has no effect, pink noise.
"""

# ╔═╡ 90ae7470-47be-45d4-a5ab-fe3db928f6ff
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
    size(data)  # samples
end

# ╔═╡ ec227e53-a6d3-4782-bb1a-013d4f28d9ab
md"""
## 2. Fit with UnfoldPenalizedSplines

The tutorial's model: lags from −0.1 to 0.5 s. `smoothing_parameters` gives one λ per spline.
"""

# ╔═╡ 3a8175e0-0dda-42d3-ac90-d0ba8e5028d7
begin
    basis = firbasis(τ=(-0.1, 0.5), sfreq=100; interpolate=false)
    formula = @formula(0 ~ 1 + pspl(x1, 20) + pspl(x2, 20))
    model = fit(UnfoldModel, formula, evts, data, basis)
    ours = smoothing_parameters(model)
end

# ╔═╡ 4920ff99-7582-489d-bb3d-d95000cba865
md"""
## 3. Fit the same model with mgcv

The package's time-expanded design matrix X is written to a binary file. Its spline columns are already split into unpenalized columns and penalized columns with an identity penalty (one block per spline, all lags together), so [reference\_tutorial.R](reference_tutorial.R) fits

`bam(y ~ 0 + Xf + Z1 + Z2, paraPen = list(Z1 = list(I), Z2 = list(I)), method = "fREML")`

with one smoothing parameter per spline, as in the package. `bam` works through the 120 198 rows in blocks; fREML maximizes the same REML criterion as `gam`.
"""

# ╔═╡ 106e48dd-3fd5-46d0-b399-8f40919c5709
mgcv = let dir = mktempdir()
    adapter = Unfold.prepare_solver_matrix(Unfold.formulas(model), Unfold.modelmatrix(model))
    n = min(size(adapter.X, 1), length(data))  # Unfold fits the rows that X and the data both cover
    X = sparse(adapter.X[1:n, :])
    I, J, V = findnz(X)
    write(joinpath(dir, "X.bin"), Int32.(I), Int32.(J), V)
    write(joinpath(dir, "y.bin"), Float64.(data[1:n]))
    open(joinpath(dir, "meta.txt"), "w") do io
        println(io, n, " ", size(X, 2), " ", length(V))
        foreach(r -> println(io, join(r, ",")), adapter.random)
    end
    run(`Rscript $(joinpath(@__DIR__, "reference_tutorial.R")) $dir $dir`)
    (lambda = CSV.read(joinpath(dir, "mgcv_lambda.tsv"), DataFrame; delim='\t'),
     coef = CSV.read(joinpath(dir, "mgcv_coef.tsv"), DataFrame; delim='\t').coef,
     size = size(X))
end

# ╔═╡ 24a36ab0-dee1-4c5c-88c8-6878c4304d77
md"""
## 4. Compare λ
"""

# ╔═╡ 53b93818-00b3-43b7-8bef-98009f1fd593
comparison = let
    c = DataFrame(spline = ours.predictor, lambda_julia = ours.lambda,
                  lambda_mgcv = mgcv.lambda.lambda)
    c.relative_difference = abs.(c.lambda_mgcv ./ c.lambda_julia .- 1)
    c
end

# ╔═╡ f839b18a-def1-48dd-affa-9cc5aeb48d12
md"""
## 5. Compare the fitted effects

The mgcv coefficients are put into a copy of the model, so Unfold's `effects` gives both fits on the same grid: x₁ from −5 to 5 at x₂ = 0.5, and x₂ from 0.1 to 0.9 at x₁ = 0.
"""

# ╔═╡ 2f740f07-541a-49cd-a14a-fe3b732bb07b
effects_both = let
    m2 = deepcopy(model)
    Unfold.modelfit(m2).estimate[1, :] .= mgcv.coef
    grids = [(Dict(:x1 => [-5.0, -2.5, 0.0, 2.5, 5.0], :x2 => [0.5]), :x1),
             (Dict(:x1 => [0.0], :x2 => [0.1, 0.3, 0.5, 0.7, 0.9]), :x2)]
    map(grids) do (g, v)
        a, b = effects(g, model), effects(g, m2)
        DataFrame(spline = String(v), value = a[!, v], time = a.time,
                  julia = a.yhat, mgcv = b.yhat)
    end |> x -> vcat(x...)
end

# ╔═╡ 3c1a5690-d206-4e04-bce5-b9b4afce6d77
maximum(abs.(effects_both.julia .- effects_both.mgcv))  # µV

# ╔═╡ b95b8b9c-10a5-423f-b75a-2f7f9cd89635
let
    fig = Figure(size=(900, 400))
    for (i, p) in enumerate(["x1", "x2"])
        e = effects_both[effects_both.spline .== p, :]
        vals = sort(unique(e.value))
        ax = Axis(fig[1, i]; title="$(p == "x1" ? "x₁" : "x₂") spline, λ = $(round(comparison.lambda_julia[i]; sigdigits=4))",
                  xlabel="time (s)", ylabel="fitted EEG (µV)")
        for (k, v) in enumerate(vals)
            d = e[e.value .== v, :]
            col = cgrad(:roma, length(vals); categorical=true)[k]
            lines!(ax, d.time, d.julia; color=col, label=k == 1 ? "UnfoldPenalizedSplines" : nothing)
            scatter!(ax, d.time[1:3:end], d.mgcv[1:3:end]; color=:transparent, strokecolor=col,
                     strokewidth=1.2, markersize=7, label=k == 1 ? "mgcv" : nothing)
        end
        text!(ax, 0.5, 13; text="$(p == "x1" ? "x₁" : "x₂") = $(first(vals)) → $(last(vals))", align=(:right, :top), fontsize=12, color=:gray)
        ylims!(ax, -10, 16)
    end
    Legend(fig[2, 1:2], [LineElement(color=:black), MarkerElement(marker=:circle, color=:transparent, strokecolor=:black, strokewidth=1.2)],
           ["UnfoldPenalizedSplines", "mgcv"]; orientation=:horizontal, framevisible=false)
    save(joinpath(@__DIR__, "effects_comparison.png"), fig)  # shown in README.md
    fig
end

# ╔═╡ fc1fb1c2-88f7-4add-a5bd-835f2a8c4291
md"""
## Result

Both programs find the same λ for each spline (one value shared by all 61 lags) and the same fitted effects; see the table and the maximum difference above. mgcv took $(round(Int, mgcv.lambda.seconds[1])) s for the $(mgcv.size[1]) × $(mgcv.size[2]) design matrix.
"""

# ╔═╡ Cell order:
# ╠═56fa69e7-b733-4e3d-998f-7723575ab92c
# ╠═78ad4b3d-a305-4820-ae93-1837aed35c6f
# ╠═ca2717cd-5f3f-4f4b-92b5-effacba8bc0c
# ╠═c1f75d5e-6885-441f-816a-96324ff21941
# ╠═90ae7470-47be-45d4-a5ab-fe3db928f6ff
# ╠═ec227e53-a6d3-4782-bb1a-013d4f28d9ab
# ╠═3a8175e0-0dda-42d3-ac90-d0ba8e5028d7
# ╠═4920ff99-7582-489d-bb3d-d95000cba865
# ╠═106e48dd-3fd5-46d0-b399-8f40919c5709
# ╠═24a36ab0-dee1-4c5c-88c8-6878c4304d77
# ╠═53b93818-00b3-43b7-8bef-98009f1fd593
# ╠═f839b18a-def1-48dd-affa-9cc5aeb48d12
# ╠═2f740f07-541a-49cd-a14a-fe3b732bb07b
# ╠═3c1a5690-d206-4e04-bce5-b9b4afce6d77
# ╠═b95b8b9c-10a5-423f-b75a-2f7f9cd89635
# ╠═fc1fb1c2-88f7-4add-a5bd-835f2a8c4291
