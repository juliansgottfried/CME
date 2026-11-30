import StochasticDiffEq as SDE
import DiffEqCallbacks as CB
import DelimitedFiles as DF
import Plots

include("sde_functions_8.jl")

xbar = DF.readdlm("xbar.csv", ',')
xbar = xbar[xbar .> 0.005]
Xbar = sum(xbar)
κ = 117

π = 0.045
R0 = 10 .^ (0:0.5:6)
η = 10 .^ (0:0.5:6)

for i in eachindex(R0), j in eachindex(η)
    println("$i, $j")
    if R0[i] / η[j] > 1.787583 continue end
    collector = helper.overbins(Xbar, xbar, κ, π, R0[i], η[j], 42)

    #=
    Plots.plot(collector[:, 63], color = :black, label = false)
    Plots.plot(collector[:, 64], color = :black, label = false)
    Plots.plot(collector[:, 64] ./ collector[:, 63], color = :black, label = false, ylims = (0, 1))

    Plots.histogram(collector[:, 3], color = :white, label = false)
    Plots.histogram(collector[:, 4], color = :white, label = false)
    Plots.histogram(collector[:, 4] ./ collector[:, 3], color = :white, label = false)
    =#

    x = collector[:, 3:2:size(collector)[2]]
    y = collector[:, 4:2:size(collector)[2]]

    # DF.writedlm("simulations/x_$i.csv", x, ',')
    # DF.writedlm("simulations/y_$i.csv", y, ',')

    DF.writedlm("simulations/z_$(i)_$j.csv", y ./ x, ',')
end