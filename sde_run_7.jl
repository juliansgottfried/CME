# import StochasticDiffEq as SDE
# import DiffEqCallbacks as CB
import DelimitedFiles as DF
# import Plots

include("sde_functions_7.jl")

xbar = DF.readdlm("xbar.csv", ',')
S = size(xbar)[1]
κ = 117.4945
Nt = 1.0e14
m = κ / Nt
π = 0.04545593
# bd = exp.(helper.makeseq(-25, log(1 / sum(xbar)), 10))
bd = exp.(helper.makeseq(-25, -14, 10))
η = 1.0e-8 .+ sum(xbar) .* bd
# sum(xbar) .* bd .+ 1 .- η

for idx in eachindex(bd) helper.runner(idx, S, xbar, m, Nt, π, bd[idx], η[idx]) end

#=
p = (S, xbar, m, Nt, π, bd[10], η[10])

x0 = xbar
y0 = zeros(Float64, S)
u0 = helper.makeu0(x0, y0)

prob = SDE.SDEProblem(helper.f!, helper.g!,
    u0, (0.0, Nt / 10.0), p, noise_rate_prototype = helper.setA(S))
sol = SDE.solve(prob, SDE.ImplicitEM(),
     callback = CB.PositiveDomain())

outx, outy = helper.getsol(sol, S)
outz = outy ./ outx
outz[outz .< 0] .= NaN
outz[outz .> 1] .= NaN

removeidx = sum(eachcol(isnan.(outz))) .== 0

outx = outx[removeidx, :]
outy = outy[removeidx, :]
outz = outz[removeidx, :]

timeidx = helper.gettime(sum(removeidx), 42)

Plots.plot(outx[timeidx, :], color = :black, label = false)
Plots.plot(outy[timeidx, :], color = :black, label = false)
Plots.plot(outz[timeidx, :], color = :black, label = false)
=#