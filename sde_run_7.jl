import StochasticDiffEq as SDE
import DiffEqCallbacks as CB
import DelimitedFiles as DF
import Plots

include("sde_functions_7.jl")

xbar = DF.readdlm("xbar.csv", ',')
S = size(xbar)[1]
κ = 117.4945
π = 0.04545593
Nt_bd = 10.0 .^ (helper.makeseq(0, 5, 10))
Nt = 1.0e8
R0 = 0.99
Nt_η = Nt .* (1 .- R0 .+ sum(xbar) .* Nt_bd ./ Nt)

for idx in eachindex(bd) helper.runner(idx, 1, S, xbar, κ, π, Nt_bd[idx], Nt_η[idx]) end

log10.(Nt_η)

p = (S, xbar, κ, π, Nt_bd[1], Nt_η[1])

x0 = xbar
y0 = zeros(Float64, S)
u0 = helper.makeu0(x0, y0)

prob = SDE.SDEProblem(helper.f!, helper.g!,
    u0, (0.0, 0.1), p, noise_rate_prototype = helper.setA(S))
sol = SDE.solve(prob, SDE.SOSRA(),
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