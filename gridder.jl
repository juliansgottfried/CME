#!/usr/bin/env julia

using Distributed, SlurmClusterManager
addprocs(SlurmManager())

@everywhere path = "/scratch/users/jgottf/CME"
@everywhere include("$path/helpgridder.jl")
@everywhere import DelimitedFiles as DF
@everywhere cme = DF.readdlm("$path/cmes.csv", ',')[:, 1]

# 1:201
# 202:402
# 403:603
pmap(202:402) do i
    fs.main(cme[i], 500, 5, path)
end
# heatmap(llik, color = :acton)

#=
path = "."
include("$path/helpgridder.jl")
import DelimitedFiles as DF
cme = DF.readdlm("$path/cmes.csv", ',')[:, 1]

for i in eachindex(cme)
    println(i)
    fs.main2(cme[i], 500, 5, path)
end
=#

#=
cme = "c739"
include("$path/helpgridder.jl")
profiles, llik = fs.main(cme, 80, 9, path)
heatmap(llik)
profiles

n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, mu, phi, p, s, X, Y = fs.loaddata(cme, 9, path)
Ts
=#