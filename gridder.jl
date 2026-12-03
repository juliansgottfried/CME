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
pmap(1:201) do i
    fs.main(cme[i], 500, path)
end
# heatmap(llik, color = :acton)

R0seq = 1 .- exp.(-fs.makeseq(0, 30, m))
T0seq = 1 .- exp.(-fs.makeseq(0, 30, m))
bdmat = [(T0seq[j] / (1 - T0seq[j])) * (1 - R0seq[i]) / P for i in eachindex(R0seq), j in eachindex(T0seq)]
etamat = [(1 - R0seq[i]) / (1 - T0seq[j]) for i in eachindex(R0seq), j in eachindex(T0seq)]
