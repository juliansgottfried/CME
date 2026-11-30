#!/usr/bin/env julia

using Distributed, SlurmClusterManager
addprocs(SlurmManager())

@everywhere path = "/scratch/users/jgottf/CME"
@everywhere include("$path/helpgridder.jl")
@everywhere import DelimitedFiles as DF

@everywhere cme = DF.readdlm("$path/cmes.csv", ',')[:, 1]

pmap(eachindex(cme)) do i
    fs.main(cme[i], 0, 5, 0, 15, 1000, path)
end

# heatmap(llik, color = :acton)
