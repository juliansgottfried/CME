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
pmap(eachindex(cme)) do i
    fs.main(cme[i], 0, 1, 0, 14, 500, path)
end

# heatmap(llik, color = :acton)
