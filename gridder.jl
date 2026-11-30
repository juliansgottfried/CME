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
pmap(403:603) do i
    fs.main(cme[i], 0, 5, 0, 15, 500, path)
end

# heatmap(llik, color = :acton)
