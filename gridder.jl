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
pmap(1:100) do i
    fs.main(cme[i], 500, 5, path)
end

path = "."
include("$path/helpgridder.jl")
import DelimitedFiles as DF
cme = DF.readdlm("$path/cmes.csv", ',')[:, 1]
ret = fs.main("c4", 200, 5, path)
ret[1]
ret[2]
ret[3]