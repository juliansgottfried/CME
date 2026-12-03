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
    fs.main(cme[i], 500, 5, path)
end

#=
gather = zeros(Int, size(cme)[1])
for i in eachindex(cme)
    println(i)
    n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, mu, phi, p, s, X, Y = fs.loaddata(cme[i], 5, path)
    gather[i] = sum(Ts[2:ncat] .> 0)
end
DF.writedlm("remove_ncat5.csv", cme[gather .== 0], ',')
=#