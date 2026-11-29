include("helpgridder.jl")
using Plots
import DelimitedFiles as DF

cme = "c30"

llik = fs.main(cme, 1, 7, 1, 7, 100)
heatmap(llik, color = :acton)

DF.writedlm("juliafits/$cme.csv", llik, ",")

1
#=
R0maxlik = maximum.(eachrow(llik))
etamaxlik = maximum.(eachcol(llik))

R0hatlik, whichRO = findmax(R0maxlik)
etahatlik, whicheta = findmax(etamaxlik)

R0stat = 2(R0hatlik .- R0maxlik)
etastat = 2(etahatlik .- etamaxlik)

R0interval = R0seq[R0stat .< 3.841459]
etainterval = etaseq[etastat .< 3.841459]

ret = [minimum(R0interval); R0seq[whichRO]; maximum(R0interval);; 
        minimum(etainterval); etaseq[whicheta]; maximum(etainterval)]
=#
