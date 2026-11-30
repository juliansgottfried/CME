include("helpgridder.jl")
using Plots
import DelimitedFiles as DF

cme = "c1"

llik, ret = fs.main(cme, 6, 10, 6, 9, 100)
# llik = DF.readdlm("juliafits/$cme.csv", ',')
heatmap(llik, color = :acton)
ret
DF.writedlm("juliafits/$cme.csv", llik, ',')
