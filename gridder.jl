include("helpgridder.jl")
using Plots
import DelimitedFiles as DF

cme = "c4"

llik, ret = fs.main(cme, 0, 2, 0, 50, 100)
heatmap(llik, color = :acton)
ret
DF.writedlm("juliafits/$cme.csv", ret, ',')
