include("helpgridder.jl")
using Plots
import DelimitedFiles as DF

cme = "c4"

llik, ret = fs.main(cme, 1.6, 1.8, 6, 8, 100)
heatmap(llik, color = :acton)
ret
DF.writedlm("juliafits/$cme.csv", ret, ',')

0.5594147ret[:, 1]