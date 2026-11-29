include("helpgridder.jl")
using Plots
import DelimitedFiles as DF

cme = "c4"

llik, ret = fs.main(cme, 0, 7, 3.5, 5, 100)
# llik = DF.readdlm("juliafits/$cme.csv", ',')
heatmap(llik, color = :acton)
ret

# DF.writedlm("juliafits/$cme.csv", llik, ',')
