import DelimitedFiles as DF
import StatsBase as SB

xbar = DF.readdlm("xbar.csv", ',')[:, 1]
xbar = [xbar; 1.0 - sum(xbar)]
S = size(xbar)[1]
π = 0.04545593
κ = 117.4945
Nt = 2000
m = κ / Nt
δ = 1 / Nt
β = 1 / Nt
death = δ * Nt

J = 100000
n = zeros(Int, S, J)
n[:, 1] .= trunc.(Int, xbar .* Nt)
i = zeros(Int, S, J)
w = zeros(Float64, S)
for j in 2:J
    if j % 1000 == 0 println(j) end
    n[:, j] .= n[:, j - 1]
    i[:, j] .= i[:, j - 1]
    FOI = β * (sum(n[1:(S - 1), j]) - sum(i[1:(S - 1), j])) * sum(i[1:(S - 1), j]) / Nt
    if rand() < death / (death + FOI)
        w .= n[:, j] ./ Nt
        death_idx = SB.sample(1:S, SB.Weights(w), 1)[1]
        if death_idx < S && rand() < i[death_idx, j] / n[death_idx, j]
            i[death_idx, j] -= 1
        end
        n[death_idx, j] -= 1
        w .= n[:, j] ./ Nt
        if rand() < m
            migrate_idx = SB.sample(1:S, SB.Weights(xbar), 1)[1]
            if migrate_idx < S && rand() < π
                i[migrate_idx, j] += 1
            end
            n[migrate_idx, j] += 1
        else
            rep_idx = SB.sample(1:S, SB.Weights(w), 1)[1]
            if rep_idx < S && rand() < i[rep_idx, j] / n[rep_idx, j]
                i[rep_idx, j] += 1
            end
            n[rep_idx, j] += 1
        end
    else
        w .= (n[:, j] .- i[:, j]) ./ Nt
        infect_idx = SB.sample(1:(S - 1), SB.Weights(w[1:(S - 1)]), 1)[1]
        i[infect_idx, j] += 1
    end
end

# Plots.plot(1:J, n', label = false)
# Plots.plot(1:J, i', label = false)
z = i ./ n
z[isnan.(z)] .= 0.0
Plots.plot(1:J, z', label = false, color = :black)
