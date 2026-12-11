module helper

import StochasticDiffEq as SDE
import DelimitedFiles as DF

μx(x, xbar, m) = @. m * (xbar - x)
μy(x, y, Y, xbar, m, π, bd, η) = @. m * (xbar * π - y) - η * y + bd * Y * (x - y)

σ2xx(x, Nt) = @. 2x * (1 - x) / Nt
σ2yy(y, Nt) = @. 2y * (1 - y) / Nt
σ2xy(x, y, Nt) = @. 2y * (1 - x) / Nt

function load(u, S)
    (u[1:2:2S], u[2:2:2S])
end

function f!(du, u, p, t)
    S, xbar, m, Nt, π, bd, η = values(p)
    x, y = load(u, S)
    Y = sum(y)
    du[1:2:2S] .= μx(x, xbar, m)
    du[2:2:2S] .= μy(x, y, Y, xbar, m, π, bd, η)
end

function gloop!(du, S, s11, s22, s12)
    for i in 1:S
        idx = 2(i - 1)
        du[idx .+ (1:2), idx + 1] .= [s11[i]; s12[i]]
        du[idx .+ (1:2), idx + 2] .= [s12[i]; s22[i]]
        @views du[idx .+ (1:2), idx .+ (1:2)] .= abs.(sqrt(du[idx .+ (1:2), idx .+ (1:2)]))
    end    
end

function g!(du, u, p, t)
    S, xbar, m, Nt, π, bd, η = values(p)
    x, y = load(u, S)
    gloop!(du, S, σ2xx(x, Nt), σ2yy(y, Nt), σ2xy(x, y, Nt))
end

function setA(S)
    A = zeros(Float64, 2S, 2S)
    for i in 1:S
        idx = 2(i - 1)
        A[idx .+ (1:2), idx .+ (1:2)] .= oneunit(Float64)
    end
    A
end

function makeu0(x0, y0)
    [x0 y0]'[:]
end

function getsol(sol, S)
    outu = (reduce(hcat, [sol.u[i] for i in eachindex(sol.t)])')
    outx = outu[:, 1:2:2S]
    outy = outu[:, 2:2:2S]

    # outx[outx .> 1] .= 1
    # outx[outx .< 0] .= 0
    # outy[outy .> outx] .= outx[outy .> outx]
    # outy[outy .< 0] .= 0

    (outx, outy)
end

function gettime(T, J)
    stepper = div(T, J) == 0 ? 1 : div(T, J)
    min(div(T, 2), J):stepper:T
end

function makeseq(init, final, m)
    dseq = (final - init) / m
    seq = init:dseq:final
    if length(seq) != m seq = (init + dseq):dseq:final end
    seq
end

function runner(i)
    DF.writedlm("simulations/x_$i.csv", outx[timeidx, :], ',')
    DF.writedlm("simulations/y_$i.csv", outy[timeidx, :], ',')
end

end