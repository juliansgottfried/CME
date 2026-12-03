module fs

import DelimitedFiles as DF
import Distributions as D
import LinearAlgebra as LA
import MvNormalCDF as MVN

function empties(n, nbin, naid, ncat)
    Ey = zeros(Float64, nbin)

    AXY = zeros(Float64, 3, 3)
    AxYy = zeros(Float64, 6, 6)

    sXY = zeros(Float64, 2)
    sxYy = zeros(Float64, nbin, 3)

    bXY = zeros(Float64, 3)
    bxYy = zeros(Float64, nbin, 6)

    SigmaXY = zeros(Float64, 3)
    SigmaxYy = zeros(Float64, nbin, 6)

    Sigma22 = zeros(Float64, 2, 2)

    Sigma12 = zeros(Float64, 2)'

    Ycond = zeros(Float64, naid)

    z = zeros(Float64, n)

    theta = zeros(Float64, n)

    probs = zeros(Float64, naid, ncat)

    finalmu = zeros(Float64, ncat)
    finalsigma = zeros(Float64, ncat, ncat)

    (Ey, AXY, AxYy, sXY, sxYy, bXY, bxYy, SigmaXY, SigmaxYy, Sigma22, Sigma12, Ycond, z, theta, probs, finalmu, finalsigma)
end

function prefill!(kappa, P, p, AXY, AxYy, sXY, sxYy, bXY, bxYy)
    AXY[1, 1] = -2kappa
    AxYy[1, 1] = -2kappa
    sXY[1] = sqrt(P * (1 - P))
    sxYy[:, 1] .= sqrt.(p .* (1.0 .- p))
    bXY[1] = -sXY[1] ^ 2
    bxYy[:, 1] .= -sxYy[:, 1] .^ 2
end

function getEY(kappa, eta, R0, P, f)
    (-(kappa + eta - R0 * P) + sqrt((kappa + eta - R0 * P) ^ 2 - 4 * R0 * (-kappa * P * f))) / (2 * R0)
end

function fillEy!(kappa, eta, R0, f, EY, p, Ey)
    Ey .= p * (kappa * f + R0 * EY) / (kappa + eta + R0 * EY)
end

function fillAXY!(kappa, eta, R0, EY, P, AXY)
    AXY[2, 1] = R0 * EY
    AXY[2, 2] = -2kappa - eta + R0 * (P - 2 * EY)
    AXY[3, 2] = 2R0 * EY
    AXY[3, 3] = -2kappa - 2 * eta + 2 * R0 * (P - 2 * EY)
end

function fillAxYy!(kappa, eta, R0, EY, P, AxYy)
    AxYy[2, 2] = -2kappa - eta + R0 * (P - 2EY)
    AxYy[3, 1] = R0 * EY
    AxYy[3, 3] = -2kappa - eta - R0 * EY
    AxYy[4, 4] = -2kappa - 2eta + 2R0 * (P - 2EY)
    AxYy[5, 2] = R0 * EY
    AxYy[5, 5] = -kappa - eta - R0 * EY
    AxYy[6, 3] = 2R0 * EY
    AxYy[6, 6] = -2kappa - 2eta - 2R0 * EY
end

function fillsXY!(EY, sXY)
    sXY[2] = sqrt(EY * (1 - EY))
end

function fillsxYy!(EY, Ey, nbin, sxYy)
    sxYy[:, 2] .= [sqrt(EY * (1.0 - EY)) for _ in 1:nbin]
    sxYy[:, 3] .= sqrt.(Ey .* (1.0 .- Ey))
end

function fillbXY!(sXY, bXY)
    bXY[2] = -sXY[1] * sXY[2]
    bXY[3] = -sXY[2] ^ 2
end

function fillbxYy!(sxYy, bxYy)
    bxYy[:, 2] .= -sxYy[:, 1] .* sxYy[:, 2]
    bxYy[:, 3] .= -sxYy[:, 1] .* sxYy[:, 3]
    bxYy[:, 4] .= -sxYy[:, 2] .^ 2
    bxYy[:, 5] .= -sxYy[:, 2] .* sxYy[:, 3]
    bxYy[:, 6] .= -sxYy[:, 3] .^ 2
end

function fillSigmaXY!(AXY, bXY, SigmaXY)
    SigmaXY .= AXY \ bXY
end

function fillAxYy_i!(i, R0, p, Ey, AxYy)
    AxYy[3, 2] = R0 * (p[i] - Ey[i])
    AxYy[5, 4] = AxYy[3, 2]
    AxYy[6, 5] = 2AxYy[3, 2]
end

function getSigmaxYy_i!(i, AxYy, bxYy, SigmaxYy)
    SigmaxYy[i, :] .= AxYy \ bxYy[i, :]
end

function fillSigmaxYy!(i, R0, p, Ey, AxYy, bxYy, SigmaxYy)
    fillAxYy_i!(i, R0, p, Ey, AxYy)
    getSigmaxYy_i!(i, AxYy, bxYy, SigmaxYy)
end

function fillSigmaxYyloop!(nbin, R0, p, Ey, AxYy, bxYy, SigmaxYy)
    for i in 1:nbin
        fillSigmaxYy!(i, R0, p, Ey, AxYy, bxYy, SigmaxYy)
    end
end

function fillYcond!(EY, SigmaXY, X, P, Ycond)
    @. Ycond = EY + (SigmaXY[2] / SigmaXY[1]) * (X - P)
end

function fillSigma22!(SigmaXY, Sigma22)
    Sigma22[2, 2] = SigmaXY[3]
end

function fillSigma22_i!(SigmaxYy, bin_i, Sigma22)
    Sigma22[1, 1] = SigmaxYy[bin_i, 1]
    Sigma22[2, 1] = SigmaxYy[bin_i, 2]
    Sigma22[1, 2] = SigmaxYy[bin_i, 2]
end

function getSigma12_i!(Sigma12, SigmaxYy, bin_i)
    Sigma12 .= [SigmaxYy[bin_i, 3] SigmaxYy[bin_i, 5]]
end

function getz(bin_i, Ey, Sigma12, Sigma22, x_i, p, Y_i, Ycond_i)
    (Ey[bin_i] + (Sigma12 / Sigma22) * [x_i - p[bin_i]; Y_i - Ycond_i]) / x_i
end

function checkz!(z, i)
    if z[i] < 1e-16 z[i] = 1e-16
    elseif z[i] > 1-1e-16 z[i] = 1-1e-16
    end
end

function grabidx(i, bin, aid)
    (bin[i], aid[i])
end

function fillz!(i, bin, aid, SigmaxYy, Sigma22, Sigma12, Ey, x, p, Y, Ycond, z)
    bin_i, aid_i = grabidx(i, bin, aid)
    fillSigma22_i!(SigmaxYy, bin_i, Sigma22)
    getSigma12_i!(Sigma12, SigmaxYy, bin_i)
    z[i] = getz(bin_i, Ey, Sigma12, Sigma22, x[i], p, Y[aid_i], Ycond[aid_i])
    checkz!(z, i)
end

function fillzloop!(n, bin, aid, SigmaxYy, Sigma22, Sigma12, Ey, x, p, Y, Ycond, z)
    for i in 1:n
        fillz!(i, bin, aid, SigmaxYy, Sigma22, Sigma12, Ey, x, p, Y, Ycond, z)
    end
end

function filltheta!(phi, mu, z, theta)
    @. theta = 1 - exp(phi * (log(phi) - log(mu * z + phi)))
end

function fillprobs!(i, s_i, ncat, pos, theta, probs)
    probs[i, :] .= D.pdf.(D.PoissonBinomial(theta[pos:(pos + s_i - 1)]), 0:(ncat - 1))
end

function pb!(i, s_i, ncat, pos, theta, probs)
    fillprobs!(i, s_i, ncat, pos, theta, probs)
    pos + s_i
end

function pbloop!(naid, s, ncat, theta, probs)
    pos = 1
    for i in 1:naid
        pos = pb!(i, s[i], ncat, pos, theta, probs)
    end
end

function fillfinalmu!(probs, finalmu)
    finalmu .= sum(eachrow(probs))
end

function fillfinalsigma!(probs_i, finalsigma)
    finalsigma .+= LA.diagm(probs_i) .- probs_i * probs_i'
end

function fillfinalsigmaloop!(naid, probs, finalsigma)
    finalsigma .= 0
    for i in 1:naid
        @views fillfinalsigma!(probs[i, :], finalsigma)
    end
end

function getlik1(finalmu, finalsigma, Ts)
    llik, _ = log.(MVN.mvnormcdf(D.MultivariateNormal(finalmu, finalsigma), Ts .- 0.5, Ts .+ 0.5))
    llik
end

function getlik2(Y, Ycond, SigmaXY)
   sum(D.logpdf.(D.Normal.(Ycond, SigmaXY[3] - (SigmaXY[2] / SigmaXY[1]) * SigmaXY[2]), Y))
end

function likbody!(eta, R0,
            n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, X, Y, mu, phi, p, s,
            Ey, AXY, AxYy, sXY, sxYy, bXY, bxYy, SigmaXY, SigmaxYy, Sigma22, Sigma12, Ycond, z, theta, probs, finalmu, finalsigma)
    EY = getEY(kappa, eta, R0, P, f)
    fillEy!(kappa, eta, R0, f, EY, p, Ey)
    fillAXY!(kappa, eta, R0, EY, P, AXY)
    fillAxYy!(kappa, eta, R0, EY, P, AxYy)
    fillsXY!(EY, sXY)
    fillsxYy!(EY, Ey, nbin, sxYy)
    fillbXY!(sXY, bXY)
    fillbxYy!(sxYy, bxYy)
    fillSigmaXY!(AXY, bXY, SigmaXY)
    fillSigmaxYyloop!(nbin, R0, p, Ey, AxYy, bxYy, SigmaxYy)
    fillYcond!(EY, SigmaXY, X, P, Ycond)
    fillSigma22!(SigmaXY, Sigma22)
    fillzloop!(n, bin, aid, SigmaxYy, Sigma22, Sigma12, Ey, x, p, Y, Ycond, z)
    filltheta!(phi, mu, z, theta)
    pbloop!(naid, s, ncat, theta, probs)
    fillfinalmu!(probs, finalmu)
    fillfinalsigmaloop!(naid, probs, finalsigma)
    # getlik1(finalmu, finalsigma, Ts) + getlik2(Y, Ycond, SigmaXY)
    getlik1(finalmu, finalsigma, Ts)
end

function loaddata(cme, path)
    df1 = DF.readdlm("$path/dfs/$(cme)_1.csv", ',')
    dfn = DF.readdlm("$path/dfs/$(cme)_n.csv", ',')
    dfnaid = DF.readdlm("$path/dfs/$(cme)_naid.csv", ',')
    dfnbin = DF.readdlm("$path/dfs/$(cme)_nbin.csv", ',')
    dfncat = DF.readdlm("$path/dfs/$(cme)_ncat.csv", ',')

    n = trunc(Int, df1[1])
    nbin = trunc(Int, df1[2])
    naid = trunc(Int, df1[3])
    kappa = df1[4]
    P = df1[5]
    f = df1[6]
    ncat = trunc(Int, df1[7])

    bin = trunc.(Int, dfn[:, 1])
    x = dfn[:, 2]
    mu = dfn[:, 3]
    phi = dfn[:, 4]
    aid = trunc.(Int, dfn[:, 5])

    p = dfnbin[:, 1]

    s = trunc.(Int, dfnaid)[:, 1]
    Y = dfnaid[:, 2]
    X = dfnaid[:, 3]

    Ts = trunc.(Int, dfncat)[:, 1]
    
    (n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, mu, phi, p, s, X, Y)
end

function makeseq(init, final, m)
    dseq = (final - init) / m
    seq = init:dseq:final
    if length(seq) != m seq = (init + dseq):dseq:final end
    seq
end

function profile(llik, seq, margin)
    if margin == 0 maxlik = llik
    elseif margin == 1 maxlik = maximum.(eachrow(llik))
    elseif margin == 2 maxlik = maximum.(eachcol(llik))
    end
    hatlik, whichone = findmax(maxlik)
    stat = 2(hatlik .- maxlik)
    inter = seq[stat .< 3.841459]
    if size(inter)[1] == 0 return [NaN; NaN; NaN] end
    [minimum(inter); seq[whichone]; maximum(inter)]
end

function main(cme, m, path)
    n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, mu, phi, p, s, X, Y = loaddata(cme, path)

    Ey, AXY, AxYy, sXY, sxYy, bXY, bxYy, SigmaXY, SigmaxYy, Sigma22, Sigma12, Ycond, z, theta, probs, finalmu, finalsigma = empties(n, nbin, naid, ncat)
    prefill!(kappa, P, p, AXY, AxYy, sXY, sxYy, bXY, bxYy)

    R0seq = 1 .- exp.(-makeseq(0, 30, m))
    T0seq = 1 .- exp.(-makeseq(0, 30, m))
    bdmat = [(T0seq[j] / (1 - T0seq[j])) * (1 - R0seq[i]) / P for i in eachindex(R0seq), j in eachindex(T0seq)]
    etamat = [(1 - R0seq[i]) / (1 - T0seq[j]) for i in eachindex(R0seq), j in eachindex(T0seq)]

    llik = ones(Float64, m, m) .* -Inf
    for i in eachindex(R0seq), j in eachindex(T0seq)
        if bdmat[i, j] < 0 || etamat[i, j] < 0 || etamat[i, j] > 1
            llik[i, j] = -Inf
            continue
        end
        try
            llik[i, j] = likbody!(1.0e14etamat[i, j], 1.0e14bdmat[i, j],
                n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, X, Y, mu, phi, p, s,
                Ey, AXY, AxYy, sXY, sxYy, bXY, bxYy, SigmaXY, SigmaxYy, Sigma22, Sigma12, Ycond, z, theta, probs, finalmu, finalsigma)
        catch
        end
    end

    profiles = [profile(llik, R0seq, 1) profile(llik, T0seq, 2) profile(llik, bdmat, 0) profile(llik, etamat, 0)]
    DF.writedlm("$path/profiles/$cme.csv", profiles, ',')
end

function main2(cme, m, path)
    n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, mu, phi, p, s, X, Y = loaddata(cme, path)

    Ey, AXY, AxYy, sXY, sxYy, bXY, bxYy, SigmaXY, SigmaxYy, Sigma22, Sigma12, Ycond, z, theta, probs, finalmu, finalsigma = empties(n, nbin, naid, ncat)
    prefill!(kappa, P, p, AXY, AxYy, sXY, sxYy, bXY, bxYy)

    seq = makeseq(-25, 0, m)

    llik = ones(Float64, m) .* -Inf
    for i in eachindex(seq)
        try
            llik[i] = likbody!(1.0e14exp(seq[i]), 1.0e14exp(seq[i]) / P,
                n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, X, Y, mu, phi, p, s,
                Ey, AXY, AxYy, sXY, sxYy, bXY, bxYy, SigmaXY, SigmaxYy, Sigma22, Sigma12, Ycond, z, theta, probs, finalmu, finalsigma)
        catch
        end
    end

    profiles = [profile(llik, seq, 0)]
    DF.writedlm("$path/profiles/$cme.csv", profiles, ',')
end

end
