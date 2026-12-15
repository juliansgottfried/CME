module fs

import DelimitedFiles as DF
import Distributions as D
import LinearAlgebra as LA
import MvNormalCDF as MVN

function empties(n, nbin, naid, ncat)
    Ey = zeros(Float64, nbin)
    Ey_ind = zeros(Float64, nbin)

    AXY = zeros(Float64, 3, 3)
    AxYy = zeros(Float64, 6, 6)
    Axy_ind = zeros(Float64, 3, 3)

    sXY = zeros(Float64, 2)
    sxYy = zeros(Float64, nbin, 3)
    sxy_ind = zeros(Float64, nbin, 2)

    bXY = zeros(Float64, 3)
    bxYy = zeros(Float64, nbin, 6)
    bxy_ind = zeros(Float64, nbin, 3)

    SigmaXY = zeros(Float64, 3)
    SigmaxYy = zeros(Float64, nbin, 6)
    Sigmaxy_ind = zeros(Float64, nbin, 3)

    Sigma22 = zeros(Float64, 2, 2)

    Sigma12 = zeros(Float64, 2)'

    Ycond = zeros(Float64, naid)

    z = zeros(Float64, n)
    z_ind = zeros(Float64, n)

    theta = zeros(Float64, n)
    theta_ind = zeros(Float64, n)

    probs = zeros(Float64, naid, ncat)
    probs_ind = zeros(Float64, naid, ncat)

    finalmu = zeros(Float64, ncat)
    finalmu_ind = zeros(Float64, ncat)

    finalsigma = zeros(Float64, ncat, ncat)
    finalsigma_ind = zeros(Float64, ncat, ncat)

    (Ey, Ey_ind, AXY, AxYy, Axy_ind, sXY, sxYy, sxy_ind, bXY, bxYy, bxy_ind, SigmaXY, SigmaxYy, Sigmaxy_ind, Sigma22, Sigma12, Ycond, z, z_ind, theta, theta_ind, probs, probs_ind, finalmu, finalmu_ind, finalsigma, finalsigma_ind)
end

function prefill!(kappa, P, p, AXY, AxYy, Axy_ind, sXY, sxYy, sxy_ind, bXY, bxYy, bxy_ind)
    AXY[1, 1] = -2kappa
    AxYy[1, 1] = -2kappa
    Axy_ind[1, 1] = -2kappa
    sXY[1] = sqrt(P * (1 - P))
    sxYy[:, 1] .= sqrt.(p .* (1.0 .- p))
    sxy_ind[:, 1] .= sqrt.(p .* (1.0 .- p))
    bXY[1] = -sXY[1] ^ 2
    bxYy[:, 1] .= -sxYy[:, 1] .^ 2
    bxy_ind[:, 1] .= -sxy_ind[:, 1] .^ 2
end

function getEY(kappa, eta, R0, P, f)
    (-(kappa + eta - R0 * P) + sqrt((kappa + eta - R0 * P) ^ 2 - 4 * R0 * (-kappa * P * f))) / (2 * R0)
end

function fillEy!(kappa, eta, R0, f, EY, p, Ey)
    Ey .= p * (kappa * f + R0 * EY) / (kappa + eta + R0 * EY)
end

function fillEy_ind!(kappa, eta, R0, p, f, Ey_ind)
    @. Ey_ind = (-(kappa + eta - R0 * p) + sqrt((kappa + eta - R0 * p) ^ 2 - 4 * R0 * (-kappa * p * f))) / (2 * R0)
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

function fillsxy_ind!(Ey, sxy_ind)
    sxy_ind[:, 2] .= sqrt.(Ey .* (1.0 .- Ey))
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

function fillbxy_ind!(sxy_ind, bxy_ind)
    bxy_ind[:, 2] .= -sxy_ind[:, 1] .* sxy_ind[:, 2]
    bxy_ind[:, 3] .= -sxy_ind[:, 2] .^ 2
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

function fillAxy_ind_i!(i, kappa, eta, R0, p, Ey_ind, Axy_ind)
    Axy_ind[2, 1] = R0 * Ey_ind[i]
    Axy_ind[2, 2] = -2kappa - eta + R0 * (p[i] - 2 * Ey_ind[i])
    Axy_ind[3, 2] = 2R0 * Ey_ind[i]
    Axy_ind[3, 3] = -2kappa - 2 * eta + 2 * R0 * (p[i] - 2 * Ey_ind[i])
end

function getSigmaxy_ind_i!(i, Axy_ind, bxy_ind, Sigmaxy_ind)
    Sigmaxy_ind[i, :] .= Axy_ind \ bxy_ind[i, :]
end

function fillSigmaxy_ind!(i, kappa, eta, R0, p, Ey_ind, Axy_ind, bxy_ind, Sigmaxy_ind)
    fillAxy_ind_i!(i, kappa, eta, R0, p, Ey_ind, Axy_ind)
    getSigmaxy_ind_i!(i, Axy_ind, bxy_ind, Sigmaxy_ind)
end

function fillSigmaxy_indloop!(nbin, kappa, eta, R0, p, Ey_ind, Axy_ind, bxy_ind, Sigmaxy_ind)
    for i in 1:nbin
        fillSigmaxy_ind!(i, kappa, eta, R0, p, Ey_ind, Axy_ind, bxy_ind, Sigmaxy_ind)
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

function getz_ind(bin_i, Ey_ind, Sigmaxy_ind, x_i, p)
    (Ey_ind[bin_i] + (Sigmaxy_ind[bin_i, 2] / Sigmaxy_ind[bin_i, 1]) * (x_i - p[bin_i])) / x_i
end

function checkz!(z, i)
    if z[i] < 1.0e-16 z[i] = 1.0e-16
    elseif z[i] > 1.0-1.0e-16 z[i] = 1.0-1.0e-16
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

function fillz_ind!(i, bin, aid, Sigmaxy_ind, Ey_ind, x, p, z_ind)
    bin_i, aid_i = grabidx(i, bin, aid)
    z_ind[i] = getz_ind(bin_i, Ey_ind, Sigmaxy_ind, x[i], p)
    checkz!(z_ind, i)
end

function fillzloop!(n, bin, aid, SigmaxYy, Sigma22, Sigma12, Ey, x, p, Y, Ycond, z)
    for i in 1:n
        fillz!(i, bin, aid, SigmaxYy, Sigma22, Sigma12, Ey, x, p, Y, Ycond, z)
    end
end

function fillz_indloop!(n, bin, aid, Sigmaxy_ind, Ey_ind, x, p, z_ind)
    for i in 1:n
        fillz_ind!(i, bin, aid, Sigmaxy_ind, Ey_ind, x, p, z_ind)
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

function getlik(finalmu, finalsigma, Ts)
    llik, _ = log.(MVN.mvnormcdf(D.MultivariateNormal(finalmu, finalsigma), Ts .- 0.5, Ts .+ 0.5))
    llik
end

function likbody!(eta, R0,
            n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, X, Y, mu, phi, p, s,
            Ey, Ey_ind, AXY, AxYy, Axy_ind, sXY, sxYy, sxy_ind, bXY, bxYy, bxy_ind, SigmaXY, SigmaxYy, Sigmaxy_ind, Sigma22, Sigma12, Ycond, z, z_ind, theta, theta_ind, probs, probs_ind, finalmu, finalmu_ind, finalsigma, finalsigma_ind)
    EY = getEY(kappa, eta, R0, P, f)
    fillEy!(kappa, eta, R0, f, EY, p, Ey)
    fillEy_ind!(kappa, eta, R0, p, f, Ey_ind)

    fillAXY!(kappa, eta, R0, EY, P, AXY)
    fillAxYy!(kappa, eta, R0, EY, P, AxYy)

    fillsXY!(EY, sXY)
    fillsxYy!(EY, Ey, nbin, sxYy)
    fillsxy_ind!(Ey, sxy_ind)

    fillbXY!(sXY, bXY)
    fillbxYy!(sxYy, bxYy)
    fillbxy_ind!(sxy_ind, bxy_ind)

    fillSigmaXY!(AXY, bXY, SigmaXY)
    fillSigmaxYyloop!(nbin, R0, p, Ey, AxYy, bxYy, SigmaxYy)
    fillSigmaxy_indloop!(nbin, kappa, eta, R0, p, Ey_ind, Axy_ind, bxy_ind, Sigmaxy_ind)

    fillYcond!(EY, SigmaXY, X, P, Ycond)

    fillSigma22!(SigmaXY, Sigma22)

    fillzloop!(n, bin, aid, SigmaxYy, Sigma22, Sigma12, Ey, x, p, Y, Ycond, z)
    fillz_indloop!(n, bin, aid, Sigmaxy_ind, Ey_ind, x, p, z_ind)

    filltheta!(phi, mu, z, theta)
    filltheta!(phi, mu, z_ind, theta_ind)

    pbloop!(naid, s, ncat, theta, probs)
    pbloop!(naid, s, ncat, theta_ind, probs_ind)

    fillfinalmu!(probs, finalmu)
    fillfinalmu!(probs_ind, finalmu_ind)

    fillfinalsigmaloop!(naid, probs, finalsigma)
    fillfinalsigmaloop!(naid, probs_ind, finalsigma_ind)

    (getlik(finalmu, finalsigma, Ts), getlik(finalmu_ind, finalsigma_ind, Ts))
end

function loaddata(cme, ncat, path)
    #=
    df1 = DF.readdlm("$path/dfs/c4_1.csv", ',')
    dfn = DF.readdlm("$path/dfs/c4_n.csv", ',')
    dfnaid = DF.readdlm("$path/dfs/c4_naid.csv", ',')
    dfnbin = DF.readdlm("$path/dfs/c4_nbin.csv", ',')
    =#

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

    bin = trunc.(Int, dfn[:, 1])
    x = dfn[:, 2]
    mu = dfn[:, 3]
    phi = dfn[:, 4]
    aid = trunc.(Int, dfn[:, 5])

    p = dfnbin[:, 1]

    s = trunc.(Int, dfnaid)[:, 1]
    Y = dfnaid[:, 2]
    X = dfnaid[:, 3]

    Ts = trunc.(Int, dfncat)[1:ncat, 1]
    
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
    [minimum(inter), seq[whichone], maximum(inter)]
end

function main(cme, m, ncat, path)
    n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, mu, phi, p, s, X, Y = loaddata(cme, ncat, path)

    Ey, Ey_ind, AXY, AxYy, Axy_ind, sXY, sxYy, sxy_ind, bXY, bxYy, bxy_ind, SigmaXY, SigmaxYy, Sigmaxy_ind, Sigma22, Sigma12, Ycond, z, z_ind, theta, theta_ind, probs, probs_ind, finalmu, finalmu_ind, finalsigma, finalsigma_ind = empties(n, nbin, naid, ncat)
    prefill!(kappa, P, p, AXY, AxYy, Axy_ind, sXY, sxYy, sxy_ind, bXY, bxYy, bxy_ind)

    bdseq = 10.0 .^ makeseq(2, 4, m) ./ 1.0e6
    etaseq = 10.0 .^ makeseq(0.5, 1.5, m) ./ 1.0e6

    llik = ones(Float64, m, m) .* -Inf
    for i in eachindex(bdseq), j in eachindex(etaseq)
        try
            ret = likbody!(1.0e6etaseq[j], 1.0e6bdseq[i],
                n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, X, Y, mu, phi, p, s,
                Ey, Ey_ind, AXY, AxYy, Axy_ind, sXY, sxYy, sxy_ind, bXY, bxYy, bxy_ind, SigmaXY, SigmaxYy, Sigmaxy_ind, Sigma22, Sigma12, Ycond, z, z_ind, theta, theta_ind, probs, probs_ind, finalmu, finalmu_ind, finalsigma, finalsigma_ind)
            llik[i, j] = ret[1]
        catch
        end
    end

    profiles = [profile(llik, bdseq, 1) profile(llik, etaseq, 2)]

    #=
    T0seq = log.(1.0 .- exp.(-makeseq(0.0, 5.0, m)))
    Pbdseq = makeseq(-25.0, 0.0, m)

    etamat = [Pbdseq[j] - T0seq[i] for i in eachindex(T0seq), j in eachindex(Pbdseq)]

    llik = ones(Float64, m, m) .* -Inf
    llik_ind = ones(Float64, m, m) .* -Inf
    for i in eachindex(T0seq), j in eachindex(Pbdseq)
        if etamat[i, j] > 0.0
            continue
        end
        try
            ret = likbody!(1.0e14exp(etamat[i, j]), 1.0e14exp(Pbdseq[j]) / P,
                n, nbin, naid, ncat, kappa, P, f, Ts, bin, aid, x, X, Y, mu, phi, p, s,
                Ey, Ey_ind, AXY, AxYy, Axy_ind, sXY, sxYy, sxy_ind, bXY, bxYy, bxy_ind, SigmaXY, SigmaxYy, Sigmaxy_ind, Sigma22, Sigma12, Ycond, z, z_ind, theta, theta_ind, probs, probs_ind, finalmu, finalmu_ind, finalsigma, finalsigma_ind)
            llik[i, j] = ret[1]
            llik_ind[i, j] = ret[2]
        catch
        end
    end

    profiles = [profile(llik, T0seq, 1) profile(llik, Pbdseq, 2) profile(llik, etamat, 0)]
    # profiles_ind = [profile(llik_ind, T0seq, 1) profile(llik_ind, Pbdseq, 2) profile(llik_ind, etamat, 0)]
    =#

    # lliks = [maximum(llik), maximum(llik_ind)]
    DF.writedlm("$path/profiles/$cme.csv", profiles, ',')
    # DF.writedlm("$path/lik/$cme.csv", lliks, ',')
    # (profiles, profiles_ind, lliks)
end

end
