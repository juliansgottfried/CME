library(patchwork)
library(ggtext)
library(ggnewscale)

runner <- function(real_bd, real_eta, Nt, ncat) {
    P = dat$P
    
    # real_bd <- c4bd
    # real_eta <- c4eta
    
    R0 = Nt * real_bd
    eta = Nt * real_eta

    AXY <- matrix(0, nrow = 3, ncol = 3)
    AxYy <- matrix(0, nrow = 6, ncol = 6)
    # Axy <- matrix(0, nrow = 3, ncol = 3)
    
    sxYy <- matrix(0, nrow = dat$nbin, ncol = 3)
    # sxy <- matrix(0, nrow = dat$nbin, ncol = 2)
    
    bxYy <- matrix(0, nrow = dat$nbin, ncol = 6)
    # bxy <- matrix(0, nrow = dat$nbin, ncol = 3)
    
    SigmaxYy <- matrix(0, dat$nbin, 6)
    # Sigmaxy <- matrix(0, dat$nbin, 3)
    
    Sigma22 <- matrix(0, 2, 2)
    
    z <- rep(0, dat$n)

    EY <- (-(dat$kappa + eta - R0 * P) + sqrt((dat$kappa + eta - R0 * P) ^ 2 - 4 * R0 * (-dat$kappa * P * dat$f))) / (2 * R0)
    Ey <- dat$p * (dat$kappa * dat$f + R0 * EY) / (dat$kappa + eta + R0 * EY)
    
    AXY[1, 1] = -2 * dat$kappa
    AXY[2, 1] = R0 * EY
    AXY[2, 2] = -2 * dat$kappa - eta + R0 * (P - 2 * EY)
    AXY[3, 2] = 2 * R0 * EY
    AXY[3, 3] = -2 * dat$kappa - 2 * eta + 2 * R0 * (P - 2 * EY)
    
    AxYy[1, 1] = -2 * dat$kappa;
    AxYy[2, 2] = -2 * dat$kappa - eta + R0 * (P - 2 * EY)
    AxYy[3, 1] = R0 * EY
    AxYy[3, 3] = -2 * dat$kappa - eta - R0 * EY
    AxYy[4, 4] = -2 * dat$kappa - 2 * eta + 2 * R0 * (P - 2 * EY)
    AxYy[5, 2] = R0 * EY
    AxYy[5, 5] = -dat$kappa - eta - R0 * EY
    AxYy[6, 3] = 2 * R0 * EY
    AxYy[6, 6] = -2 * dat$kappa - 2 * eta - 2 * R0 * EY
    
    # Axy[1, 1] = -2 * dat$kappa;
    # Axy[2, 1] = R0 * EY
    # Axy[2, 2] = -2 * dat$kappa - eta - R0 * EY
    # Axy[3, 2] = 2 * R0 * EY
    # Axy[3, 3] = -2 * dat$kappa - 2 * eta - 2 * R0 * EY
    
    sXY <- c(sqrt(P * (1 - P)), 
             sqrt(EY * (1 - EY)))
    
    sxYy[, 1] = sqrt(dat$p * (1 - dat$p))
    sxYy[, 2] = rep(sqrt(EY * (1 - EY)), dat$nbin)
    sxYy[, 3] = sqrt(Ey * (1 - Ey))
    
    # sxy[, 1] = sqrt(dat$p * (1 - dat$p))
    # sxy[, 2] = sqrt(Ey * (1 - Ey))
    
    bXY <- -c(sXY[1] ^ 2,
             sXY[1] * sXY[2],
             sXY[2] ^ 2)
    
    bxYy[, 1] = -sxYy[, 1] ^ 2
    bxYy[, 2] = -sxYy[, 1] * sxYy[, 2]
    bxYy[, 3] = -sxYy[, 1] * sxYy[, 3]
    bxYy[, 4] = -sxYy[, 2] ^ 2
    bxYy[, 5] = -sxYy[, 2] * sxYy[, 3]
    bxYy[, 6] = -sxYy[, 3] ^ 2
    
    # bxy[, 1] = -sxy[, 1] ^ 2
    # bxy[, 2] = -sxy[, 1] * sxy[, 2]
    # bxy[, 3] = -sxy[, 2] ^ 2

    SigmaXY <- solve(AXY) %*% bXY
    
    for (i in 1:dat$nbin) {
        AxYy[3, 2] = R0 * (dat$p[i] - Ey[i])
        AxYy[5, 4] = AxYy[3, 2]
        AxYy[6, 5] = 2 * AxYy[3, 2]
        SigmaxYy[i, ] = solve(AxYy) %*% bxYy[i, ]
        # Sigmaxy[i, ] = solve(Axy) %*% bxy[i, ]
    }
    
    Ycondmu <- with(dat, EY + (SigmaXY[2] / SigmaXY[1]) * (dat$X - P))
    # for (i in 1:dat$naid) {
    #     if (Ycondmu[i] < 1e-16) Ycondmu[i] = 1e-16
    #     if (Ycondmu[i] > 1-1e-16) Ycondmu[i] = 1-1e-16
    # }
    Ycondvar <- SigmaXY[3] - (SigmaXY[2] / SigmaXY[1]) * SigmaXY[2]

    Sigma22[2, 2] <- SigmaXY[3]
    for (i in 1:dat$n) {
        Sigma22[1, 1] = SigmaxYy[dat$bin[i], 1]
        Sigma22[2, 1] = SigmaxYy[dat$bin[i], 2]
        Sigma22[1, 2] = SigmaxYy[dat$bin[i], 2]
        Sigma12 = c(SigmaxYy[dat$bin[i], 3], SigmaxYy[dat$bin[i], 5])
        ycondmu = with(dat, Ey[bin[i]] + (Sigma12 %*% solve(Sigma22)) %*% c(x[i] - p[bin[i]], dat$Y[dat$aid[i]] - Ycondmu[dat$aid[i]]))
        # ycondmu = Ey[dat$bin[i]] + (Sigma12 %*% solve(Sigma22))[1] * (dat$x[i] - dat$p[dat$bin[i]])
        # ycondmu = Ey[dat$bin[i]] + (Sigmaxy[dat$bin[i], 2] / Sigmaxy[dat$bin[i], 1]) * (dat$x[i] - dat$p[dat$bin[i]])
        # ycondmu = Ey[dat$bin[i]] + (Sigma12[1] / Sigma22[1, 1]) * (dat$x[i] - dat$p[dat$bin[i]])
        z[i] = ycondmu / dat$x[i]
        # z[i] = -matrixStats::logSumExp(c(-matrixStats::logSumExp(c(a * z[i], a * 1e-16)), -a)) / a
        if (z[i] < 1e-16) { z[i] = 1e-16
        } else if (z[i] > 1-1e-16) z[i] = 1-1e-16
    }

    # plot((table(factor(rnbinom(length(z), mu = dat$mu * z, size = dat$phi), levels = 0:100))))
    # plot((table(factor(dat$R, levels = 0:100))))
    
    thetac <- rep(0, dat$n)
    thetac <- 1 - exp(dat$phi * (log(dat$phi) - log(dat$mu * z + dat$phi)))
    
    # thetal <- dat$phi * (log(dat$phi) - log(dat$mu * z + dat$phi))

    # ret <- rep(0, dat$naid)
    # ret2 <- rep(0, dat$naid)
    # ret3 <- rep(0, dat$naid)
    
    ret <- matrix(0, dat$naid, ncat)
    
    pos = 1
    for (i in 1:dat$naid) {
        # hold <- poisbinom::rpoisbinom(10000, thetac[pos:(pos + dat$s[i] - 1)])
        # ret[i] = mean(hold == 0)
        # ret2[i] = mean(hold == 1)
        # ret3[i] = mean(hold == 2)
        # ret[i] = sum(thetal[pos:(pos + dat$s[i] - 1)])
        ret[i, ] <- poisbinom::dpoisbinom(0:(ncat - 1), thetac[pos:(pos + dat$s[i] - 1)])
        # keep <- is.na(ret[i, ]) | is.infinite(ret[i, ]) | ret[i, ] <= 0
        # ret[i, ][keep] <- min(ret[i, ][!keep])
        pos = pos + dat$s[i]
    }
    
    pmn_mu <- colSums(ret)
    
    pmn_sigma <- matrix(0, ncat, ncat)
    for (i in 1:dat$naid) {
        pmn_sigma <- pmn_sigma + diag(ret[i, ]) - as.matrix(ret[i, ]) %*% t(ret[i, ])
    }

    # plot(datavec)
    # plot(pmn_mu)
    
    # data.frame(pmn_sigma) |>
    #     mutate(y = 1:ncat) |>
    #     pivot_longer(-y) |>
    #     mutate(x = as.numeric(str_remove(name, "X"))) |>
    #     ggplot(aes(x = x, y = y, fill = value)) +
    #     geom_tile() + scale_fill_viridis_c(option = 14, direction = 1) +
    #     coord_equal() + theme_classic()

    # c(mean(ret), mean(ret2), mean(ret3), mean(z))
    
    # BayesRTMB::log_sum_exp(ret) - log(length(ret))
    
    # ret <- rep(0, dat$naid)
    # pos = 1
    # for (i in 1:dat$naid) {
    #     ret[i] = poisbinom::rpoisbinom(1, thetac[pos:(pos + dat$s[i] - 1)])
    #     pos = pos + dat$s[i]
    # }
    # plot(table(ret))
    # 
    # list(log(mvtnorm::pmvnorm(lower = datavec - 0.5 - pmn_mu,
    #                      upper = datavec + 0.5 - pmn_mu,
    #                      sigma = pmn_sigma)[[1]]) + sum(dnorm(dat$Y, Ycondmu, Ycondvar, log = T)),
    #      pmn_mu)
    pmn_mu
    mvtnorm::rmvnorm(1, pmn_mu, pmn_sigma)
}

profilefiles <- list.files("profiles_R0_T0_bd_eta", full.names = T)
toremove <- read_csv("remove_ncat5.csv", col_names = F)$X1
profiles <- matrix(0, nrow = length(profilefiles) * 4, ncol = 4)
for (i in 1:length(profilefiles)) {
    readin <- as.matrix(read.csv(profilefiles[i], header = F))
    if (is.nan(readin[1, 1])) readin <- matrix(NA, nrow = 4, ncol = 4)
    profiles[4 * (i - 1) + (1:4), ] <- readin
}
profiles <- data.frame(profiles) |> mutate(cme = rep(str_remove(str_remove(profilefiles, ".csv"), "profiles_R0_T0_bd_eta/"), each = 4))
colnames(profiles)[1:4] <- c("R0", "T0", "bd", "eta")

fadecmes <- profiles |> 
    left_join(Ps, by = "cme") |>
    mutate(lPbd = log(bd) + log(P)) |> 
    mutate(quant = rep(c("l", "m", "u", "min"), length(profilefiles))) |>
    pivot_wider(id_cols = cme, names_from = quant, values_from = lPbd) |>
    filter(!(is.na(m) | cme %in% toremove)) |> 
    arrange(-m) |> mutate(idx = row_number()) |>
    filter(u < log(0.1)) |> pull(cme)

p1 <- profiles |> 
    left_join(Ps, by = "cme") |>
    mutate(lR0 = log(R0), lbd = log(bd), lPbd = log(bd) + log(P), leta = log(eta)) |> 
    mutate(quant = rep(c("l", "m", "u", "min"), length(profilefiles))) |>
    pivot_wider(id_cols = cme, names_from = quant, values_from = lbd) |>
    filter(!(is.na(m) | cme %in% toremove)) |> 
    arrange(-m) |> mutate(idx = row_number()) |>
    mutate(fade = as.numeric(cme %in% fadecmes)) |> 
    mutate(grp = paste0(fade, as.numeric(cme == "c4"))) |> 
    arrange(as.numeric(grp)) |> 
    ggplot(aes(x = idx, y = m, color = grp)) +
    geom_linerange(aes(ymin = l, ymax = u, linewidth = grp)) +
    scale_color_manual(values = c("#d9d9d9", "#fcaed5", "#e83600")) +
    scale_discrete_manual(aesthetics = "linewidth", values = c(0.1, 0.4, 0.5)) +
    guides(color = "none", linewidth = "none") +
    new_scale_color() +
    geom_point(aes(color = grp, stroke = grp), shape = 10, size = 2) + 
    scale_color_manual(values = c("#d9d9d9", "black", "#e83600")) +
    scale_discrete_manual(aesthetics = "stroke", values = c(0.2, 0.4, 1)) +
    guides(color = "none", stroke = "none") +
    xlab("cme, rank-ordered") +
    # ylab(bquote(log~bgroup("[", sum(p[i]),"]")*frac(beta,delta))) +
    ylab(bquote(log~frac(beta,delta))) +
    new_scale_color() +
    geom_point(aes(color = as.factor(fade)), alpha = 0) +
    geom_linerange(aes(ymin = 0, ymax = 0, color = as.factor(fade)), alpha = 0) +
    scale_color_manual(values = c("#fcaed5", "#d9d9d9"),
                       labels = c("yes", "no"),
                       name = "identified?",
                       guide = guide_legend(override.aes = list(alpha = 1))) +
    ggtitle("a. Estimating horizontal gene transfer") +
    theme_classic() +
    theme(legend.text = element_text(size = 11, family = "mono"),
          text = element_text(size = 12, family = "mono"),
          title = element_text(size = 14, family = "mono"),
          axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 0.75),
          axis.title.x = element_text(angle = 0, vjust = -1, hjust = 0.5),
          plot.margin = unit(0.5 * c(1, 1, 1, 1), "cm"),
          plot.title = element_markdown())

c4bd <- profiles[profiles$cme == "c4", 3][2]
c4eta <- profiles[profiles$cme == "c4", 4][2]

ncat <- 23
datavec <- as.numeric(table(factor(dat$stat, levels = 0:(ncat - 1))))
simvec <- runner(c4bd, c4eta, ncat)

p2 <- data.frame(data = datavec, sim = simvec, bin = 0:(ncat - 1)) |> 
    pivot_longer(-bin) |> mutate(name = factor(name, levels = c("sim", "data"))) |> 
    arrange(-as.numeric(name)) |> 
    ggplot(aes(x = bin, y = value, 
               # alpha = bin < 5, 
               fill = name)) +
    geom_col(width = 1, color = "black",linewidth = 0.15,
             position = position_dodge(width = 0.5, reverse = T)) +
    scale_fill_manual(values = c("#f7e9b7", "#94d6eb"), 
                      labels = c("expected", "actual"), 
                      name = "source", guide = guide_legend(reverse = TRUE)) +
    # scale_alpha_manual(values = c(0.4, 1)) +
    # guides(alpha = "none") +
    labs(x = "# infected bins", y = "subject\ncount") +
    ggtitle("b. Example fit: <span style='color:#e83600;'>**c4**</span>")

p1 / p2 &
    theme_classic() &
    theme(legend.text = element_text(size = 11, family = "mono"),
          text = element_text(size = 12, family = "mono"),
          title = element_text(size = 14, family = "mono"),
          axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 0.75),
          axis.title.x = element_text(angle = 0, vjust = -1, hjust = 0.5),
          plot.margin = unit(0.5 * c(1, 1, 1, 1), "cm"),
          plot.title = element_markdown())

lenseq <- 100
bds <- exp(seq(from = -30, -15, length.out = lenseq))
etas <- bds * dat$P
simp0 <- matrix(NA, nrow = lenseq, ncol = lenseq)
for (i in 1:lenseq) {
    for (j in 1:lenseq) {
        print(paste(i, j))
        tryCatch(
            {simp0[i, j] <- max(runner(bds[i], etas[j], 2)[1] / 42, 0)},
            error = function(msg) {return(NA)})
    }
}
data.frame(simp0) |> mutate(bd = bds) |> pivot_longer(-bd, names_to = "eta") |>
    mutate(eta = as.numeric(str_remove(eta, "X"))) |> 
    mutate(eta = etas[eta]) |> 
    mutate(pointer = bd * dat$P, thresh = bd * dat$P + 1 - eta < 1) |> 
    ggplot(aes(x = log(bd), y = log(eta), fill = value)) +
    geom_tile() +
    # geom_line(aes(y = log(pointer)), color = "red", linetype = 1, linewidth = 1, lineend = "square") +
    # scale_fill_viridis_c(option = 16, direction = -1,
    #                      name = "chance of\nno infection") +
    scale_fill_gradient(low = "white", high = "black",
                         name = "chance of\nno infection") +
    labs(x = bquote(log~frac(beta,delta)),
         y = bquote(log~eta)) +
    theme_classic() +
    coord_equal() +
    theme(legend.text = element_text(size = 11, family = "mono"),
          text = element_text(size = 12, family = "mono"),
          title = element_text(size = 14, family = "mono"),
          axis.title.y = element_text(angle = 0, vjust = 0.5),
          axis.title.x = element_text(angle = 0))


lenseq <- 10
reps <- 20
bds <- exp(seq(from = -19, -12, length.out = lenseq))
sims <- matrix(NA, nrow = lenseq * reps, ncol = 7)
for (i in 0:(lenseq - 1)) {
    print(i)
    for (j in 0:(reps - 1)) {
        tryCatch({
            eta <- c4eta - c4bd * dat$P + bds[i + 1] * dat$P
            simmed <- sapply(as.numeric(round(runner(bds[i + 1], eta, 5), 0)), \(x) max(0, x))
            while (sum(simmed) == simmed[1]) simmed <- sapply(as.numeric(round(runner(bds[i + 1], eta, 5), 0)), \(x) max(0, x))
            sims[1 + reps * i + j, 1:5] <- simmed
            sims[1 + reps * i + j, 6] <- i + 1
            sims[1 + reps * i + j, 7] <- j + 1
            },
            error = function(msg) {return(NA)})
    }
}

for (i in 1:lenseq) {
    print(i)
    for (j in 0:(reps - 1)) {
        write_csv(data.frame(X = c(sims[reps * (i - 1) + j + 1, 1:5], rep(0, 20))), paste0("simdfs/sim_", i, "_", j + 1, "_ncat.csv"), col_names = F)
    }
}
simnames <- c()
for (i in 1:lenseq) {
    for (j in 0:(reps - 1)) {
        simnames <- c(simnames, paste0("sim_", i, "_", j + 1))
    }
}
write_csv(data.frame(X = simnames), "simnames.csv", col_names = F)

retrodict <- NULL
for (i in 1:10) {
    for (j in 1:20) {
        retrodict <- rbind(retrodict, 
                           read_csv(paste0("simprofiles_approx/sim_", i, "_", j, ".csv"), col_names = F) |> 
                               mutate(idx = i, rep = j, bd = log(bds[i]), class = c("l", "m", "u")) |> 
                               select(hat = X2, class, bd, idx, rep))
    }
}
retrodict |> 
    pivot_wider(id_cols = c(idx, rep, bd), names_from = "class", values_from = "hat") |> 
    group_by(idx) |> summarize(bd = bd[1], perc = mean(bd > l & bd < u)) |> 
    ggplot(aes(x = bd, y = perc)) +
    geom_col(width = 0.78, fill = "#e3fad9", color = "black") +
    ylim(0, 1) +
    labs(x = bquote(log~frac(beta,delta)), y = "true value\ncovered") +
    theme_classic() +
    theme(legend.text = element_text(size = 11, family = "mono"),
          text = element_text(size = 12, family = "mono"),
          title = element_text(size = 14, family = "mono"),
          axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 0.75),
          axis.title.x = element_text(angle = 0))


writesimdf <- function(idx, i) {
    xdf <- read_csv(paste0("small_full_simulations/x_", idx, "_", i, ".csv"), col_names = F)
    ydf <- read_csv(paste0("small_full_simulations/y_", idx, "_", i, ".csv"), col_names = F)
    xdf <- xdf |> mutate(aid = 1:42) |> 
        pivot_longer(-aid, names_to = "bin", values_to = "x") |> 
        mutate(bin = as.numeric(str_remove(bin, "X")))
    ydf <- ydf |> mutate(aid = 1:42) |> 
        pivot_longer(-aid, names_to = "bin", values_to = "y") |> 
        mutate(bin = as.numeric(str_remove(bin, "X")))
    xdf$y <- ydf$y
    xdf$z <- xdf$y / xdf$x
    simdf <- xdf |> left_join(data.frame(mu = dat$mu, 
                                         phi = dat$phi, 
                                         bin = dat$bin, 
                                         aid = dat$aid), 
                              by = c("aid", "bin")) |> 
        na.omit() |> 
        left_join(data.frame(p = dat$p, bin = 1:dat$nbin), by = "bin") |> 
        group_by(aid) |> 
        mutate(X = sum(x), Y = sum(y)) |> ungroup()
    simdf$R <- rnbinom(dat$n, mu = simdf$mu * simdf$z, size = simdf$phi)
    simTs <- simdf |> group_by(aid) |> summarize(stat = sum(R > 0)) |> pull(stat)
    simTs <- as.numeric(table(factor(simTs, levels = 0:24)))
    write_csv(data.frame(X1 = c(dat$n, dat$nbin, dat$naid, dat$kappa, dat$P, dat$f)),
              paste0("simdfs_small_full/sim_", idx, "_", i, "_1.csv"), col_names = F)
    write_csv(data.frame(X1 = dat$bin, X2 = simdf$x, X3 = dat$mu, X4 = dat$phi, X5 = dat$aid),
              paste0("simdfs_small_full/sim_", idx, "_", i, "_n.csv"), col_names = F)
    write_csv(data.frame(X1 = dat$p),
              paste0("simdfs_small_full/sim_", idx, "_", i, "_nbin.csv"), col_names = F)
    write_csv(data.frame(X1 = dat$s, 
                         X2 = simdf |> select(aid, Y) |> arrange(aid) |> distinct() |> pull(Y), 
                         X3 = simdf |> select(aid, X) |> arrange(aid) |> distinct() |> pull(X)),
              paste0("simdfs_small_full/sim_", idx, "_", i, "_naid.csv"), col_names = F)
    write_csv(data.frame(X1 = simTs),
              paste0("simdfs_small_full/sim_", idx, "_", i, "_ncat.csv"), col_names = F)
}
for (idx in 1:10) {
    for (i in 1:20) {
        writesimdf(idx, i)
    }
}
write_csv(data.frame(X = unique(unlist(lapply(str_split(list.files("simdfs_small_full"), "_"), \(x) paste(x[[1]], x[[2]], x[[3]], sep = "_"))))),
          "simnames_small_full.csv", col_names = F)


bds_small_full <- c(0.01831563888873418,
                    0.029284840616715383,
                    0.04682347665600286,
                    0.07486596887619161,
                    0.11970305701450572,
                    0.19139299302082186,
                    0.306017897045264,
                    0.48929144078862813,
                    0.7823271656350226,
                    1.2508614356794467)
retrodict <- NULL
for (i in 1:10) {
    for (j in 1:20) {
        tryCatch({
            retrodict <- rbind(retrodict, 
                               read_csv(paste0("simprofiles_small_full/sim_", i, "_", j, ".csv"), col_names = F) |> 
                                   mutate(idx = i, rep = j, bd = bds_small_full[i], class = c("l", "m", "u")) |> 
                                   select(hat = X1, class, bd, idx, rep))
        },
        error = function(msg) {return(NA)})
    }
}
retrodict |> 
    pivot_wider(id_cols = c(idx, rep, bd), names_from = "class", values_from = "hat") |> 
    # filter(l > -14) |> 
    ggplot(aes(x = log(bd), y = log(m))) +
    geom_point() +
    geom_abline() +
    geom_linerange(aes(ymin = log(l), ymax = log(u))) +
    theme_classic()

runner(1, 0.5, 1e6, 5)
