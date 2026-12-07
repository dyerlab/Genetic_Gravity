# R/analysis/supplement_v2_values.R
#
# Values for the supplement marker report (local/supplement_v2_marker_report.md) that no table
# of R/analysis/results_v2.R or R/analysis/supplement_v2_results.R already gives. Prints
# labelled values and saves them to data/derived/lineages_1170/supplement_values.rds.
# Conventions as results_v2.R (gamma = 1/2 unless stated; lineage-clustered intervals).
#
# Run from the repository root:  Rscript R/analysis/supplement_v2_values.R

source("R/analysis/supplement_v2_results.R")              # D, PB, CG, core_grid(), rate(), bounds_variant(), ...
source("R/simulation/lineages_1170.R")                    # gstudio 1.17 (load_all) for genotype_matrix snapshots
suppressPackageStartupMessages(library(parallel))
V <- list(); put <- function(k, v) { V[[k]] <<- v; cat(sprintf("%-58s %s\n", k, paste(format(v, digits = 4), collapse = " | "))) }
pctf <- function(r) sprintf("%.1f [%.1f, %.1f]", 100 * r[["est"]], 100 * r[["lo"]], 100 * r[["hi"]])
sym_fwd <- D |> filter(scenario == REF, generation > 2000)

## ---- S3.3 phases ------------------------------------------------------------------------------
cat("\n== S3.3\n")
full_rows <- function(s, pb = PB) {
  p <- pb |> filter(scenario == s)
  D |> filter(scenario == s, generation > 2000) |> inner_join(p |> select(lineage, Rpi, Fi, pl_ok), by = "lineage") |>
    mutate(phase = ifelse(generation >= Fi, "decay", ifelse(generation >= pmin(Rpi, Fi), "plateau", "ascent")))
}
for (s in ASYM) {
  fr <- full_rows(s) |> filter(phase == "plateau"); cr <- CG |> filter(scenario == s, phase == "plateau") |> left_join(D, by = c("scenario", "lineage", "generation"))
  put(paste(s, "plateau source-sink, full / core"), c(pctf(rate(fr$lineage, fr$p_g05 < 0.05)), pctf(rate(cr$lineage, cr$p_g05 < 0.05))))
  put(paste(s, "plateau dR2>0, full / core"), c(pctf(rate(fr$lineage, fr$dR2_g05 > 0)), pctf(rate(cr$lineage, cr$dR2_g05 > 0))))
  put(paste(s, "plateaus still running at 4000"), sum(PB$scenario == s & PB$pl_ok & !is.finite(PB$Fi)))
}
# non-reorganized lineages dated from their own 90% point instead of being held in ascent
pb_alt <- PB |> mutate(Rp = ifelse(is.na(R), F, R), Rpi = ifelse(is.na(Rp), Inf, Rp),
                       asc_b = pmin(Rpi, Fi), asc_b = ifelse(is.finite(asc_b), asc_b, 4000),
                       pl_ok = Rpi < Fi, pl_a = ifelse(pl_ok, Rpi, NA), pl_b = ifelse(pl_ok, ifelse(is.finite(Fi), Fi, 4000), NA))
core_rates <- function(pb) { cg <- core_grid(pb)
  bind_rows(lapply(ASYM, function(s) { w <- cg |> filter(scenario == s) |> left_join(D, by = c("scenario", "lineage", "generation"))
    w |> group_by(phase) |> summarise(scenario = s, ss = mean(p_g05 < 0.05, na.rm = TRUE), up = mean(r_S_g05 < 0, na.rm = TRUE),
                                      dr = mean(dR2_g05 > 0, na.rm = TRUE), .groups = "drop") })) }
m0 <- core_rates(PB); m1 <- core_rates(pb_alt)
dd <- inner_join(m0, m1, by = c("scenario", "phase"))
put("non-reorganized dated at own 90%: max |change| (points)", round(100 * max(abs(c(dd$ss.x - dd$ss.y, dd$up.x - dd$up.y, dd$dr.x - dd$dr.y))), 1))
for (v in list(c(0.9, 4.5), c(0.9, 6), c(0.9, 8), c(0.8, 4.5), c(0.95, 4.5))) {
  pb <- bounds_variant(v[1], v[2]); cg <- core_grid(pb); tag <- sprintf("variant R%.0f%% F<%.1f", 100 * v[1], v[2])
  for (s in ASYM) {
    p <- pb |> filter(scenario == s, pl_ok, is.finite(Fi), reorganized %in% TRUE)
    w <- cg |> filter(scenario == s, phase == "plateau") |> left_join(D, by = c("scenario", "lineage", "generation"))
    lm_ <- w |> group_by(lineage) |> summarise(r = median(r_S_g05, na.rm = TRUE))
    det <- w |> filter(dR2_g05 > 0); both <- w |> filter(dR2_g05 > 0, p_g05 < 0.05)
    put(paste(tag, s, "plateau len / lineages up / med r / ratio<1 / joint agree"),
        c(median(p$Fi - p$Rpi), sprintf("%.1f%%", 100 * mean(lm_$r < 0)), round(median(w$r_S_g05, na.rm = TRUE), 2),
          sprintf("%.1f%%", 100 * mean(det$rel_fwd_g05 < 1)), sprintf("%d/%d", sum(both$r_S_g05 < 0 & both$rel_fwd_g05 < 1), nrow(both))))
  }
}

## ---- S3.4 information loss ----------------------------------------------------------------------
cat("\n== S3.4\n")
inf <- readRDS(file.path(OUTD, "information_null.rds")); ref <- median(sym_fwd$mean_abs_delta_g05, na.rm = TRUE)
put("Symmetric (m = 0.025) forward median mean|D| (reference)", round(ref, 4))
for (b in list(c(4.5, 6), c(3.5, 4.5), c(6, 8), c(8, 12), c(2.5, 3.5))) {
  z <- inf |> filter(n_poly_pop >= b[1], n_poly_pop < b[2]); put(sprintf("null median mean|D| / ref, loci [%.1f, %.1f)", b[1], b[2]), round(median(z$mean_abs_delta) / ref, 2))
}
br <- seq(1, 12, 0.5); rr <- sapply(br, function(x) { z <- inf |> filter(abs(n_poly_pop - x) <= 0.25); if (nrow(z) >= 20) median(z$mean_abs_delta) / ref else NA })
put("loci where null/ref first falls to <= 1.10", br[which(rr <= 1.10)[1]])

## ---- S3.5 / S4 trajectories --------------------------------------------------------------------
cat("\n== S3.5 / S4\n")
sw <- ld(file.path(OUTD, "bandwidth_sweep.rda"))$sweep |> filter(!is.na(setting), !(failed %in% TRUE)) |> with_core() |> mutate(group = grp_label(sample, core))
for (g in c("Burn-in", "Symmetric (m = 0.025)", "Symmetric (m = 0.005)", "Symmetric (m = 0.0025)", "Redistributed, plateau core", "Obstructed, plateau core"))
  put(paste("median cor(S,S0) gamma 1 / 1/2:", g), round(c(median(sw$cor_SS0[sw$group == g & sw$setting == "1.00"], na.rm = TRUE),
                                                            median(sw$cor_SS0[sw$group == g & sw$setting == "0.50"], na.rm = TRUE)), 2))
cr_all <- bind_rows(lapply(ASYM, function(s) CG |> filter(scenario == s) |> left_join(D, by = c("scenario", "lineage", "generation"))))
pair <- CG |> filter(scenario == "Redistributed") |> mutate(scenario = REF) |> left_join(D, by = c("scenario", "lineage", "generation"))
for (v in c("CD", "diameter", "mean_abs_delta_g05", "dbar_g05")) {
  for (s in ASYM) { z <- cr_all |> filter(scenario == s) |> group_by(phase) |> summarise(m = median(.data[[v]], na.rm = TRUE))
    put(sprintf("%s core median %s (asc/pl/dec)", s, v), round(z$m, 4)) }
  put(sprintf("Symmetric (m = 0.025) forward median %s", v), round(median(sym_fwd[[v]], na.rm = TRUE), 4))
}
for (s in ASYM) {
  tr <- D |> filter(scenario == s, generation > 2000) |> group_by(generation) |> summarise(d = median(diameter, na.rm = TRUE), db = median(dbar_g05, na.rm = TRUE), n = sum(!is.na(dbar_g05))) |> filter(n >= 10)
  put(paste(s, "median diameter peak (value, generation)"), c(round(max(tr$d), 1), tr$generation[which.max(tr$d)]))
  sm <- tryCatch(predict(mgcv::gam(db ~ s(generation, k = 20), data = tr)), error = function(e) tr$db)
  put(paste(s, "Dbar median-trend peak generation"), tr$generation[which.max(sm)])
  x <- which(sm < 0 & tr$generation > tr$generation[which.max(sm)])[1]; put(paste(s, "Dbar trend first < 0"), if (is.na(x)) NA else tr$generation[x])
  b2000 <- D |> filter(scenario == "Burn-in", generation == 2000) |> select(lineage, d0 = diameter)
  rise <- D |> filter(scenario == s, generation > 2000) |> group_by(lineage) |> summarise(mx = max(diameter, na.rm = TRUE)) |> left_join(b2000, by = "lineage")
  put(paste(s, "median diameter rise per lineage"), round(median(rise$mx - rise$d0), 1))
  p <- PB |> filter(scenario == s); put(paste(s, "median R - 2000 (all / reorganized)"), c(median(p$Rpi[is.finite(p$Rpi)] - 2000), median(p$R[p$reorganized] - 2000)))
  for (ph in c("ascent", "plateau", "decay")) {
    lm_ <- cr_all |> filter(scenario == s, phase == ph) |> group_by(lineage) |> summarise(d = mean(dbar_g05, na.rm = TRUE), r = mean(r_S_g05, na.rm = TRUE))
    put(sprintf("%s %s core: lineages Dbar>0 / Dbar<0 / mean r<0", s, ph), sprintf("%.0f%% / %.0f%% / %.0f%% of %d", 100 * mean(lm_$d > 0, na.rm = TRUE), 100 * mean(lm_$d < 0, na.rm = TRUE), 100 * mean(lm_$r < 0, na.rm = TRUE), nrow(lm_)))
  }
}
put("Symmetric (m = 0.025) forward Dbar trend range (median by generation)", round(range((sym_fwd |> group_by(generation) |> summarise(m = median(dbar_g05)))$m), 4))
# Redistributed: share with sources upstream over the final 300 generations vs before
rd <- D |> filter(scenario == "Redistributed", generation > 2000)
put("Redistributed r(S,x)<0, 2300-3000 / 3000-3700 / 3700-4000", c(pctf(with(rd |> filter(generation > 2300, generation <= 3000), rate(lineage, r_S_g05 < 0))),
    pctf(with(rd |> filter(generation > 3000, generation <= 3700), rate(lineage, r_S_g05 < 0))), pctf(with(rd |> filter(generation > 3700), rate(lineage, r_S_g05 < 0)))))
fs <- read.csv("media/v2/fig-3-S.csv")
src <- fs |> filter(scenario != "Symmetric (m = 0.025)", generation > 2000) |> group_by(scenario, generation) |> slice_max(S, n = 1, with_ties = FALSE) |> ungroup()
for (s in ASYM) { z <- src |> filter(scenario == s); put(paste(s, "deme of max median S at 2300/2600/2900/3200/3500/3800"), z$deme[match(c(2300, 2600, 2900, 3200, 3500, 3800), z$generation)]) }
sy <- fs |> filter(scenario == "Symmetric (m = 0.025)", generation > 2000) |> group_by(deme) |> summarise(S = median(S))
put("Symmetric median S, demes 1,2,3 / 13 / 23,24,25", round(sy$S[c(1, 2, 3, 13, 23, 24, 25)], 4))

## ---- graph-level checks from the snapshots: end-deme degree, pendants, interior r(S,x) ----------
cat("\n== snapshot graph checks\n")
SNAP <- file.path(OUTD, "snapshots")
gchk <- bind_rows(mclapply(LIN, function(l) {
  P <- readRDS(file.path(SNAP, sprintf("lineage_%03d.rds", l)))$pops; key <- do.call(rbind, strsplit(names(P), "|", fixed = TRUE)); gen <- as.integer(key[, 2])
  pl <- CG |> filter(lineage == l, phase == "plateau")
  keep <- which((key[, 1] == REF & gen %% 100 == 0) | (key[, 1] %in% ASYM & paste(key[, 1], gen) %in% paste(pl$scenario, pl$generation)))
  bind_rows(lapply(keep, function(i) {
    g <- tryCatch(suppressWarnings(population_graph(P[[i]])), error = function(e) NULL); if (is.null(g) || ecount(g) == 0) return(NULL)
    k <- degree(g); x <- setNames(as.numeric(sub("Pop", "", names(k))), names(k)); sc <- source_sink_scores(g, 0.5); S <- setNames(sc$S, names(k))
    int <- k > 1
    data.frame(lineage = l, scenario = key[i, 1], generation = gen[i], k_end = mean(k[c("Pop01", "Pop25")]), k_int = median(k[!names(k) %in% c("Pop01", "Pop25")]),
               pendant = any(k == 1), pendant_top = any(k == 1) && k[which.max(S)] == 1,
               r_full = suppressWarnings(cor(S, x, method = "spearman")), r_int = suppressWarnings(cor(S[int], x[int], method = "spearman")))
  }))
}, mc.cores = 12))
for (s in c(REF, ASYM)) { z <- gchk |> filter(scenario == s)
  put(paste(s, "graphs / median degree end, interior / any pendant / pendant strongest source"),
      c(nrow(z), median(z$k_end), median(z$k_int), sprintf("%.1f%%", 100 * mean(z$pendant)), sum(z$pendant_top)))
  zz <- z |> filter(pendant); put(paste(s, "cor(r full, r interior) where pendants"), if (nrow(zz) > 3) round(cor(zz$r_full, zz$r_int, use = "complete.obs"), 2) else NA) }

## ---- S5.2, S6, S7 --------------------------------------------------------------------------------
cat("\n== S5.2 / S6 / S7\n")
SYMS <- c("Burn-in", "Symmetric (m = 0.050)", REF, "Symmetric (m = 0.010)", "Symmetric (m = 0.005)", "Symmetric (m = 0.0025)")
SD <- D |> filter(scenario %in% SYMS, (scenario == "Burn-in" & generation >= 1000) | (scenario != "Burn-in" & generation > 2000))
put("symmetric censuses with > 1 component / total", c(sum(SD$components > 1, na.rm = TRUE), nrow(SD)))
for (s in SYMS) {
  z <- SD |> filter(scenario == s)
  deff <- function(y) { ok <- !is.na(y); r <- rate(z$lineage, y); p <- r[["est"]]; vb <- ((r[["hi"]] - r[["lo"]]) / (2 * 1.96))^2; vb / (p * (1 - p) / sum(ok)) }
  fp <- z |> filter(dR2_g05 > 0); top <- fp |> count(lineage, sort = TRUE)
  lr <- z |> group_by(lineage) |> summarise(r = mean(r_S_g05, na.rm = TRUE), r1 = mean(r_S_g1, na.rm = TRUE))
  put(paste(s, "| median R2cGD / design eff SS, dR2 / dR2>0 from top 10 lineages / ratio>1 among dR2>0 / lineages mean r>0 (p) g05 ; g1"),
      c(round(median(z$r2_cgd_g05, na.rm = TRUE), 3), round(deff(z$p_g05 < 0.05), 1), round(deff(z$dR2_g05 > 0), 1),
        sprintf("%.0f%%", 100 * sum(head(top$n, 10)) / nrow(fp)), sprintf("%.0f%%", 100 * mean(fp$rel_fwd_g05 > 1)),
        sprintf("%d (p=%.3f) ; %d (p=%.3f)", sum(lr$r > 0), binom.test(sum(lr$r > 0), nrow(lr))$p.value, sum(lr$r1 > 0), binom.test(sum(lr$r1 > 0), nrow(lr))$p.value)))
}
# slope-ratio AUC: plateau-core censuses against all symmetric (m = 0.025) forward censuses
auc <- function(a, b) { a <- a[!is.na(a)]; b <- b[!is.na(b)]; r <- rank(c(a, b)); (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b)) }
for (s in ASYM) { a <- -log(cr_all$rel_fwd_g05[cr_all$scenario == s & cr_all$phase == "plateau" & cr_all$rel_fwd_g05 > 0])
  b <- -log(sym_fwd$rel_fwd_g05[sym_fwd$rel_fwd_g05 > 0]); put(paste(s, "AUC of b_fwd/b_rev, plateau core vs Symmetric (m = 0.025)"), round(auc(a, b), 3)) }
put("Symmetric (m = 0.025) median b_fwd/b_rev over all censuses", round(median(sym_fwd$rel_fwd_g05, na.rm = TRUE), 2))

## ---- S10 sampling ---------------------------------------------------------------------------------
cat("\n== S10\n")
si <- ld(file.path(OUTD, "sampling_intensity.rda")); res <- si$res; sp <- res |> filter(scheme == "spread")
asy <- sp |> filter(scenario %in% ASYM)
m1 <- glm(I(p_S < 0.05) ~ deg_share + log(K) + log(n), family = binomial, data = asy); put("logit rejection ~ deg_share + log K + log n: z", round(coef(summary(m1))[-1, 3], 1))
lo <- res |> filter(scenario %in% ASYM, (scheme == "loci") | (scheme == "spread" & K %in% c(25, 18, 12, 8)), n %in% c(10, 20, 30, 50, 100)) |> mutate(Lx = ifelse(scheme == "loci", L, 20L))
m2 <- glm(I(p_S < 0.05) ~ log(Lx) + log(n) + log(K), family = binomial, data = lo); put("logit rejection ~ log L + log n + log K: z", round(coef(summary(m2))[-1, 3], 1))
ds <- sp |> group_by(scenario = ifelse(scenario %in% ASYM, "asym", scenario), n) |> summarise(ds = median(deg_share, na.rm = TRUE), cs = median(abs(cor_S_S0), na.rm = TRUE), .groups = "drop")
print(as.data.frame(ds), digits = 3)
d10 <- sp |> filter(n == 10) |> group_by(K) |> summarise(ds = median(deg_share, na.rm = TRUE)); put("median degree share at n = 10, K = 5..25", round(d10$ds, 2))
for (s in c(REF, "Symmetric (m = 0.005)", ASYM)) {
  z <- sp |> filter(scenario == s, n >= 30)
  put(paste(s, "n>=30: r<0 range over K / ratio<1 range over K"),
      c(paste(round(100 * range(tapply(z$r_S < 0, z$K, mean, na.rm = TRUE)), 1), collapse = "–"), paste(round(100 * range(tapply(z$ratio < 1, z$K, mean, na.rm = TRUE)), 1), collapse = "–")))
  lmr <- z |> group_by(K, lineage) |> summarise(r = mean(r_S, na.rm = TRUE), .groups = "drop") |> group_by(K) |> summarise(f = mean(r < 0))
  put(paste(s, "n>=30: lineages with mean r<0, range over K"), paste(round(100 * range(lmr$f), 0), collapse = "–"))
}
cz <- si$cens |> left_join(res |> distinct(scenario, lineage, generation, Gst, n_poly_pop), by = c("scenario", "lineage", "generation"))
put("sampling censuses median G_ST (Sym .025 / Sym .005 / Redistributed / Obstructed)",
    round(sapply(c(REF, "Symmetric (m = 0.005)", ASYM), function(s) median(cz$Gst[cz$scenario == s], na.rm = TRUE)), 3))
ct <- res |> filter(K == 10, n == 30, scheme %in% c("spread", "contiguous"), scenario %in% c("Redistributed", REF)) |> mutate(sp_ = sapply(strsplit(demes, "-"), function(d) diff(range(as.integer(d)))))
put("K=10 n=30 span (deme units) contiguous / spread, median", c(median(ct$sp_[ct$scheme == "contiguous"]), median(ct$sp_[ct$scheme == "spread"])))

saveRDS(V, file.path(OUTD, "supplement_values.rds"))
