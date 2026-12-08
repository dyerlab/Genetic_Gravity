#' Computer Note (Molecular Ecology Resources, gstudio 1.17): evaluation E1.
#' Agreement of gstudio's diversity and structure estimators with mmod
#' (Winter 2012) and hierfstat (Goudet 2005).
#'
#' Data sets
#'   arapat, by site       363 beetles, 39 sites, 8 codominant loci, missing data
#'   arapat, by lineage    the same beetles in 3 lineages (Species)
#'   gravity               2,500 individuals, 25 populations, 20 biallelic loci
#'   SNP panel             25 stepping-stone demes x 20 diploids, 1,000 biallelic
#'                         loci, 5% of genotypes set missing at random
#'
#' Conversion: each locus column is written as "a:b" strings, missing as NA,
#' and read with adegenet::df2genind(sep = ":"); mmod and hierfstat both take
#' the genind object.  Statistics are compared cell by cell (stratum x locus,
#' or locus, or multilocus).  Where the two packages define a statistic
#' differently, the reference value is also recomputed from gstudio's own
#' allele frequencies and heterozygosities under the reference definition, so
#' the residual difference isolates the computation from the definition.
#'
#' Output: computer_note/data/table2_estimator_agreement.csv and
#' computer_note/data/note_estimators_log.txt.
#' Run from the computer_note/ folder:  Rscript R/note_estimators.R

suppressPackageStartupMessages({
  library(gstudio)
  library(dplyr)
  library(adegenet)
  library(mmod)
  library(hierfstat)
})

set.seed(2026)
dir.create("data", showWarnings = FALSE)
sink("data/note_estimators_log.txt", split = TRUE)
cat("gstudio", as.character(packageVersion("gstudio")),
    "| mmod", as.character(packageVersion("mmod")),
    "| hierfstat", as.character(packageVersion("hierfstat")),
    "| adegenet", as.character(packageVersion("adegenet")),
    "|", R.version.string, "\n\n")

# ---- Data sets -----------------------------------------------------------------
data(arapat)
data(gravity)

K <- 25; pops <- sprintf("Pop%02d", 1:K)
M <- matrix(0, K, K, dimnames = list(pops, pops))
i <- 1:(K - 1); M[cbind(i, i + 1)] <- M[cbind(i + 1, i)] <- 0.05
diag(M) <- 1 - rowSums(M)
p0 <- setNames(lapply(runif(1000, 0.1, 0.9), function(q) c("01" = q, "02" = 1 - q)),
               sprintf("SNP%04d", 1:1000))
snp <- wf_genotypes(wf_frequencies(p0, M, Ne = 50, ngen = 200), n = 20)
snp_loci <- column_class(snp, "locus")
for (l in snp_loci) {
  miss <- which(runif(nrow(snp)) < 0.05)
  v <- snp[[l]]; v[miss] <- locus(""); snp[[l]] <- v
}
cat(sprintf("SNP panel: %d individuals, %d demes, %d loci, %.1f%% missing genotypes\n",
            nrow(snp), K, length(snp_loci),
            100 * mean(sapply(snp[snp_loci], is.na))))
snp_mono <- sum(sapply(snp[snp_loci], function(l) length(unique(as.character(l[!is.na(l)])))) == 1)
cat("monomorphic SNPs after drift:", snp_mono, "\n\n")

sets <- list(
  list(name = "arapat (sites)",    x = arapat,  stratum = "Population"),
  list(name = "arapat (lineages)", x = arapat,  stratum = "Species"),
  list(name = "gravity",           x = gravity, stratum = "Population"),
  list(name = "SNP panel",         x = snp,     stratum = "Population")
)

to_genind <- function(x, stratum) {
  loci <- column_class(x, "locus")
  m <- sapply(loci, function(l) { v <- as.character(x[[l]]); v[v == ""] <- NA; v })
  suppressWarnings(df2genind(m, sep = ":", ploidy = 2, ncode = NULL,
                             pop = factor(x[[stratum]])))
}

# Long tables keyed by Stratum x Locus, and helpers to compare them.
cmp <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  c(max_abs = if (any(ok)) max(abs(a[ok] - b[ok])) else NA_real_,
    n = sum(ok), n_na_mismatch = sum(is.finite(a) != is.finite(b)))
}
mat_long <- function(m, value) {
  data.frame(Locus = rep(rownames(m), ncol(m)),
             Stratum = rep(colnames(m), each = nrow(m)),
             ref = as.vector(m), stringsAsFactors = FALSE)
}

rows <- list()
add <- function(set, stat, ref, level, r, note) {
  rows[[length(rows) + 1]] <<- data.frame(
    Data = set, Statistic = stat, Reference = ref, Level = level,
    Compared = r[["n"]], MaxAbsDiff = r[["max_abs"]],
    NAMismatch = r[["n_na_mismatch"]], Note = note, stringsAsFactors = FALSE)
}

for (s in sets) {
  x <- droplevels(s$x); st <- s$stratum; nm <- s$name
  x <- x[!is.na(x[[st]]), ]
  loci <- column_class(x, "locus")
  cat("====", nm, "| stratum =", st, "|", nrow(x), "individuals,",
      length(unique(x[[st]])), "strata,", length(loci), "loci\n")
  g <- to_genind(x, st)
  hf <- genind2hierfstat(g)
  bs <- basic.stats(hf, diploid = TRUE, digits = 12)

  # --- Within strata: A, Ho, He, Fis ---------------------------------------------
  gd <- genetic_diversity(x, stratum = st, mode = c("A", "Ho", "He", "Fis"))
  gd$Stratum <- as.character(gd$Stratum); gd$Locus <- as.character(gd$Locus)
  key <- function(d) paste(d$Stratum, d$Locus)

  nam <- as.matrix(nb.alleles(hf)); colnames(nam) <- colnames(bs$Ho)
  na <- mat_long(nam, "A")
  na$ref[na$ref == 0] <- NA  # strata not genotyped at a locus
  a <- gd$A[match(key(na), key(gd))]
  add(nm, "A (alleles per stratum)", "hierfstat nb.alleles()", "stratum x locus",
      cmp(a, na$ref), "count of distinct alleles")

  ho <- mat_long(bs$Ho, "Ho")
  add(nm, "Ho", "hierfstat basic.stats()", "stratum x locus",
      cmp(gd$Ho[match(key(ho), key(gd))], ho$ref), "same definition")

  # Expected heterozygosity: hierfstat's Hs is Nei (1987), which subtracts an
  # observed-heterozygosity term; gstudio's He is 1 - sum(p^2) (small.N = FALSE)
  # or 2n/(2n - 1)(1 - sum p^2) (small.N = TRUE).
  hs <- mat_long(bs$Hs, "Hs")
  he_raw <- gd$He[match(key(hs), key(gd))]
  add(nm, "He vs Hs (Nei 1987)", "hierfstat basic.stats()", "stratum x locus",
      cmp(he_raw, hs$ref), "definitions differ: Nei (1987) Ho term")
  nh <- mat_long(bs$n.ind.samp, "n")$ref
  ho_g <- gd$Ho[match(key(hs), key(gd))]
  hs_from_g <- nh / (nh - 1) * (he_raw - ho_g / (2 * nh))
  add(nm, "Hs (Nei 1987) from gstudio frequencies", "hierfstat basic.stats()",
      "stratum x locus", cmp(hs_from_g, hs$ref), "reference definition applied to gstudio p, Ho")

  fis <- mat_long(bs$Fis, "Fis")
  fis_from_g <- 1 - ho_g / hs_from_g
  add(nm, "Fis vs hierfstat Fis", "hierfstat basic.stats()", "stratum x locus",
      cmp(gd$Fis[match(key(fis), key(gd))], fis$ref), "gstudio 1 - Ho/He; hierfstat 1 - Ho/Hs (Nei 1987)")
  add(nm, "Fis (Nei 1987) from gstudio frequencies", "hierfstat basic.stats()",
      "stratum x locus", cmp(fis_from_g, fis$ref), "reference definition applied to gstudio p, Ho")

  # --- Among strata: Hs, Ht, Gst, Dest (mmod) ---------------------------------------
  ds <- suppressWarnings(diff_stats(g))
  dj <- suppressWarnings(D_Jost(g))
  gs <- genetic_structure(x, stratum = st, mode = "Gst")
  gD <- genetic_structure(x, stratum = st, mode = "Dest")
  gP <- genetic_structure(x, stratum = st, mode = "Gst_prime")
  per <- match(rownames(ds$per.locus), gs$Locus)
  ml <- which(gs$Locus == "Multilocus")
  add(nm, "Hs (Nei & Chesser 1983)", "mmod diff_stats()", "locus",
      cmp(gs$Hs[per], ds$per.locus[, "Hs"]), "same definition")
  add(nm, "Ht (Nei & Chesser 1983)", "mmod diff_stats()", "locus",
      cmp(gs$Ht[per], ds$per.locus[, "Ht"]), "same definition")
  add(nm, "Gst", "mmod diff_stats()", "locus",
      cmp(gs$Gst[per], ds$per.locus[, "Gst"]), "same definition")
  add(nm, "Dest", "mmod diff_stats()", "locus",
      cmp(gD$Dest[per], ds$per.locus[, "D"]), "same definition; NA mismatches are monomorphic loci (mmod D = 0)")
  add(nm, "Gst", "mmod diff_stats()", "multilocus",
      cmp(gs$Gst[ml], ds$global[["Gst_est"]]), "ratio of mean Hs and Ht")
  add(nm, "Dest", "mmod D_Jost()", "multilocus",
      cmp(gD$Dest[ml], dj$global.het), "from mean Hs and Ht")
  # mmod sets D = 0 at a monomorphic locus (gstudio: NA), and one zero makes
  # mmod's harmonic mean 0; compare also with mmod's per-locus D at the
  # polymorphic loci.
  mono <- ds$per.locus[, "Ht"] == 0
  cat("monomorphic loci (mmod D = 0, gstudio NA):", sum(mono), "\n")
  if (all(gD$Dest[per] > 0, na.rm = TRUE)) {
    gDh <- genetic_structure(x, stratum = st, mode = "Dest", multilocus = "harmonic")
    add(nm, "Dest (harmonic mean of loci)", "mmod D_Jost()", "multilocus",
        cmp(gDh$Dest[ml], dj$global.harm_mean),
        if (any(mono)) "definitions differ: mmod includes D = 0 at monomorphic loci" else "same definition")
    if (any(mono))
      add(nm, "Dest (harmonic mean, polymorphic loci)", "mmod D_Jost() per locus", "multilocus",
          cmp(gDh$Dest[ml], 1 / mean(1 / dj$per.locus[!mono])), "mmod per-locus D, monomorphic loci left out")
  }

  # mmod's Gst_Hedrick() is G''st (Meirmans & Hedrick 2011); gstudio's
  # Gst_prime is Hedrick's (2005) G'st.
  gh <- suppressWarnings(Gst_Hedrick(g))
  add(nm, "G'st (Hedrick 2005) vs G''st", "mmod Gst_Hedrick()", "locus",
      cmp(gP$Gst_prime[per], gh$per.locus), "definitions differ: G''st of Meirmans & Hedrick (2011)")
  kl <- vapply(rownames(ds$per.locus), function(l)
    length(unique(x[[st]][!is.na(x[[l]])])), numeric(1))
  hsl <- gs$Hs[per]; htl <- gs$Ht[per]
  gpp <- kl * (htl - hsl) / ((kl * htl - hsl) * (1 - hsl))
  add(nm, "G''st from gstudio Hs, Ht", "mmod Gst_Hedrick()", "locus",
      cmp(gpp, gh$per.locus), "reference definition applied to gstudio Hs, Ht")

  # --- hierfstat per-locus Ht, Fst, Dest (Nei 1987 forms) ----------------------------
  pl <- bs$perloc
  plm <- match(rownames(pl), gs$Locus)
  add(nm, "Gst vs hierfstat Fst", "hierfstat basic.stats()", "locus",
      cmp(gs$Gst[plm], pl$Fst), "definitions differ: Nei (1987) Ho term")
  add(nm, "Dest vs hierfstat Dest", "hierfstat basic.stats()", "locus",
      cmp(gD$Dest[plm], pl$Dest), "definitions differ: Nei (1987) Ho term")
  gF <- genetic_structure(x, stratum = st, mode = "Fst")
  add(nm, "Fst mode vs hierfstat Fst", "hierfstat basic.stats()", "locus",
      cmp(gF$Fst[plm], pl$Fst), "Nei (1987) Ho term in both; gstudio Ht() drops strata with < 3 genotyped")
  # Recompute hierfstat's per-locus Hs, Ht, Fst and Dest from gstudio quantities,
  # in hierfstat's pooled form (strata genotyped at the locus only):
  #   n~ = harmonic mean stratum size; Ho = mean stratum Ho; sp2 = mean sum(p^2)
  #   Hs = n~/(n~ - 1) (1 - sp2 - Ho/(2 n~));  Ht = 1 - sum(pbar^2) + Hs/(n~ np) - Ho/(2 n~ np)
  #   Fst = (Ht - Hs)/Ht;  Dest = np/(np - 1) (Ht - Hs)/(1 - Hs)
  fr <- frequencies(x, stratum = st)
  fr$Stratum <- as.character(fr$Stratum)
  hsx <- data.frame(Locus = hs$Locus, Stratum = hs$Stratum, ho = ho_g, n = nh,
                    sp2 = 1 - he_raw)
  rec <- lapply(rownames(pl), function(l) {
    d <- hsx[hsx$Locus == l & !is.na(hsx$n) & hsx$n > 0, ]
    np <- nrow(d); ntil <- np / sum(1 / d$n)
    f <- fr[fr$Locus == l & fr$Stratum %in% d$Stratum, ]
    pbar <- tapply(f$Frequency, f$Allele, sum) / np
    Ho <- mean(d$ho); sp2 <- mean(d$sp2)
    Hs <- ntil / (ntil - 1) * (1 - sp2 - Ho / (2 * ntil))
    Ht <- 1 - sum(pbar^2) + Hs / (ntil * np) - Ho / (2 * ntil * np)
    Dst <- Ht - Hs
    c(Hs = Hs, Ht = Ht, Fst = Dst / Ht, Dest = np / (np - 1) * Dst / (1 - Hs))
  })
  rec <- do.call(rbind, rec)
  add(nm, "Hs (Nei 1987, pooled) from gstudio frequencies", "hierfstat basic.stats()", "locus",
      cmp(rec[, "Hs"], pl$Hs), "reference definition applied to gstudio p, Ho")
  add(nm, "Ht (Nei 1987) from gstudio frequencies", "hierfstat basic.stats()", "locus",
      cmp(rec[, "Ht"], pl$Ht), "reference definition applied to gstudio p, Ho")
  add(nm, "Fst (Nei 1987) from gstudio frequencies", "hierfstat basic.stats()", "locus",
      cmp(rec[, "Fst"], pl$Fst), "reference definition applied to gstudio p, Ho")
  add(nm, "Dest (Nei 1987) from gstudio frequencies", "hierfstat basic.stats()", "locus",
      cmp(rec[, "Dest"], pl$Dest), "reference definition applied to gstudio p, Ho")
  cat("\n")
}

tab <- bind_rows(rows)
op <- options(width = 200)
print(tab |> mutate(MaxAbsDiff = signif(MaxAbsDiff, 3)) |> select(-Note), row.names = FALSE)
options(op)
write.csv(tab, "data/table2_estimator_agreement.csv", row.names = FALSE)

cat("\nSummary across data sets (largest absolute difference):\n")
print(tab |> group_by(Statistic, Reference) |>
        summarise(Compared = sum(Compared), MaxAbsDiff = signif(max(MaxAbsDiff, na.rm = TRUE), 3),
                  NAMismatch = sum(NAMismatch), .groups = "drop") |> as.data.frame(),
      row.names = FALSE)
sink()
