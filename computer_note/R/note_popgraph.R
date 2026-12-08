#' Computer Note (Molecular Ecology Resources, gstudio 1.17): evaluation E2.
#' Population Graph functions in gstudio 1.17.0 against the separate popgraph
#' package, and one continuous graph workflow on arapat.
#'
#' (a) Inventory.  The exported functions of popgraph are read from its
#'     NAMESPACE files only (the package is not installed or run):
#'       data/popgraph_1.4_NAMESPACE.txt    last CRAN release (2014-06-03),
#'         from cran.r-project.org/src/contrib/Archive/popgraph/popgraph_1.4.tar.gz
#'       data/popgraph_1.6.1_NAMESPACE.txt  last version of the separate package,
#'         github.com/dyerlab/popgraph at e47ec32 (2026-09-30)
#'     and compared with the exports of gstudio 1.17.0.  The baseline for "new"
#'     is 1.6.1, so nothing that already existed in the separate package is
#'     counted as new.
#' (b) Workflow.  From the arapat data frame: decorated Population Graph,
#'     bootstrap edge support (999 resamples of individuals within sites),
#'     isolation by distance against isolation by graph distance (all sites and
#'     the Peninsula lineage), edge contortion against great-circle distance,
#'     topological congruence of graphs built from complementary halves of the
#'     loci (all 35 splits of 8 loci into 4 + 4), and export to sf and GeoJSON.
#'
#' Output: data/table3_graph_functions.csv, data/popgraph_*.csv,
#' data/arapat_popgraph.geojson, media/fig4-graph-workflow-arapat.png and
#' data/note_popgraph_log.txt.
#' Run from the computer_note/ folder:  Rscript R/note_popgraph.R

suppressPackageStartupMessages({
  library(gstudio)
  library(dplyr)
  library(igraph)
  library(ggplot2)
  library(sf)
})

set.seed(1311)
sink("data/note_popgraph_log.txt", split = TRUE)
cat("gstudio", as.character(packageVersion("gstudio")),
    "| igraph", as.character(packageVersion("igraph")),
    "| sf", as.character(packageVersion("sf")),
    "|", R.version.string, "\n\n")

# ---- (a) Inventory -------------------------------------------------------------------
read_exports <- function(f) {
  ln <- readLines(f)
  ex <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", ln, value = TRUE))
  s3 <- sub('^S3method\\("?([^",]+)"?,\\s*([^)]+)\\)$', "\\1.\\2",
            grep("^S3method\\(", ln, value = TRUE))
  sort(unique(c(ex, s3)))
}
pg14  <- read_exports("data/popgraph_1.4_NAMESPACE.txt")
pg161 <- read_exports("data/popgraph_1.6.1_NAMESPACE.txt")
gs    <- sort(c(getNamespaceExports("gstudio"),
                "plot.popgraph", "-.popgraph"))

# Graph functions of gstudio that never existed in popgraph, by task.  This list
# is the judgement of what counts as a Population Graph function: it takes or
# returns a graph, or analyses quantities defined on one.
new_graph <- tribble(
  ~Function,                 ~Task,
  "population_graph",        "Construction",
  "plot.popgraph",           "Display",
  "plot_nodes",              "Display",
  "animate_popgraphs",       "Display",
  "to_jgf",                  "Export",
  "ibgd",                    "Isolation",
  "genetic_isolation",       "Isolation",
  "popgraph_diagnostics",    "Study design",
  "popgraph_null",           "Study design",
  "tune_Ne",                 "Study design",
  "locus_subsample_null",    "Study design",
  "neighbourhood_weights",   "Genetic gravity",
  "source_sink_scores",      "Genetic gravity",
  "gravity_edges",           "Genetic gravity",
  "gravity_field",           "Genetic gravity",
  "gravity_surface",         "Genetic gravity",
  "gravity_congruence",      "Genetic gravity",
  "dcgd",                    "Genetic gravity",
  "source_sink_test",        "Genetic gravity",
  "msr_null",                "Genetic gravity"
)
stopifnot(all(new_graph$Function %in% gs))
stopifnot(!any(new_graph$Function %in% pg161))

inv <- tibble(Function = sort(unique(c(pg14, pg161, new_graph$Function)))) |>
  mutate(in_1.4 = Function %in% pg14,
         in_1.6.1 = Function %in% pg161,
         in_gstudio = Function %in% gs,
         Status = case_when(
           in_1.4 & in_gstudio                ~ "carried over from popgraph 1.4",
           !in_1.4 & in_1.6.1 & in_gstudio    ~ "carried over from popgraph 1.5-1.6.1",
           (in_1.4 | in_1.6.1) & !in_gstudio  ~ "not carried over",
           TRUE                               ~ "new in gstudio")) |>
  left_join(new_graph, by = "Function")
# Renamed: popgraph 1.4's read.popgraph() is read_popgraph() in 1.6.1 and gstudio.
inv$Status[inv$Function == "read.popgraph"] <- "renamed (read_popgraph)"
cat("Exports: popgraph 1.4", length(pg14), "| popgraph 1.6.1", length(pg161),
    "| gstudio 1.17.0", length(gs), "\n")
print(table(inv$Status))
cat("\nNot carried over:", paste(inv$Function[inv$Status == "not carried over"], collapse = ", "), "\n")
cat("Carried over from 1.5-1.6.1:",
    paste(inv$Function[inv$Status == "carried over from popgraph 1.5-1.6.1"], collapse = ", "), "\n")
cat("\nNew in gstudio, by task:\n")
print(inv |> filter(Status == "new in gstudio") |> group_by(Task) |>
        summarise(n = n(), Functions = paste(Function, collapse = ", ")) |>
        as.data.frame(), right = FALSE)
cat("New relative to CRAN popgraph 1.4 only:",
    sum(inv$in_gstudio & !inv$in_1.4 & inv$Status != "renamed (read_popgraph)"), "\n")
write.csv(inv, "data/table3_graph_functions.csv", row.names = FALSE)

# ---- (b) Workflow on arapat -----------------------------------------------------------
data(arapat)
loci <- column_class(arapat, "locus")

# 1. Decorated graph
graph <- population_graph(arapat, stratum = "Population", decorate = TRUE)
lineage <- arapat |> count(Population, Species) |> group_by(Population) |>
  summarise(Lineage = as.character(Species[which.max(n)]))
V(graph)$Lineage <- lineage$Lineage[match(V(graph)$name, as.character(lineage$Population))]
cat(sprintf("\n1. Graph: %d nodes, %d edges, %d components; node attributes: %s\n",
            vcount(graph), ecount(graph), components(graph)$no,
            paste(vertex_attr_names(graph), collapse = ", ")))

# 2. Bootstrap edge support
mv <- to_mv(arapat)
t_boot <- system.time(
  boot <- suppressMessages(permute_popgraph(mv, arapat$Population, nboot = 999))
)
# permute_popgraph() returns the observed graph with the bootstrap proportion of
# each edge in the edge attribute "probability" (weight stays cGD).
stopifnot(identical(as_edgelist(boot), as_edgelist(graph)))
el <- as_edgelist(graph)
support <- E(boot)$probability
E(graph)$support <- support
lin_e <- cbind(V(graph)$Lineage[match(el[, 1], V(graph)$name)],
               V(graph)$Lineage[match(el[, 2], V(graph)$name)])
between <- lin_e[, 1] != lin_e[, 2]
cat(sprintf("\n2. Bootstrap (999 resamples, %.0f s): support median %.2f (range %.2f-%.2f);",
            t_boot[["elapsed"]], median(support), min(support), max(support)),
    sprintf("%d of %d edges >= 0.50, %d >= 0.95\n",
            sum(support >= 0.5), length(support), sum(support >= 0.95)))
cat("   edges between lineages:\n")
print(data.frame(from = el[between, 1], to = el[between, 2],
                 lineages = paste(lin_e[between, 1], lin_e[between, 2], sep = "-"),
                 support = round(support[between], 3)), row.names = FALSE)
cat(sprintf("   median support: between lineages %.2f, within %.2f\n",
            median(support[between]), median(support[!between])))

# 3. Isolation by distance (Nei's distance) against isolation by graph distance (cGD)
# Peninsula lineage, sites with at least 4 peninsular beetles (the minimum
# permute_popgraph() accepts; the same 27 sites as the companion paper's case study).
pen <- filter(arapat, Species == "Peninsula")
pen_n <- table(pen$Population)
pen <- droplevels(filter(pen, Population %in% names(pen_n)[pen_n >= 4]))
cat(sprintf("\n   Peninsula: %d sites with >= 4 peninsular beetles (%d beetles); dropped %d sites (%s)\n",
            n_distinct(pen$Population), nrow(pen), sum(pen_n < 4 & pen_n > 0),
            paste(names(pen_n)[pen_n < 4 & pen_n > 0], collapse = ", ")))
iso <- list()
for (set in c("All sites", "Peninsula")) {
  d <- if (set == "All sites") arapat else pen
  for (m in c("IBD", "IBGD")) {
    r <- genetic_isolation(d, stratum = "Population", mode = m, nperm = 999)
    iso[[length(iso) + 1]] <- data.frame(
      Data = set, Mode = m, r = unname(r$statistic),
      pairs = unname(r$parameter[1]), R2 = unname(r$estimate["R2"]),
      slope = unname(r$estimate["slope"]), p = r$p.value)
  }
}
iso <- bind_rows(iso)
cat("\n3. Isolation by distance (Nei) and by graph distance (cGD), Mantel 999 permutations\n")
print(iso, digits = 3, row.names = FALSE)
write.csv(iso, "data/popgraph_isolation.csv", row.names = FALSE)

# 4. Edge contortion, mode = "spatial" (default): log of each edge's cGD over
# the cGD expected at its great-circle length under the graph's IBGD fit
# (positive = compressed: genetically farther apart than their distance implies,
# suggesting a barrier; negative = extended: long-distance connection), with a
# 95% bootstrap interval from 999 resamples of individuals within sites; an
# edge is labelled Compressed or Extended only when its interval excludes zero.
# mode = "graph" (each edge's cGD per km relative to the graph-wide ratio) is
# reported alongside for comparison, without a bootstrap.
coords <- strata_coordinates(arapat)
geo <- as.matrix(strata_distance(coords, mode = "Circle"))
geo <- geo[V(graph)$name, V(graph)$name]
t_ct <- system.time(graph <- edge_contortion(graph, x = arapat, nboot = 999))
ct <- data.frame(from = el[, 1], to = el[, 2], cGD = E(graph)$weight,
                 km = geo[el], contortion = E(graph)$contortion,
                 low = E(graph)$contortion_low, high = E(graph)$contortion_high,
                 stretch = E(graph)$stretch, support = support,
                 lineages = paste(lin_e[, 1], lin_e[, 2], sep = "-"))
cat(sprintf("\n4. Edge contortion (999 bootstrap replicates, %.0f s): median %.2f, range %.2f to %.2f\n",
            t_ct[["elapsed"]], median(ct$contortion), min(ct$contortion), max(ct$contortion)))
ct$contortion_graph <- E(edge_contortion(graph, mode = "graph"))$contortion
fit <- graph_attr(graph, "contortion_ibgd")
cat(sprintf("   IBGD reference: cGD = %.3f + %.4f km\n", fit[["intercept"]], fit[["slope"]]))
cat(sprintf("   Spearman rho(contortion, km): spatial %.2f, graph %.2f; rho(spatial, graph) %.2f\n",
            cor(ct$contortion, ct$km, method = "spearman"),
            cor(ct$contortion_graph, ct$km, method = "spearman"),
            cor(ct$contortion, ct$contortion_graph, method = "spearman")))
cat("   median km by label:",
    paste(names(tapply(ct$km, ct$stretch, median)), round(tapply(ct$km, ct$stretch, median)), collapse = "; "), "\n")
cat("   labels:", paste(names(table(ct$stretch)), table(ct$stretch), collapse = "; "), "\n")
cat("   labelled edges by lineage pair:\n")
print(table(ct$lineages, ct$stretch))
cat("   five most compressed and five most extended edges:\n")
print(bind_rows(ct |> arrange(desc(contortion)) |> head(5), ct |> arrange(contortion) |> head(5)) |>
        mutate(across(c(cGD, km, contortion, low, high, support), \(v) round(v, 2))), row.names = FALSE)
cat(sprintf("   Spearman rho(|contortion|, support) = %.2f; median support: labelled %.2f, Neither %.2f\n",
            cor(abs(ct$contortion), ct$support, method = "spearman"),
            median(ct$support[ct$stretch != "Neither"]), median(ct$support[ct$stretch == "Neither"])))
write.csv(ct, "data/popgraph_edges_support_contortion.csv", row.names = FALSE)

# 5. Topological congruence of graphs from complementary halves of the loci
splits <- combn(loci, 4, simplify = FALSE)
splits <- splits[vapply(splits, function(s) loci[1] %in% s, logical(1))]   # 35 unique 4+4 splits
npairs <- choose(vcount(graph), 2)
cong <- lapply(splits, function(h1) {
  h2 <- setdiff(loci, h1)
  g1 <- suppressWarnings(population_graph(arapat[, c("Population", h1)], stratum = "Population"))
  g2 <- suppressWarnings(population_graph(arapat[, c("Population", h2)], stratum = "Population"))
  cg <- suppressWarnings(congruence_topology(g1, g2))
  tc <- suppressWarnings(test_congruence(g1, g2))
  shared <- ecount(cg)
  # Chance overlap: hypergeometric tail for edges drawn from all site pairs
  p_hyper <- phyper(shared - 1, ecount(g1), npairs - ecount(g1), ecount(g2), lower.tail = FALSE)
  # Edges of the full graph recovered by both halves
  full_keys <- apply(el, 1, function(z) paste(sort(z), collapse = "|"))
  ck <- apply(as_edgelist(cg), 1, function(z) paste(sort(z), collapse = "|"))
  data.frame(half1 = paste(h1, collapse = "+"), half2 = paste(h2, collapse = "+"),
             edges1 = ecount(g1), edges2 = ecount(g2), shared = shared,
             expected = ecount(g1) * ecount(g2) / npairs, p_overlap = p_hyper,
             shared_in_full = sum(ck %in% full_keys),
             r_cgd = unname(tc$estimate), p_cgd = tc$p.value)
})
cong <- bind_rows(cong)
cat(sprintf("\n5. Congruence over %d splits of the loci into 4 + 4:\n", nrow(cong)))
cat(sprintf("   edges per half-graph: median %.0f (range %d-%d)\n",
            median(c(cong$edges1, cong$edges2)), min(c(cong$edges1, cong$edges2)),
            max(c(cong$edges1, cong$edges2))))
cat(sprintf("   shared edges: median %.0f (range %d-%d), expected by chance median %.1f;",
            median(cong$shared), min(cong$shared), max(cong$shared), median(cong$expected)),
    sprintf("overlap p < 0.05 in %d of %d splits\n", sum(cong$p_overlap < 0.05), nrow(cong)))
cat(sprintf("   cGD congruence r (test_congruence): median %.2f (range %.2f-%.2f); p < 0.05 in %d of %d\n",
            median(cong$r_cgd), min(cong$r_cgd), max(cong$r_cgd),
            sum(cong$p_cgd < 0.05), nrow(cong)))
cat(sprintf("   shared edges that are also in the 8-locus graph: median %.0f\n",
            median(cong$shared_in_full)))
write.csv(cong, "data/popgraph_congruence_splits.csv", row.names = FALSE)

# 6. Export
nodes_sf <- to_sf(graph, what = "nodes")
edges_sf <- to_sf(graph, what = "edges")
gj <- "data/arapat_popgraph.geojson"
if (file.exists(gj)) file.remove(gj)
invisible(to_geojson(graph, gj))
gj_read <- sf::st_read(gj, quiet = TRUE)
cat(sprintf("\n6. Export: to_sf() nodes %s (%d rows, %d attributes), edges %s (%d rows, %d attributes);",
            class(st_geometry(nodes_sf))[1], nrow(nodes_sf), ncol(nodes_sf) - 1,
            class(st_geometry(edges_sf))[1], nrow(edges_sf), ncol(edges_sf) - 1),
    sprintf("GeoJSON %d features, re-read with sf::st_read() (%s)\n", nrow(gj_read),
            { tt <- table(droplevels(st_geometry_type(gj_read))); paste(names(tt), tt, collapse = ", ") }))
cat("   edge attributes exported:", paste(setdiff(names(edges_sf), attr(edges_sf, "sf_column")),
                                          collapse = ", "), "\n")

# ---- Figure 4 -----------------------------------------------------------------------
base <- NULL
if (requireNamespace("rnaturalearth", quietly = TRUE) &&
    requireNamespace("rnaturalearthdata", quietly = TRUE)) {
  land <- rnaturalearth::ne_countries(country = c("Mexico", "United States of America"),
                                      scale = "medium", returnclass = "sf")
}
# to_sf() carries the edge attributes (support, contortion) in graph edge order.
stopifnot(identical(edges_sf$from, el[, 1]), identical(edges_sf$to, el[, 2]),
          isTRUE(all.equal(edges_sf$support, ct$support)))
edges_sf$confident <- factor(ifelse(edges_sf$stretch == "Neither", "Spans zero", "Excludes zero"),
                             levels = c("Excludes zero", "Spans zero"))
lim <- max(abs(edges_sf$contortion), na.rm = TRUE)
pA <- ggplot()
if (exists("land")) pA <- pA + geom_sf(data = land, fill = "grey92", colour = "grey55", linewidth = 0.3)
pA <- pA +
  geom_sf(data = edges_sf, aes(linewidth = support, colour = contortion, linetype = confident),
          lineend = "round") +
  geom_sf(data = nodes_sf, aes(fill = Lineage), shape = 21, size = 2.2) +
  scale_linewidth(range = c(0.2, 1.6), limits = c(0, 1), name = "Bootstrap\nsupport") +
  scale_colour_gradient2(low = "#2166AC", mid = "grey55", high = "#B2182B", midpoint = 0,
                         limits = c(-lim, lim),
                         name = "Contortion\n(+ compressed,\n\u2212 extended)") +
  scale_linetype_manual(values = c("Excludes zero" = "solid", "Spans zero" = "22"),
                        name = "95% interval", drop = FALSE) +
  scale_fill_manual(values = c(Cape = "#E69F00", Mainland = "#009E73", Peninsula = "#56B4E9")) +
  coord_sf(xlim = c(-117.5, -108.5), ylim = c(22.5, 32.5), expand = FALSE) +
  labs(x = NULL, y = NULL, tag = "A") +
  theme_minimal(base_size = 10) +
  theme(panel.background = element_rect(fill = "aliceblue", colour = NA))

nei <- as.matrix(genetic_distance(arapat, stratum = "Population", mode = "Nei"))
cgd <- as.matrix(genetic_distance(arapat, stratum = "Population", mode = "cGD"))
geo_all <- as.matrix(strata_distance(coords, mode = "Circle"))
nmz <- rownames(geo_all)
ut <- upper.tri(geo_all)
pairs <- bind_rows(
  data.frame(Distance = "Nei's D (IBD)", km = geo_all[ut], value = nei[nmz, nmz][ut]),
  data.frame(Distance = "cGD (IBGD)", km = geo_all[ut], value = cgd[nmz, nmz][ut])) |>
  filter(is.finite(value)) |>
  mutate(Distance = factor(Distance, levels = c("Nei's D (IBD)", "cGD (IBGD)")))
pB <- ggplot(pairs, aes(km, value)) +
  geom_point(size = 0.6, alpha = 0.4) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#0072B2", linewidth = 0.7) +
  facet_wrap(~Distance, ncol = 1, scales = "free_y") +
  labs(x = "Great-circle distance (km)", y = "Genetic distance", tag = "B") +
  theme_bw(base_size = 10)
fig4 <- if (requireNamespace("patchwork", quietly = TRUE)) {
  patchwork::wrap_plots(pA, pB, widths = c(1.3, 1))
} else pA
ggsave("media/fig4-graph-workflow-arapat.png", fig4, width = 10, height = 6, dpi = 300, bg = "white")

sessionInfo()
sink()
