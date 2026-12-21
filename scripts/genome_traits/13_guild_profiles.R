### Step 13: define guilds at a chosen % of inter-genome trait variance explained, and plot their trait profiles.
### NEON version of microtrait::define_guilds() (github.com/ukaraoz/microtrait, R/traitanalysis_utils.R; the figure
### guildprofiles.png), on the final NEON trait matrix and the same distance/clustering as step 12.
###   input   trait_matrix.out_dir/genome_traits_final.tsv           final trait matrix (step 4), with GTDB phylum
###           trait_matrix.out_dir/genome_traits_count_columns.txt   which traits are gene counts (step 4)
###           trait_matrix.taxonomy_files (Table S5)                  Completeness and Total bases per MAG
###           variance_curve.out_dir/variance_curve_all.rds           step 12 distance + clustering of all MAGs (reused
###                                                                   when newer than the trait matrix and for the same
###                                                                   MAGs and traits; else recomputed)
###   parameters (config section guild_profiles:, overridden on the command line)
###           --variance V        % of variance the guilds must explain (fewest guilds reaching V%)       default 70
###           --completeness C    use MAGs with CheckM completeness >= C%                                  default 50
###           --min-guild-size N  guilds with >= N genomes are tested and plotted                          default 50
###           --trait-sd S        traits whose profile varies across guilds by sd > S are plotted          default 0.01
###   output  guild_profiles.out_dir/var<V>_compl<C>/
###           genome2guild.tsv        MAG -> guild (G1 = largest), guild size, completeness, GTDB lineage
###           guild_profiles.tsv      one row per guild: size, dominant phylum, and per trait the fraction of genomes
###                                   with it (0/1 traits) or the mean per Mb, min-max scaled across guilds (counts)
###           guild_profiles_count_means.tsv  unscaled mean per-Mb values of the count traits per guild
###           trait_tests.tsv         per trait: strategy, type, sd of the profile across guilds, test across the
###                                   plotted guilds (Kruskal-Wallis for counts, chi-square for 0/1), effect size
###                                   (eta2[H]; Cramer's V), p, BH-adjusted p
###           guild_profiles.pdf/png  heatmap: plotted guilds x variable traits
###           guild_sizes.pdf         guild size distribution
###           params.txt              parameters, number of guilds, % variance reached
### Method, as in step 12 / the Curto scripts: count traits per Mb of estimated genome size, 0/1 traits as logical, traits
### constant in the subset dropped, Wishart distance (microtrait::calc_mixeddist), hclust ward.D. The % variance of a
### k-guild cut is the PERMANOVA R2 (closed form); cuts of one tree are nested, so R2 grows with k and the fewest guilds
### reaching V% is found by bisection. Departures from define_guilds(): guilds are renamed G1..Gk by size; tests use
### BH-adjusted p-values for the stars; mingentime/ogt boxplots are replaced by the guilds' phylum composition and
### completeness (NEON matrix has no growth-rate/temperature predictions).
### Usage (Perlmutter, inside an allocation for completeness < 70; the full set needs ~4 min for the distance if the
### step 12 file cannot be reused):
###   Rscript 13_guild_profiles.R <config.yaml> [--variance 70] [--completeness 50] [--min-guild-size 50] [--trait-sd 0.01]
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R"))
suppressPackageStartupMessages({library(ggplot2); library(ComplexHeatmap); library(circlize); library(grid)})

# ---- parameters -------------------------------------------------------------------------------------------------------
args = commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript 13_guild_profiles.R <config.yaml> [--variance V] [--completeness C] ",
                           "[--min-guild-size N] [--trait-sd S]")
cfg = read_config(args[1]); t = cfg$trait_matrix; g = cfg$guild_profiles %||% list()
opt = function(flag, default) {
  i = match(flag, args)
  if (!is.na(i)) { if (i == length(args)) stop(flag, " needs a value"); return(as.numeric(args[i + 1])) }
  as.numeric(default)
}
known = c("--variance", "--completeness", "--min-guild-size", "--trait-sd")
bad = setdiff(grep("^--", args, value = TRUE), known); if (length(bad)) stop("unknown option(s): ", paste(bad, collapse = " "))
V = opt("--variance", g$variance_explained %||% 70)
C = opt("--completeness", g$completeness %||% 50)
min_size = opt("--min-guild-size", g$min_guild_size %||% 50)
sd_thr = opt("--trait-sd", g$trait_sd_threshold %||% 0.01)
stopifnot(V > 0, V < 100, C >= 0, C <= 100, min_size >= 1, sd_thr >= 0)
outdir = file.path(g$out_dir %||% file.path(t$out_dir, "guild_profiles"), sprintf("var%g_compl%g", V, C))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
message(sprintf("variance explained >= %g%%, completeness >= %g%%, guilds plotted: >= %g genomes, traits plotted: sd > %g",
                V, C, min_size, sd_thr))

# ---- trait data (same preparation as step 12) -----------------------------------------------------------------------
final = read_tsv_plain(file.path(t$out_dir, "genome_traits_final.tsv")) %>% dplyr::mutate(id = as.character(id))
traits = setdiff(readLines(t$final_columns_file), "")
count_traits = readLines(file.path(t$out_dir, "genome_traits_count_columns.txt"))
stopifnot(all(traits %in% colnames(final)), all(count_traits %in% traits))
# completeness and assembled size per genome: genome_info (info_file, id_col, completeness_col, size_col); default = the
# first taxonomy file with Table S5's column names (MAG ID, Completeness, Total bases)
gi = cfg$genome_info %||% list()
s5 = read.delim(gi$info_file %||% unlist(t$taxonomy_files)[1], check.names = FALSE, quote = "", colClasses = "character")
s5 = data.frame(id = s5[[gi$id_col %||% "MAG ID"]], completeness = as.numeric(s5[[gi$completeness_col %||% "Completeness"]]),
                total_bases = as.numeric(s5[[gi$size_col %||% "Total bases"]]))
d = final %>% dplyr::select(id, dplyr::all_of(traits)) %>% dplyr::inner_join(s5, by = "id")
stopifnot(nrow(d) == nrow(final), !anyNA(d$completeness), !anyNA(d$total_bases))
d = d %>% dplyr::mutate(est_size_mb = total_bases / (completeness / 100) / 1e6,
                        across(dplyr::all_of(count_traits), ~ as.double(.) / est_size_mb),
                        across(dplyr::all_of(setdiff(traits, count_traits)), ~ as.logical(as.numeric(.))))
sub = d %>% dplyr::filter(completeness >= C)
n = nrow(sub); if (n < 3) stop("only ", n, " MAGs with completeness >= ", C, "%")
keep = traits[sapply(traits, function(tr) length(unique(sub[[tr]])) > 1)]   # drop traits constant in this subset
message(n, " MAGs, ", length(keep), " of ", length(traits), " traits vary")

# ---- distance and clustering: reuse step 12's when it is for the same MAGs and traits ---------------------------------
rds = file.path(cfg$variance_curve$out_dir %||% "", "variance_curve_all.rds")
dist = NULL
final_file = file.path(t$out_dir, "genome_traits_final.tsv")
if (file.exists(rds) && file.mtime(rds) <= file.mtime(final_file)) {
  message("not reusing ", rds, ": older than the trait matrix (rerun step 12 to refresh it)")
} else if (file.exists(rds)) {
  r = readRDS(rds)
  if (setequal(labels(r$distance_matrix), sub$id) && identical(sort(r$traits_used), sort(keep))) {
    dist = r$distance_matrix; h = r$hclust; message("reusing distance and clustering from ", rds)
  }
  rm(r); invisible(gc())
}
if (is.null(dist)) {
  t0 = Sys.time()
  dist = microtrait::calc_mixeddist(sub %>% dplyr::select(id, dplyr::all_of(keep)), method = "wishart",
                                    binarytype = "logical", verbose = FALSE)
  h = hclust(dist, method = "ward.D")
  message(sprintf("distance + clustering computed (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
ids = labels(dist); if (is.null(ids)) ids = sub$id
stopifnot(length(ids) == n, setequal(ids, sub$id))

# ---- fewest guilds reaching V% (PERMANOVA R2 of the cut; nested cuts -> R2 grows with k) ------------------------------
d2 = as.matrix(dist)^2
partition_r2 = function(groups) {
  ss_total = sum(d2) / 2 / nrow(d2)
  ss_within = sum(sapply(split(seq_along(groups), groups), function(idx) sum(d2[idx, idx]) / 2 / length(idx)))
  1 - ss_within / ss_total
}
r2_at = function(k) partition_r2(cutree(h, k))
target = V / 100
lo = 2; hi = n - 1
if (r2_at(hi) < target) stop(sprintf("%g%% is not reached even with %d guilds", V, hi))
if (r2_at(lo) >= target) hi = lo
while (lo < hi) { mid = (lo + hi) %/% 2; if (r2_at(mid) >= target) hi = mid else lo = mid + 1 }
k = lo; r2 = r2_at(k)
message(sprintf("%d guilds explain %.2f%% of the variance (%d MAGs; guilds/MAGs = %.3f)", k, 100 * r2, n, k / n))
rm(d2); invisible(gc())

# ---- guilds, renamed G1..Gk by decreasing size ------------------------------------------------------------------------
cl = cutree(h, k)[ids]
sizes = sort(table(cl), decreasing = TRUE)
rename = setNames(paste0("G", seq_along(sizes)), names(sizes))
tax = final %>% dplyr::select(id, dplyr::any_of(c("classification", "domain", "phylum", "class", "order", "family",
                                                   "genus", "species")))
genome2guild = tibble(id = ids, guild = unname(rename[as.character(cl)])) %>%
  dplyr::add_count(guild, name = "guild_size") %>%
  dplyr::left_join(sub %>% dplyr::select(id, completeness, est_size_mb), by = "id") %>%
  dplyr::left_join(tax, by = "id") %>%
  dplyr::mutate(guild_num = as.integer(sub("^G", "", guild))) %>% dplyr::arrange(guild_num, id) %>% dplyr::select(-guild_num)
guild_levels = paste0("G", seq_len(k))
write_tsv_plain(genome2guild, file.path(outdir, "genome2guild.tsv"))

# ---- profiles: fraction of genomes with each 0/1 trait; mean per-Mb count, min-max scaled across guilds ---------------
gd = sub %>% dplyr::select(id, dplyr::all_of(keep)) %>%
  dplyr::inner_join(genome2guild %>% dplyr::select(id, guild), by = "id") %>%
  dplyr::mutate(guild = factor(guild, levels = guild_levels))
means = gd %>% dplyr::group_by(guild) %>% dplyr::summarise(across(dplyr::all_of(keep), ~ mean(as.numeric(.))), .groups = "drop")
kc = intersect(keep, count_traits); kb = setdiff(keep, count_traits)
scale01 = function(x) { r = range(x); if (diff(r) == 0) x * 0 else (x - r[1]) / diff(r) }
profiles = means %>% dplyr::mutate(across(dplyr::all_of(kc), scale01))
dominant = genome2guild %>% dplyr::count(guild, phylum) %>% dplyr::group_by(guild) %>%
  dplyr::mutate(frac = n / sum(n)) %>% dplyr::slice_max(frac, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
  dplyr::transmute(guild, dominant_phylum = sub("^p__", "", phylum), dominant_phylum_fraction = round(frac, 3))
guild_info = tibble(guild = guild_levels, guild_size = as.integer(sizes)) %>% dplyr::left_join(dominant, by = "guild")
write_tsv_plain(guild_info %>% dplyr::left_join(profiles %>% dplyr::mutate(guild = as.character(guild)), by = "guild"),
                file.path(outdir, "guild_profiles.tsv"))
write_tsv_plain(guild_info %>% dplyr::select(guild, guild_size) %>%
                  dplyr::left_join(means %>% dplyr::mutate(guild = as.character(guild)) %>% dplyr::select(guild, dplyr::all_of(kc)), by = "guild"),
                file.path(outdir, "guild_profiles_count_means.tsv"))

# ---- trait variability across guilds and tests across the plotted guilds -------------------------------------------
strategy = sub(":.*$", "", keep)
variability = sapply(keep, function(tr) sd(profiles[[tr]]))
sel = guild_info$guild[guild_info$guild_size >= min_size]
gs = gd %>% dplyr::filter(guild %in% sel) %>% dplyr::mutate(guild = droplevels(guild))
test_one = function(tr) {
  if (length(sel) < 2) return(c(NA, NA))
  x = gs[[tr]]
  if (length(unique(x)) < 2) return(c(NA, NA))
  if (tr %in% kc) {
    kt = kruskal.test(x ~ gs$guild); H = unname(kt$statistic); kk = nlevels(gs$guild); N = nrow(gs)
    c(kt$p.value, (H - kk + 1) / (N - kk))                                       # eta2[H]
  } else {
    tab = table(gs$guild, x); ct = suppressWarnings(chisq.test(tab))
    c(ct$p.value, sqrt(unname(ct$statistic) / (sum(tab) * (min(dim(tab)) - 1))))   # Cramer's V
  }
}
tst = t(sapply(keep, test_one))
tests = tibble(trait = keep, strategy = strategy, type = ifelse(keep %in% kc, "count", "binary"),
               sd_across_guilds = unname(variability),
               test = ifelse(keep %in% kc, "Kruskal-Wallis", "chi-square"),
               effect_size_measure = ifelse(keep %in% kc, "eta2[H]", "Cramer's V"),
               effect_size = tst[, 2], p = tst[, 1]) %>%
  dplyr::mutate(p_BH = p.adjust(p, "BH"), plotted = sd_across_guilds > sd_thr)
write_tsv_plain(tests, file.path(outdir, "trait_tests.tsv"))

# ---- guild size distribution ------------------------------------------------------------------------------------------
p_size = ggplot(guild_info, aes(x = guild_size)) + geom_histogram(bins = 40, fill = "grey40", color = "white") +
  scale_x_log10() + geom_vline(xintercept = min_size, linetype = "dashed", color = "grey20") +
  labs(x = "guild size (number of genomes, log scale)", y = "number of guilds",
       title = sprintf("%d guilds explain %.1f%% of trait variance; %d MAGs with completeness >= %g%%", k, 100 * r2, n, C),
       subtitle = sprintf("%d guilds with >= %g genomes (dashed line) hold %d MAGs (%.0f%%)", length(sel), min_size,
                          sum(guild_info$guild_size[guild_info$guild_size >= min_size]),
                          100 * sum(guild_info$guild_size[guild_info$guild_size >= min_size]) / n)) +
  theme_bw()
ggsave(file.path(outdir, "guild_sizes.pdf"), p_size, width = 8, height = 5)

# ---- heatmap: plotted guilds x variable traits -------------------------------------------------------------------------
plot_traits = keep[variability > sd_thr]
plot_traits = plot_traits[order(match(sub(":.*$", "", plot_traits), c("Resource Acquisition", "Resource Use", "Stress Tolerance")),
                                match(plot_traits, traits))]   # by strategy, then the final matrix's order
if (length(sel) >= 1 && length(plot_traits) >= 1) {
  mat = profiles %>% dplyr::filter(guild %in% sel) %>% dplyr::mutate(guild = as.character(guild)) %>%
    tibble::column_to_rownames("guild") %>% as.matrix()
  mat = mat[sel, plot_traits, drop = FALSE]
  gi = guild_info %>% dplyr::filter(guild %in% sel)
  row_labels = sprintf("%s (%d; %s %.0f%%)", gi$guild, gi$guild_size, gi$dominant_phylum, 100 * gi$dominant_phylum_fraction)
  col_labels = sub("^(Resource Acquisition|Resource Use|Stress Tolerance):", "", plot_traits)
  col_labels = ifelse(plot_traits %in% kc, paste0(col_labels, " [count]"), col_labels)

  # phylum composition of each plotted guild: the 9 most common phyla across the plotted guilds, the rest as Other
  ph = genome2guild %>% dplyr::filter(guild %in% sel) %>% dplyr::mutate(phylum = sub("^p__", "", phylum))
  top_ph = ph %>% dplyr::count(phylum, sort = TRUE) %>% dplyr::slice_head(n = 9) %>% dplyr::pull(phylum)
  comp = ph %>% dplyr::mutate(phylum = ifelse(phylum %in% top_ph, phylum, "Other")) %>%
    dplyr::count(guild, phylum) %>% tidyr::pivot_wider(names_from = phylum, values_from = n, values_fill = 0) %>%
    tibble::column_to_rownames("guild") %>% as.matrix()
  comp = comp[sel, intersect(c(top_ph, "Other"), colnames(comp)), drop = FALSE]
  comp = comp / rowSums(comp)
  ph_cols = setNames(c("#4E79A7", "#F28E2B", "#59A14F", "#E15759", "#76B7B2", "#EDC948", "#B07AA1", "#FF9DA7",
                       "#9C755F", "#BAB0AC")[seq_len(ncol(comp))], colnames(comp))
  ph_cols["Other"] = "#BAB0AC"
  compl = lapply(sel, function(x) genome2guild$completeness[genome2guild$guild == x])

  tp = tests[match(plot_traits, tests$trait), ]
  stars = ifelse(is.na(tp$p_BH), "n.t.", ifelse(tp$p_BH < 0.001, "***", ifelse(tp$p_BH < 0.01, "**",
                 ifelse(tp$p_BH < 0.05, "*", "n.s."))))
  top = HeatmapAnnotation(
    `variability (sd)` = anno_barplot(tp$sd_across_guilds, gp = gpar(fill = "#1F4E79", col = NA), height = unit(2, "cm")),
    `BH p` = stars,
    col = list(`BH p` = c("***" = "#67000D", "**" = "#EF3B2C", "*" = "#FCBBA1", "n.s." = "grey85", "n.t." = "white")),
    annotation_name_side = "left", gap = unit(1, "mm"))
  bottom = HeatmapAnnotation(strategy = sub(":.*$", "", plot_traits),
    col = list(strategy = c("Resource Acquisition" = "#C0392B", "Resource Use" = "#27AE60", "Stress Tolerance" = "#2E86C1")),
    annotation_name_side = "left")
  right = rowAnnotation(
    phylum = anno_barplot(comp, gp = gpar(fill = ph_cols[colnames(comp)], col = NA), bar_width = 0.9,
                          width = unit(4, "cm"), axis_param = list(at = c(0, 0.5, 1))),
    `completeness (%)` = anno_boxplot(compl, width = unit(3, "cm"), outline = FALSE, gp = gpar(fill = "grey80")),
    gap = unit(2, "mm"))
  ht = Heatmap(mat, name = "profile", col = colorRamp2(c(0, 1), c("white", "#CB181D")),
               cluster_rows = FALSE, cluster_columns = FALSE, row_labels = row_labels, column_labels = col_labels,
               row_names_side = "left", row_names_gp = gpar(fontsize = 9), column_names_gp = gpar(fontsize = 7),
               column_names_max_height = unit(12, "cm"), rect_gp = gpar(col = "grey90", lwd = 0.3),
               top_annotation = top, bottom_annotation = bottom, right_annotation = right,
               heatmap_legend_param = list(title = "fraction of genomes\n(counts: scaled mean)", at = c(0, 0.5, 1)),
               column_title = sprintf("%d guilds explain %.1f%% of trait variance (%d MAGs, completeness >= %g%%); %d guilds with >= %g genomes, %d traits with sd > %g",
                                      k, 100 * r2, n, C, length(sel), min_size, length(plot_traits), sd_thr),
               column_title_gp = gpar(fontsize = 11))
  lgd = Legend(labels = names(ph_cols), legend_gp = gpar(fill = ph_cols), title = "phylum")
  w = 8 + 0.14 * length(plot_traits); hgt = 11 + 0.3 * length(sel)
  draw_it = function() draw(ht, annotation_legend_list = list(lgd), merge_legend = TRUE,
                            padding = unit(c(2, 25, 2, 2), "mm"))   # bottom, left, top, right
  pdf(file.path(outdir, "guild_profiles.pdf"), width = w, height = hgt); draw_it(); invisible(dev.off())
  png(file.path(outdir, "guild_profiles.png"), width = w, height = hgt, units = "in", res = 150); draw_it(); invisible(dev.off())
} else message("nothing to plot: ", length(sel), " guilds with >= ", min_size, " genomes, ", length(plot_traits), " variable traits")

writeLines(c(sprintf("variance_explained_target\t%g", V), sprintf("completeness_min\t%g", C),
             sprintf("min_guild_size\t%g", min_size), sprintf("trait_sd_threshold\t%g", sd_thr),
             sprintf("n_mags\t%d", n), sprintf("n_traits_used\t%d", length(keep)), sprintf("n_guilds\t%d", k),
             sprintf("variance_explained\t%.4f", 100 * r2), sprintf("n_guilds_plotted\t%d", length(sel)),
             sprintf("n_mags_in_plotted_guilds\t%d", sum(guild_info$guild_size[guild_info$guild_size >= min_size])),
             sprintf("n_traits_plotted\t%d", length(plot_traits)),
             sprintf("trait_matrix\t%s", file.path(t$out_dir, "genome_traits_final.tsv")),
             sprintf("date\t%s", format(Sys.time(), "%Y-%m-%d %H:%M"))), file.path(outdir, "params.txt"))
message("done: ", outdir)
