### Step 12: inter-genome trait variance vs number of guilds ("variance curve"), following the Curtobacterium
### microTRAIT analyses (/Users/ukaraoz/Work/Curto_microdiversity_microtrait_paper: soilgenomes_variance_curve.R,
### LRmags_completeness_variance_curves.R, compare_variance_curves.R).
###   input   trait_matrix.out_dir/genome_traits_final.tsv          final NEON trait matrix (step 4)
###           trait_matrix.out_dir/genome_traits_count_columns.txt  which final traits are gene counts (step 4)
###           trait_matrix.taxonomy_files (Table S5)                 Completeness and Total bases per MAG
###   output  variance_curve.out_dir/variance_curves.tsv            % variance explained per number of guilds, per subset
###           variance_curve.out_dir/variance_curve_thresholds.tsv  guilds needed for 60/70/90% per subset
###           variance_curve.out_dir/variance_curve_all.rds         all-MAG distance, hclust, curve, adonis2 check
###           variance_curve.out_dir/variance_curves.{pdf,png}      curves (linear, log, fraction of genomes)
### Method, as in the Curto scripts: count traits normalized per Mb of estimated full genome size
### (Total bases / (Completeness/100)); 0/1 traits as logical; traits constant within a subset dropped (a constant
### count trait has zero variance in the Wishart scaling); Wishart distance for mixed data (microtrait::calc_mixeddist);
### hclust ward.D; for each number of guilds k = 2..N-1, % variance = PERMANOVA R2 of the k-guild partition, in closed
### form (SS_total = sum(d^2)/N, SS_within = sum_g sum(d_g^2)/n_g over pairs), checked against vegan::adonis2.
### Subsets: CheckM completeness >= variance_curve.completeness_thresholds (distance recomputed per subset).
### Usage (Perlmutter, inside an allocation): Rscript 12_variance_curve.R <config.yaml>
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R"))
suppressPackageStartupMessages(library(ggplot2))
cfg = config_arg(); t = cfg$trait_matrix; v = cfg$variance_curve
outdir = v$out_dir; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
ncores = as.integer(v$cores %||% max(1, floor(parallel::detectCores() * 0.8)))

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
message(nrow(d), " MAGs, ", length(traits), " traits (", length(count_traits), " count, per Mb of estimated genome size)")

partition_r2 = function(d2, groups) {   # PERMANOVA R2 of a partition (adonis2's R2)
  ss_total = sum(d2) / 2 / nrow(d2)
  ss_within = sum(sapply(split(seq_along(groups), groups), function(idx) sum(d2[idx, idx]) / 2 / length(idx)))
  1 - ss_within / ss_total
}

curve_for = function(sub) {
  keep = traits[sapply(traits, function(tr) length(unique(sub[[tr]])) > 1)]   # drop traits constant in this subset
  m = sub %>% dplyr::select(id, dplyr::all_of(keep))
  dist = microtrait::calc_mixeddist(m, method = "wishart", binarytype = "logical", verbose = FALSE)
  h = hclust(dist, method = "ward.D")
  d2 = as.matrix(dist)^2
  ks = seq(2, nrow(m) - 1)
  r2 = unlist(parallel::mclapply(ks, function(k) partition_r2(d2, cutree(h, k)), mc.cores = ncores))
  list(dist = dist, hclust = h, traits_used = keep,
       curve = data.frame(`number of guilds` = ks, `percent variance` = r2 * 100, check.names = FALSE))
}

thresholds = unlist(v$completeness_thresholds)
curves = list(); thr_tab = list()
for (th in thresholds) {
  sub = d %>% dplyr::filter(completeness >= th)
  t0 = Sys.time()
  res = curve_for(sub)
  n = nrow(sub)
  cv = res$curve %>% dplyr::mutate(threshold = th, `number of MAGs` = n, `fraction of genomes` = `number of guilds` / n)
  curves[[as.character(th)]] = cv
  need = function(p) min(cv$`number of guilds`[cv$`percent variance` >= p])   # fewest guilds reaching p%
  thr_tab[[as.character(th)]] = data.frame(threshold = th, `number of MAGs` = n, `traits used` = length(res$traits_used),
    guilds_60 = need(60), fraction_60 = need(60) / n, guilds_70 = need(70), fraction_70 = need(70) / n,
    guilds_90 = need(90), fraction_90 = need(90) / n, check.names = FALSE)
  message(sprintf("completeness >= %g%%: %d MAGs, %d traits used, %.1f min", th, n, length(res$traits_used),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (th == min(thresholds)) {   # the full set: keep distance and clustering; check the closed form against adonis2
    chk = data.frame(k = c(2, 10, 100, 1000)) %>% dplyr::filter(k < n) %>%
      dplyr::mutate(r2_closed = sapply(k, function(x) partition_r2(as.matrix(res$dist)^2, cutree(res$hclust, x))),
                    r2_adonis2 = sapply(k, function(x) vegan::adonis2(res$dist ~ guild, permutations = 1,
                                          data = data.frame(guild = factor(cutree(res$hclust, x))))$R2[1]))
    print(chk)
    saveRDS(list(distance_matrix = res$dist, hclust = res$hclust, traits_used = res$traits_used, variance = res$curve,
                 check_adonis2 = chk), file.path(outdir, "variance_curve_all.rds"))
  }
}
curves = dplyr::bind_rows(curves) %>%
  dplyr::mutate(subset = paste0(cfg$set_label %||% "MAGs", ", completeness >= ", threshold, "% (n = ", `number of MAGs`, ")"))
thr_tab = dplyr::bind_rows(thr_tab)
write_tsv_plain(curves, file.path(outdir, "variance_curves.tsv"))
write_tsv_plain(thr_tab, file.path(outdir, "variance_curve_thresholds.tsv"))
print(thr_tab)

curves$subset = factor(curves$subset, levels = unique(curves$subset))
base = ggplot(curves, aes(y = `percent variance`, color = subset)) +
  geom_hline(yintercept = c(60, 70, 90), color = "grey50", linewidth = 0.3, linetype = "dashed") +
  scale_y_continuous(breaks = seq(0, 100, 10)) + scale_color_viridis_d(name = NULL, end = 0.85) +
  ylab("% explained variance") + theme_bw() + theme(legend.position = "bottom", legend.direction = "vertical")
plots = list(base + geom_line(aes(x = `number of guilds`)) + xlab("number of guilds"),
             base + geom_line(aes(x = `number of guilds`)) + scale_x_log10() + xlab("number of guilds (log scale)"),
             base + geom_line(aes(x = `fraction of genomes`)) + xlab("number of guilds / number of MAGs"))
pdf(file.path(outdir, "variance_curves.pdf"), width = 18, height = 6.5)
gridExtra_ok = requireNamespace("gridExtra", quietly = TRUE)
if (gridExtra_ok) gridExtra::grid.arrange(grobs = plots, ncol = 3) else for (p in plots) print(p)
dev.off()
ggsave(file.path(outdir, "variance_curves.png"), plots[[1]], width = 7, height = 6.5, dpi = 150)
message("done: ", outdir)
