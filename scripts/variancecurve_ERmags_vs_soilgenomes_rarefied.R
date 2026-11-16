#########
### Size-matched variance curves: East River MAGs vs soil isolate genomes (microTRAIT paper).
### Adapted from Curto_microdiversity_microtrait_paper/soilgenomes_rarefied_bycompleteness.R.
### Same traits / normalization / distance / clustering as variancecurve_ERmags_vs_soilgenomes.R.
###
### For each CheckM completeness cutoff the two genome sets are compared at the same size:
###   - cutoff set smaller than the soil pool (>= 85%: 2004, >= 95%: 629):
###       draw that many soil isolate genomes, n_reps times  (as in the Curto script)
###   - cutoff set larger than the soil pool (>= 50%: 6216 > 3556):
###       draw 3556 East River MAGs, n_reps times, and compare to the full soil set
### Each draw: Wishart distance recomputed, ward.D, exact PERMANOVA R2 for every k.
### Usage: Rscript variancecurve_ERmags_vs_soilgenomes_rarefied.R [n_reps]   (default 100)
#########
suppressPackageStartupMessages({
  library(dplyr)
  library(microtrait)
  library(ggplot2)
  library(patchwork)
})
args = commandArgs(trailingOnly = TRUE)
n_reps = if (length(args) >= 1) as.integer(args[1]) else 100
n_cores = 8
set.seed(20261113)

base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(base, "data")
out_dir = file.path(base, "results/variancecurves_ERmags_vs_soilgenomes", paste0("rarefied_", n_reps, "reps"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
curto = "/Users/ukaraoz/Work/Curto_microdiversity_microtrait_paper"
completeness_cutoffs = c(50, 85, 95)

########################
# 1. trait matrices
########################
traits_g3 = as.character(microtrait::traits_listbygranularity[[3]]$`microtrait_trait-name`)
types_g3 = as.character(microtrait::traits_listbygranularity[[3]]$`microtrait_trait-type`)
count_traits = traits_g3[types_g3 == "count"]
binary_traits = traits_g3[types_g3 == "binary"]

# East River: 6,216 dRep winners, count traits per Mb of estimated size (length / completeness)
wdb_ids = sub("\\.fa$", "", read.csv(file.path(data_dir, "drep_data_tables/Wdb.csv"))$genome)
genome_info = read.csv(file.path(data_dir, "drep_data_tables/genomeInfo.csv"), check.names = FALSE) %>%
  dplyr::mutate(id = sub("\\.fa$", "", genome)) %>%
  dplyr::filter(id %in% wdb_ids) %>%
  dplyr::mutate(estimated_size = length / (completeness / 100))
ER = read.table(file.path(data_dir, "microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity3.txt"),
                header = TRUE, sep = "\t", check.names = FALSE, quote = "", comment.char = "") %>%
  tibble::as_tibble() %>%
  dplyr::select(id, dplyr::all_of(traits_g3)) %>%
  dplyr::inner_join(genome_info %>% dplyr::select(id, completeness, estimated_size), by = "id") %>%
  dplyr::mutate(across(dplyr::all_of(count_traits), ~ as.numeric(.x) / estimated_size * 1e6),
                across(dplyr::all_of(binary_traits), as.logical))
stopifnot(nrow(ER) == length(wdb_ids))

# soil isolates: as in Curto soilgenomes_variance_curve.R (microtrait paper guilds.R)
genomeset_results = readRDS(file.path(curto, "data/microtrait_paper/environmentalgenomes.microtraitresults.rds"))
genome_metadata = readRDS(file.path(curto, "data/microtrait_paper/environmentalgenomes.metadata.rds"))
soil_ids = genome_metadata %>%
  dplyr::filter(`Ecosystem Category` %in% c("Terrestrial", "Plants")) %>%
  dplyr::filter(`Ecosystem Type` %in% c("Soil", "Rhizoplane", "Rhizosphere", "Roots")) %>%
  dplyr::filter(!is.na(`Estimated Size`)) %>%
  dplyr::transmute(id = as.character(`IMG Taxon ID`), `Estimated Size`)
traits_soil = setdiff(traits_g3, "Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation")
soil = lapply(genomeset_results[paste0("trait_matrixatgranularity", 1:3)],
              function(m) m %>% dplyr::inner_join(soil_ids, by = "id")) %>%
  microtrait::trait.normalize(normby = "Estimated Size") %>%
  microtrait::convert_traitdatatype(binarytype = "logical") %>%
  .[["trait_matrixatgranularity3"]] %>%
  dplyr::select(id, dplyr::all_of(traits_soil))
rm(genomeset_results); invisible(gc())
n_soil = nrow(soil)
message("East River MAGs: ", nrow(ER), "; soil isolate genomes: ", n_soil)

########################
# 2. variance curve for one genome set
########################
variance_curve = function(m, traits) {
  traits = traits[sapply(m[traits], function(v) length(unique(v)) > 1)]   # constant numeric columns break Wishart
  d = microtrait::calc_mixeddist(m %>% dplyr::select(id, dplyr::all_of(traits)),
                                 method = "wishart", binarytype = "logical", verbose = FALSE)
  h = hclust(d, method = "ward.D")
  D2 = as.matrix(d)^2; rm(d)
  n = nrow(D2); ss_total = sum(D2) / 2 / n
  members = vector("list", n - 1); within = numeric(n - 1); ss_within = numeric(n)
  gm = function(x) if(x < 0) -x else members[[x]]
  gw = function(x) if(x < 0) 0 else within[x]
  for(i in seq_len(n - 1)) {
    a = h$merge[i, 1]; b = h$merge[i, 2]; ma = gm(a); mb = gm(b)
    within[i] = gw(a) + gw(b) + sum(D2[ma, mb])
    members[[i]] = c(ma, mb)
    ss_within[n - i] = ss_within[n - i + 1] - gw(a) / length(ma) - gw(b) / length(mb) + within[i] / (length(ma) + length(mb))
    if(a > 0) members[a] = list(NULL)
    if(b > 0) members[b] = list(NULL)
  }
  data.frame(`number of guilds` = 2:n, `percent variance` = 100 * (1 - ss_within[2:n] / ss_total), check.names = FALSE)
}

rarefy = function(pool, traits, n_sample) {
  sample_ids = lapply(seq_len(n_reps), function(r) sample(pool$id, n_sample))
  curves = parallel::mclapply(seq_len(n_reps), function(r) {
    variance_curve(pool %>% dplyr::filter(id %in% sample_ids[[r]]), traits) %>% dplyr::mutate(replicate = r)
  }, mc.cores = n_cores)
  failed = sapply(curves, inherits, "try-error")
  if(any(failed)) stop(sum(failed), " replicates failed: ", as.character(curves[[which(failed)[1]]]))
  curves = dplyr::bind_rows(curves)
  list(sample_ids = sample_ids, curves = curves,
       summary = curves %>% dplyr::group_by(`number of guilds`) %>%
         dplyr::summarise(mean = mean(`percent variance`), sd = sd(`percent variance`),
                          q025 = quantile(`percent variance`, 0.025), q975 = quantile(`percent variance`, 0.975),
                          .groups = "drop"))
}

########################
# 3. size-matched comparisons
########################
ER_full = readRDS(file.path(base, "results/variancecurves_ERmags_vs_soilgenomes/ERmags_variancecurves_bycompleteness.rds"))
soil_full = readRDS(file.path(curto, "results/soilgenomes_variancecurve_wardD.rds"))$variance   # k = 2, 4, ..., 3556

results = list()
for(cutoff in completeness_cutoffs) {
  ER_cut = ER %>% dplyr::filter(completeness >= cutoff)
  n_ER = nrow(ER_cut)
  t0 = Sys.time()
  if(n_ER <= n_soil) {
    message(sprintf(">= %d%%: %d East River MAGs vs %d x %d soil isolate draws", cutoff, n_ER, n_reps, n_ER))
    r = rarefy(soil, traits_soil, n_ER)
    ER_curve = ER_full %>% dplyr::filter(threshold == cutoff) %>% dplyr::select(`number of guilds`, `percent variance`)
    results[[paste0("completeness_", cutoff)]] = list(
      threshold = cutoff, n_matched = n_ER, n_ER = n_ER, rarefied = "soil", rarefied_result = r,
      ER = ER_curve %>% dplyr::transmute(`number of guilds`, mean = `percent variance`, q025 = NA_real_, q975 = NA_real_),
      soil = r$summary %>% dplyr::select(`number of guilds`, mean, q025, q975))
  } else {
    message(sprintf(">= %d%%: %d x %d East River MAG draws (of %d) vs all %d soil isolates", cutoff, n_reps, n_soil, n_ER, n_soil))
    r = rarefy(ER_cut, traits_g3, n_soil)
    results[[paste0("completeness_", cutoff)]] = list(
      threshold = cutoff, n_matched = n_soil, n_ER = n_ER, rarefied = "East River", rarefied_result = r,
      ER = r$summary %>% dplyr::select(`number of guilds`, mean, q025, q975),
      soil = soil_full %>% dplyr::transmute(`number of guilds`, mean = `percent variance`, q025 = NA_real_, q975 = NA_real_))
  }
  message("  done in ", format(round(Sys.time() - t0, 1)))
  saveRDS(c(results, list(n_reps = n_reps)), file.path(out_dir, "variancecurves_ERmags_vs_soilgenomes_rarefied.rds"))
}

########################
# 4. key numbers (mean curves)
########################
first_k = function(df, t) min(df$`number of guilds`[df$mean >= t])
key_numbers = dplyr::bind_rows(lapply(results, function(x) {
  dplyr::bind_rows(
    tibble::tibble(threshold = x$threshold, n_matched = x$n_matched, set = "East River MAGs",
                   rarefied = x$rarefied == "East River"),
    tibble::tibble(threshold = x$threshold, n_matched = x$n_matched, set = "soil isolates (IMG)",
                   rarefied = x$rarefied == "soil")) %>%
    dplyr::mutate(guilds_60 = c(first_k(x$ER, 60), first_k(x$soil, 60)),
                  guilds_70 = c(first_k(x$ER, 70), first_k(x$soil, 70)),
                  guilds_90 = c(first_k(x$ER, 90), first_k(x$soil, 90)),
                  frac_70 = round(guilds_70 / n_matched, 3))
}))
write.table(key_numbers, file.path(out_dir, "variancecurves_rarefied_keynumbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(key_numbers)

########################
# 5. figure (styled as the Curto rarefied figure)
#    color = completeness cutoff; solid = East River MAGs, dashed = soil isolates;
#    band = 2.5-97.5% across draws for whichever set was subsampled
########################
cutoff_labels = setNames(sapply(results, function(x)
  if(x$rarefied == "soil") sprintf(">= %d%% (n = %d)", x$threshold, x$n_matched)
  else sprintf(">= %d%% (n = %d of %d)", x$threshold, x$n_matched, x$n_ER)),
  sapply(results, `[[`, "threshold"))
cutoff_colors = setNames(c("#FC8D59", "#D7301F", "#7F0000"), cutoff_labels)
set_labels = c("East River MAGs", "soil isolates (IMG)")
plot_data = dplyr::bind_rows(lapply(results, function(x) dplyr::bind_rows(
  x$ER %>% dplyr::mutate(set = set_labels[1]),
  x$soil %>% dplyr::mutate(set = set_labels[2])) %>%
  dplyr::mutate(threshold = x$threshold))) %>%
  dplyr::mutate(cutoff = factor(cutoff_labels[as.character(threshold)], levels = cutoff_labels),
                set = factor(set, levels = set_labels))
band_data = plot_data %>% dplyr::filter(!is.na(q025))

plot_font = "Helvetica"
theme_set(theme_bw(base_family = plot_font))
rarefied_plot = function(log_x = FALSE) {
  p = ggplot() +
    geom_ribbon(data = band_data, aes(x = `number of guilds`, ymin = q025, ymax = q975, fill = cutoff,
                                      group = interaction(cutoff, set)), alpha = 0.25, show.legend = FALSE) +
    geom_line(data = plot_data, aes(x = `number of guilds`, y = mean, color = cutoff, linetype = set,
                                    group = interaction(cutoff, set)), linewidth = 1) +
    geom_hline(yintercept = c(60, 70, 90), color = "grey50", linewidth = 0.3, linetype = "dashed") +
    scale_y_continuous(breaks = seq(0, 100, by = 10)) +
    scale_color_manual(name = "MAG completeness\n(genomes per set)", values = cutoff_colors) +
    scale_fill_manual(values = cutoff_colors) +
    scale_linetype_manual(name = paste0("Genome set\n(band: 95% interval, ", n_reps, " draws)"),
                          values = setNames(c("solid", "dashed"), set_labels)) +
    guides(color = guide_legend(ncol = 1, order = 1, override.aes = list(linewidth = 1.1)),
           linetype = guide_legend(ncol = 1, order = 2, override.aes = list(linewidth = 1.1))) +
    ylab("% explained variance")
  if(log_x) p + scale_x_log10() + xlab("number of guilds (log scale)")
  else p + scale_x_continuous(breaks = seq(0, 4000, by = 500)) + xlab("number of guilds")
}
p_main = rarefied_plot() +
  theme(legend.position = "inside", legend.position.inside = c(0.99, 0.02), legend.justification.inside = c(1, 0),
        legend.box.background = element_rect(fill = "grey92", color = NA),
        legend.background = element_rect(fill = NA, color = NA),
        legend.key = element_rect(fill = NA, color = NA),
        legend.key.width = unit(1.1, "cm"), legend.key.height = unit(0.45, "cm"),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 10, lineheight = 0.85),
        axis.title = element_text(face = "bold", size = 14),
        axis.text = element_text(face = "bold", size = 11))
p_inset = rarefied_plot(log_x = TRUE) +
  theme(legend.position = "none", axis.title = element_text(size = 9), axis.text = element_text(size = 8),
        plot.background = element_rect(fill = "white", color = "grey30", linewidth = 1))
p_rarefied = p_main + patchwork::inset_element(p_inset, left = 0.27, bottom = 0.06, right = 0.69, top = 0.52)
ggsave(file.path(out_dir, "variancecurves_ERmags_vs_soilgenomes_rarefied.png"), p_rarefied, width = 8.5, height = 6, dpi = 300)
ggsave(file.path(out_dir, "variancecurves_ERmags_vs_soilgenomes_rarefied.pdf"), p_rarefied, width = 8.5, height = 6, device = cairo_pdf)
message("outputs in ", out_dir)
