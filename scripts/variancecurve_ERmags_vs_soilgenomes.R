#########
### Inter-genome trait variance curves: East River dereplicated MAGs vs the soil isolate
### genomes of the microTRAIT paper. Mirrors
###   Curto_microdiversity_microtrait_paper/compare_variance_curves.R
###   (results/variancecurves_LRmags_vs_soilgenomes.png)
### so the curves are directly comparable:
###   - traits: the 189 microtrait granularity-3 traits only (no custom traits / recomputed
###     definitions from prepare_analysis_inputs_traits.R), raw microtrait calls
###   - count traits per Mb of estimated full genome size = genome length / (completeness/100)
###   - Wishart distance (microtrait::calc_mixeddist), ward.D clustering
###   - % variance = PERMANOVA R2 (closed form, checked against vegan::adonis2)
### MAG curves at CheckM completeness >= 50 (all), 85, 95%, distance recomputed per subset.
### The soil isolate curve (3556 IMG genomes, ward.D) is read from the Curto project.
#########
suppressPackageStartupMessages({
  library(dplyr)
  library(microtrait)
  library(ggplot2)
  library(patchwork)
})

base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(base, "data")
out_dir = file.path(base, "results/variancecurves_ERmags_vs_soilgenomes")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
curto_results = "/Users/ukaraoz/Work/Curto_microdiversity_microtrait_paper/results"

completeness_cutoffs = c(50, 85, 95)

########################
# 1. inputs
########################
# genome set: the 6,216 dRep winners (= genomes in bins2traits_final_wcoverage.txt)
wdb = read.csv(file.path(data_dir, "drep_data_tables/Wdb.csv"), check.names = FALSE) %>%
  dplyr::mutate(id = sub("\\.fa$", "", genome))
# CheckM (lineage_wf, run inside dRep) completeness / length for the 10,026 comp50cont10 genomes
genome_info = read.csv(file.path(data_dir, "drep_data_tables/genomeInfo.csv"), check.names = FALSE) %>%
  dplyr::mutate(id = sub("\\.fa$", "", genome)) %>%
  dplyr::filter(id %in% wdb$id) %>%
  dplyr::mutate(estimated_size = length / (completeness / 100)) %>%
  dplyr::select(id, completeness, contamination, length, estimated_size)
stopifnot(nrow(genome_info) == nrow(wdb))

traits_g3 = as.character(microtrait::traits_listbygranularity[[3]]$`microtrait_trait-name`)
types_g3 = as.character(microtrait::traits_listbygranularity[[3]]$`microtrait_trait-type`)
count_traits = traits_g3[types_g3 == "count"]
binary_traits = traits_g3[types_g3 == "binary"]

mt3 = read.table(file.path(data_dir, "microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity3.txt"),
                 header = TRUE, sep = "\t", check.names = FALSE, quote = "", comment.char = "") %>%
  tibble::as_tibble() %>%
  dplyr::select(id, dplyr::all_of(traits_g3)) %>%
  dplyr::inner_join(genome_info, by = "id")
stopifnot(nrow(mt3) == nrow(wdb))

# count traits per Mb of estimated genome size (as microtrait::trait.normalize(normby = "estimated_size"))
mt3_norm = mt3 %>%
  dplyr::mutate(across(dplyr::all_of(count_traits), ~ as.numeric(.x) / estimated_size * 1e6),
                across(dplyr::all_of(binary_traits), as.logical))

########################
# 2. variance curve for a genome subset
########################
# exact PERMANOVA R2 for every k = 1..n in one pass up a monotone (ward.D) tree
variance_curve_allk = function(d, h) {
  D2 = as.matrix(d)^2
  n = nrow(D2)
  ss_total = sum(D2) / 2 / n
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
  data.frame(`number of guilds` = 1:n, `percent variance` = 100 * (1 - ss_within / ss_total), check.names = FALSE)
}

curve_for_subset = function(cutoff) {
  subset = mt3_norm %>% dplyr::filter(completeness >= cutoff)
  traits = traits_g3[sapply(subset[traits_g3], function(v) length(unique(v)) > 1)]   # constant numeric columns break Wishart
  message(sprintf("completeness >= %d%%: %d genomes, %d variable traits", cutoff, nrow(subset), length(traits)))
  d = microtrait::calc_mixeddist(subset %>% dplyr::select(id, dplyr::all_of(traits)),
                                 method = "wishart", binarytype = "logical", verbose = FALSE)
  h = hclust(d, method = "ward.D")
  v = variance_curve_allk(d, h)
  # spot check against adonis2
  k_check = min(50, nrow(subset) - 1)
  r2 = vegan::adonis2(d ~ guild, data = data.frame(guild = factor(cutree(h, k_check))), permutations = 0)$R2[1] * 100
  stopifnot(abs(r2 - v$`percent variance`[k_check]) < 1e-6)
  v %>% dplyr::filter(`number of guilds` >= 2) %>%
    dplyr::mutate(threshold = cutoff, `number of MAGs` = nrow(subset), `number of traits` = length(traits))
}
ER_curves = dplyr::bind_rows(lapply(completeness_cutoffs, curve_for_subset))
saveRDS(ER_curves, file.path(out_dir, "ERmags_variancecurves_bycompleteness.rds"))

########################
# 3. combine with the soil isolate curve and plot (styling as in the Curto figure)
########################
soil_variance = readRDS(file.path(curto_results, "soilgenomes_variancecurve_wardD.rds"))$variance
soil_n = max(soil_variance$`number of guilds`)

variance_curves = dplyr::bind_rows(
  ER_curves %>%
    dplyr::transmute(`number of guilds`, `percent variance`,
                     dataset = paste0("East River MAGs\ncompleteness >= ", threshold, "%\n(n = ", `number of MAGs`, ")"),
                     `fraction of genomes` = `number of guilds` / `number of MAGs`),
  soil_variance %>%
    dplyr::mutate(dataset = paste0("soil isolate genomes (IMG)\n(n = ", soil_n, ")"),
                  `fraction of genomes` = `number of guilds` / soil_n)) %>%
  dplyr::mutate(dataset = factor(dataset, levels = unique(dataset)))
saveRDS(variance_curves, file.path(out_dir, "variancecurves_ERmags_vs_soilgenomes.rds"))

# guilds needed for 60/70/90%
key_numbers = variance_curves %>%
  dplyr::group_by(dataset) %>%
  dplyr::summarise(n_genomes = round(max(`number of guilds` / `fraction of genomes`)),
                   guilds_60 = min(`number of guilds`[`percent variance` >= 60]),
                   guilds_70 = min(`number of guilds`[`percent variance` >= 70]),
                   guilds_90 = min(`number of guilds`[`percent variance` >= 90]),
                   .groups = "drop") %>%
  dplyr::mutate(dataset = gsub("\n", " ", dataset), frac_70 = round(guilds_70 / n_genomes, 3))
write.table(key_numbers, file.path(out_dir, "variancecurves_keynumbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(key_numbers)

dataset_colors = setNames(c("#FC8D59", "#D7301F", "#7F0000", "black"), levels(variance_curves$dataset))
dataset_linetypes = setNames(c("solid", "solid", "solid", "dashed"), levels(variance_curves$dataset))
plot_font = "Helvetica"
base_theme = theme_bw(base_family = plot_font)
legend_guides = guides(color = guide_legend(ncol = 1, override.aes = list(linewidth = 0.9)),
                       linetype = guide_legend(ncol = 1))
legend_theme = theme(legend.key.width = unit(1.6, "cm"), legend.key.spacing.y = unit(0.1, "cm"),
                     legend.text = element_text(lineheight = 0.85),
                     legend.background = element_rect(fill = "grey92", color = NA),
                     legend.key = element_rect(fill = NA, color = NA),
                     legend.margin = margin(t = 6, r = 8, b = 6, l = 8),
                     legend.title = element_text(margin = margin(l = 45.4 + 5.5, b = 5.5)))
curve_layers = list(
  geom_line(linewidth = 1),
  geom_hline(yintercept = c(60, 70, 90), color = "grey50", linewidth = 0.3, linetype = "dashed"),
  scale_y_continuous(breaks = seq(0, 100, by = 10)),
  scale_color_manual(name = "Genome set", values = dataset_colors),
  scale_linetype_manual(name = "Genome set", values = dataset_linetypes),
  base_theme, legend_guides, legend_theme)

x_max = max(variance_curves$`number of guilds`)
p_abs = ggplot(variance_curves, aes(x = `number of guilds`, y = `percent variance`, color = dataset, linetype = dataset)) +
  curve_layers +
  scale_x_continuous(breaks = seq(0, x_max, by = 1000)) +
  xlab("number of guilds") + ylab("% explained variance") +
  theme(legend.position = "inside", legend.position.inside = c(1, 0), legend.justification.inside = c(1, 0),
        axis.title = element_text(face = "bold", size = 14), axis.text = element_text(face = "bold", size = 11))
p_log = ggplot(variance_curves, aes(x = `number of guilds`, y = `percent variance`, color = dataset, linetype = dataset)) +
  curve_layers +
  scale_x_log10() +
  xlab("number of guilds (log scale)") + ylab("% explained variance") +
  theme(legend.position = "none", axis.title = element_text(size = 9), axis.text = element_text(size = 8),
        plot.background = element_rect(fill = "white", color = "grey30", linewidth = 1))
p_frac = ggplot(variance_curves, aes(x = `fraction of genomes`, y = `percent variance`, color = dataset, linetype = dataset)) +
  curve_layers +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1)) +
  xlab("number of guilds / number of genomes") + ylab("% explained variance") +
  theme(legend.position = "inside", legend.position.inside = c(1, 0), legend.justification.inside = c(1, 0))

# main figure: linear panel with log-scale inset (as in the Curto figure); the >= 50% curve runs
# through the upper right here, so the inset sits in the empty area below the curves
p_main = p_abs + patchwork::inset_element(p_log, left = 0.27, bottom = 0.06, right = 0.69, top = 0.52)
ggsave(file.path(out_dir, "variancecurves_ERmags_vs_soilgenomes.png"), p_main, width = 8.5, height = 6, dpi = 300)
ggsave(file.path(out_dir, "variancecurves_ERmags_vs_soilgenomes.pdf"), p_main, width = 8.5, height = 6, device = cairo_pdf)
# companion: guilds as a fraction of genomes (removes the set-size difference)
ggsave(file.path(out_dir, "variancecurves_ERmags_vs_soilgenomes_fraction.png"), p_frac, width = 8.5, height = 6, dpi = 300)
message("outputs in ", out_dir)
