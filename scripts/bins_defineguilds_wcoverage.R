#########
### Define trait-based guilds for the 6,216 dereplicated genomes in
### bins2traits_final_wcoverage.txt, following the microtrait guild workflow:
###   1. count traits normalized by genome length (per Mbp), binary traits as logical
###   2. mixed-type (Wishart) genome-genome distance: microtrait::calc_mixeddist
###   3. hierarchical clustering (ward.D)
###   4. % trait variance explained (PERMANOVA R2) vs number of guilds -> pick k
###   5. cut tree -> genome2guild, guild trait profiles, guild taxonomy,
###      and guild relative abundance per metagenome (from the coverage columns)
#########
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(microtrait)
  library(ComplexHeatmap)
})

########################
# settings
########################
base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(base, "data")
out_dir = file.path(base, "results/guilds_wcoverage")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

wcoverage_file = file.path(data_dir, "bins2traits_final_wcoverage.txt")
# genome_length / mingentime / optimumT come from the microtrait run on the pooled genomes
microtrait_g3_file = file.path(data_dir, "microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity3.txt")

variance_target = 70        # % trait variance explained used to pick the number of guilds
min_guild_size_heatmap = 10 # guilds with at least this many genomes go into the heatmap
drop_duplicate_traits = TRUE # identical trait columns (e.g. heat shock proteins under General
                             # and Specific:temperature) would be double-weighted in the distance
hclust_method = "ward.D"     # as in neon_bins_defineguilds.R

genomeid_col = "genome"
taxonomy_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")

########################
# 1. read data
########################
wcov = read.table(wcoverage_file, header = TRUE, sep = "\t", check.names = FALSE,
                  quote = "", comment.char = "") %>% tibble::as_tibble()
fastq_cols = grep(" Relative Abundance \\(%\\)$", colnames(wcov), value = TRUE)
trait_cols = setdiff(colnames(wcov), c(genomeid_col, taxonomy_cols, fastq_cols))
message(nrow(wcov), " genomes, ", length(trait_cols), " traits, ", length(fastq_cols), " coverage columns")

genome_info = read.table(microtrait_g3_file, header = TRUE, sep = "\t", check.names = FALSE,
                         quote = "", comment.char = "") %>%
  tibble::as_tibble() %>%
  dplyr::select(id, genome_length, mingentime, optimumT)
stopifnot(all(wcov[[genomeid_col]] %in% genome_info$id))

########################
# 2. trait types
#    - microtrait "count" traits -> numeric (double), normalized by genome length
#    - microtrait "binary" traits -> logical
#    - traits not in microtrait's granularity-3 list (custom traits from the additional
#      HMMs / prepare_analysis_inputs_traits.R; all 0/1) -> logical
########################
t3 = traits_listbygranularity[[3]] %>%
  dplyr::mutate(across(everything(), as.character))
trait_types = tibble::tibble(trait = trait_cols) %>%
  dplyr::left_join(t3 %>% dplyr::select(trait = `microtrait_trait-name`,
                                        strategy = `microtrait_trait-strategy`,
                                        mt_type = `microtrait_trait-type`),
                   by = "trait") %>%
  dplyr::mutate(source = ifelse(is.na(mt_type), "custom", "microtrait"),
                type = dplyr::case_when(mt_type == "count" ~ "count", TRUE ~ "binary"),
                strategy = dplyr::coalesce(strategy, stringr::str_extract(trait, "^[^:]+")))
# sanity: custom traits must be 0/1
custom_nonbinary = trait_types %>% dplyr::filter(source == "custom") %>% dplyr::pull(trait) %>%
  purrr::keep(~ !all(wcov[[.x]] %in% c(0, 1)))
if(length(custom_nonbinary) > 0) stop("custom traits with non-0/1 values: ", paste(custom_nonbinary, collapse = "; "))
message("trait types: ", paste(names(table(paste(trait_types$source, trait_types$type))),
                               table(paste(trait_types$source, trait_types$type)), collapse = ", "))

########################
# 3. build the genome x trait matrix used for clustering
########################
trait_matrix = wcov %>%
  dplyr::select(dplyr::all_of(c(genomeid_col, trait_cols))) %>%
  dplyr::left_join(genome_info %>% dplyr::select(id, genome_length), by = setNames("id", genomeid_col))

count_traits = trait_types %>% dplyr::filter(type == "count") %>% dplyr::pull(trait)
binary_traits = trait_types %>% dplyr::filter(type == "binary") %>% dplyr::pull(trait)

# same as microtrait::trait.normalize(normby = "genome_length"): count / genome_length * 1e6
trait_matrix_norm = trait_matrix %>%
  dplyr::mutate(across(dplyr::all_of(count_traits), ~ as.numeric(.x) / as.numeric(genome_length) * 1e6)) %>%
  dplyr::mutate(across(dplyr::all_of(binary_traits), ~ as.logical(.x))) %>%
  dplyr::select(-genome_length)

# drop traits that do not vary across genomes (no information; constant numeric columns
# also break the Wishart standardization)
constant_traits = trait_cols[sapply(trait_matrix_norm[trait_cols], function(v) length(unique(v)) < 2)]
# drop exact duplicate columns (keep the first occurrence)
duplicate_traits = character(0)
if(drop_duplicate_traits) {
  keep = setdiff(trait_cols, constant_traits)
  dup = duplicated(lapply(trait_matrix_norm[keep], function(v) as.numeric(v)))
  duplicate_traits = keep[dup]
}
clustering_traits = setdiff(trait_cols, c(constant_traits, duplicate_traits))
message("clustering on ", length(clustering_traits), " traits (dropped ", length(constant_traits),
        " constant, ", length(duplicate_traits), " duplicate)")

trait_types = trait_types %>%
  dplyr::mutate(used_in_clustering = trait %in% clustering_traits,
                dropped_reason = dplyr::case_when(trait %in% constant_traits ~ "constant",
                                                  trait %in% duplicate_traits ~ "duplicate",
                                                  TRUE ~ NA_character_))
write.table(trait_types, file.path(out_dir, "trait_types.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# calc_mixeddist expects the id in column 1 and only trait columns after it
trait_matrix_clust = trait_matrix_norm %>% dplyr::select(dplyr::all_of(c(genomeid_col, clustering_traits)))

########################
# 4. distance + clustering
########################
distance_matrix = microtrait::calc_mixeddist(trait_matrix_clust, idcol = genomeid_col, col2ignore = character(0),
                                            method = "wishart", binarytype = "logical", verbose = TRUE)
stopifnot(attr(distance_matrix, "Size") == nrow(trait_matrix_clust), !anyNA(distance_matrix))
hclust_genomes = hclust(distance_matrix, method = hclust_method)
saveRDS(hclust_genomes, file.path(out_dir, "hclust_genomes.rds"))

########################
# 5. % trait variance explained vs number of guilds
#    PERMANOVA R2 = 1 - SS_within / SS_total with
#      SS_total  = sum_{i<j} d_ij^2 / n
#      SS_within = sum_g sum_{i<j in g} d_ij^2 / n_g
#    (the R2 vegan::adonis2 reports). ward.D merge heights are monotone, so
#    cutree(h, k) equals the clusters after the first n-k merges and the exact R2
#    for every k can be computed in a single pass up the tree.
########################
D2 = as.matrix(distance_matrix)^2
n = nrow(D2)
ss_total = sum(D2) / 2 / n
merge = hclust_genomes$merge
members = vector("list", n - 1)
within = numeric(n - 1)          # sum_{i<j in node} d^2 for each merged node
ss_within = numeric(n)           # indexed by number of clusters k
ss_within[n] = 0
get_members = function(x) if(x < 0) -x else members[[x]]
get_within = function(x) if(x < 0) 0 else within[x]
for(i in seq_len(n - 1)) {
  a = merge[i, 1]; b = merge[i, 2]
  ma = get_members(a); mb = get_members(b)
  within[i] = get_within(a) + get_within(b) + sum(D2[ma, mb])
  members[[i]] = c(ma, mb)
  k = n - i
  ss_within[k] = ss_within[k + 1] - get_within(a) / length(ma) - get_within(b) / length(mb) +
    within[i] / (length(ma) + length(mb))
  if(a > 0) members[a] = list(NULL)   # free memory of merged children
  if(b > 0) members[b] = list(NULL)
}
rm(members)
variance_curve = tibble::tibble(`number of guilds` = 1:n,
                                `percent variance` = 100 * (1 - ss_within / ss_total))
write.table(variance_curve, file.path(out_dir, "traitvariance_vs_nguilds.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

nguilds = variance_curve %>% dplyr::filter(`percent variance` >= variance_target) %>%
  dplyr::pull(`number of guilds`) %>% min()
message("smallest number of guilds explaining >= ", variance_target, "% of trait variance: ", nguilds)

# check the single-pass R2 against vegan::adonis2 at the chosen k
check_groups = data.frame(guild = factor(cutree(hclust_genomes, nguilds)))
adonis_check = vegan::adonis2(distance_matrix ~ guild, data = check_groups, permutations = 0)
r2_adonis = 100 * adonis_check[1, "R2"]
r2_fast = variance_curve$`percent variance`[nguilds]
message(sprintf("R2 check at k = %d: single-pass %.4f%%, adonis2 %.4f%%", nguilds, r2_fast, r2_adonis))
stopifnot(abs(r2_fast - r2_adonis) < 1e-6)
rm(D2); invisible(gc())

marks = variance_curve %>% dplyr::filter(`number of guilds` >= 2)
thresholds = sapply(c(50, 60, 70, 80, 90), function(t) min(variance_curve$`number of guilds`[variance_curve$`percent variance` >= t]))
p = ggplot(marks, aes(x = `number of guilds`, y = `percent variance`)) +
  geom_line() +
  geom_hline(yintercept = c(50, 60, 70, 80, 90), color = "red", linewidth = 0.3, linetype = "dashed") +
  geom_vline(xintercept = nguilds, color = "blue", linewidth = 0.4) +
  annotate("text", x = thresholds, y = c(50, 60, 70, 80, 90), label = thresholds,
           hjust = -0.2, vjust = 1.2, size = 4, color = "red") +
  scale_y_continuous(breaks = seq(0, 100, by = 10), limits = c(0, 100)) +
  ggtitle(sprintf("Trait variance across %d genomes (chosen: %d guilds, %.1f%%)", n, nguilds, r2_fast)) +
  xlab("number of guilds") + ylab("% explained trait variance (PERMANOVA R2)") +
  theme_bw(base_size = 16)
ggsave(file.path(out_dir, "traitvariance_vs_nguilds.pdf"), p, width = 12, height = 7)
ggsave(file.path(out_dir, "traitvariance_vs_nguilds.png"), p, width = 12, height = 7, dpi = 200)

########################
# 6. genome -> guild
########################
hcut = cutree(hclust_genomes, nguilds)
# number guilds by size (guild_1 = largest)
guild_order = names(sort(table(hcut), decreasing = TRUE))
guild_label = setNames(paste0("guild_", seq_along(guild_order)), guild_order)
genome2guild = tibble::tibble(genome = names(hcut), guild = unname(guild_label[as.character(hcut)])) %>%
  dplyr::add_count(guild, name = "numberofgenomes") %>%
  dplyr::left_join(wcov %>% dplyr::select(dplyr::all_of(c(genomeid_col, taxonomy_cols))), by = c("genome" = genomeid_col)) %>%
  dplyr::left_join(genome_info, by = c("genome" = "id")) %>%
  dplyr::arrange(desc(numberofgenomes), guild, genome)
write.table(genome2guild, file.path(out_dir, "genome2guild.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

guild_levels = paste0("guild_", seq_along(guild_order))
guild2size = genome2guild %>% dplyr::distinct(guild, numberofgenomes) %>%
  dplyr::mutate(guild = factor(guild, levels = guild_levels)) %>% dplyr::arrange(guild)
p = ggplot(guild2size %>% dplyr::count(numberofgenomes, name = "numberofguilds"),
           aes(x = numberofgenomes, y = numberofguilds)) +
  geom_col() + scale_x_log10() +
  labs(x = "guild size (number of genomes, log scale)", y = "number of guilds",
       title = sprintf("%d guilds; %d singletons", nguilds, sum(guild2size$numberofgenomes == 1))) +
  theme_bw(base_size = 14)
ggsave(file.path(out_dir, "guildsizedist.pdf"), p, width = 10, height = 6)
ggsave(file.path(out_dir, "guildsizedist.png"), p, width = 10, height = 6, dpi = 200)

########################
# 7. guild trait profiles
#    binary traits: prevalence (fraction of guild genomes with the trait)
#    count traits : mean per-Mbp normalized count
########################
guild_traitprofile = trait_matrix_norm %>%
  dplyr::mutate(across(dplyr::all_of(binary_traits), as.numeric)) %>%
  dplyr::left_join(genome2guild %>% dplyr::select(genome, guild), by = c("genome")) %>%
  dplyr::group_by(guild) %>%
  dplyr::summarise(numberofgenomes = dplyr::n(), across(dplyr::all_of(trait_cols), mean), .groups = "drop") %>%
  dplyr::mutate(guild = factor(guild, levels = guild_levels)) %>%
  dplyr::arrange(guild)
write.table(guild_traitprofile, file.path(out_dir, "guild_traitprofile.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# how much each trait varies across guilds (as in microtrait::define_guilds: sd of guild means,
# count traits range-scaled across guilds first)
range01 = function(v) if(diff(range(v)) == 0) v * 0 else (v - min(v)) / diff(range(v))
guild_traitprofile_scaled = guild_traitprofile %>% dplyr::mutate(across(dplyr::all_of(count_traits), range01))
trait_variability = tibble::tibble(trait = trait_cols,
                                   sd_across_guilds = sapply(guild_traitprofile_scaled[trait_cols], sd)) %>%
  dplyr::left_join(trait_types %>% dplyr::select(trait, strategy, type, source, used_in_clustering), by = "trait") %>%
  dplyr::arrange(desc(sd_across_guilds))
write.table(trait_variability, file.path(out_dir, "trait_variability_acrossguilds.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

########################
# 8. guild taxonomy and growth summaries
########################
top_taxon = function(x) {
  x = ifelse(is.na(x) | x == "", "unassigned", x)
  t = sort(table(x), decreasing = TRUE)
  c(name = names(t)[1], frac = round(as.numeric(t[1]) / length(x), 3), n = length(t))
}
guild_summary = genome2guild %>%
  dplyr::group_by(guild, numberofgenomes) %>%
  dplyr::summarise(
    n_archaea = sum(domain == "Archaea"),
    top_phylum = top_taxon(phylum)["name"], top_phylum_frac = as.numeric(top_taxon(phylum)["frac"]), n_phyla = as.numeric(top_taxon(phylum)["n"]),
    top_class = top_taxon(class)["name"], top_class_frac = as.numeric(top_taxon(class)["frac"]),
    top_order = top_taxon(order)["name"], top_order_frac = as.numeric(top_taxon(order)["frac"]),
    top_family = top_taxon(family)["name"], top_family_frac = as.numeric(top_taxon(family)["frac"]),
    top_genus = top_taxon(genus)["name"], top_genus_frac = as.numeric(top_taxon(genus)["frac"]),
    median_genome_length = median(genome_length),
    median_mingentime = median(mingentime),   # median: mingentime has extreme outliers
    median_optimumT = median(optimumT),
    .groups = "drop") %>%
  dplyr::mutate(guild = factor(guild, levels = guild_levels)) %>%
  dplyr::arrange(guild)

########################
# 9. guild relative abundance per metagenome
#    coverage columns are CoverM relative abundance within mapped reads (each sums to 100);
#    9 FASTQs appear twice (with and without ".filter-METAGENOME"): keep the .filter-METAGENOME column
########################
fastq_ids = stringr::str_extract(fastq_cols, "^[0-9]+\\.[0-9]+\\.[0-9]+\\.[A-Za-z0-9-]+")
stopifnot(!anyNA(fastq_ids))
dup_ids = unique(fastq_ids[duplicated(fastq_ids)])
fastq_cols_drop = fastq_cols[fastq_ids %in% dup_ids & !stringr::str_detect(fastq_cols, stringr::fixed(".filter-METAGENOME_mapped.sort"))]
fastq_keep = tibble::tibble(column = fastq_cols, fastq_id = fastq_ids) %>% dplyr::filter(!column %in% fastq_cols_drop)
stopifnot(!any(duplicated(fastq_keep$fastq_id)))
message("coverage columns: ", length(fastq_cols), " -> ", nrow(fastq_keep), " unique FASTQs")

guild_relabundance = wcov %>%
  dplyr::select(dplyr::all_of(c(genomeid_col, fastq_keep$column))) %>%
  dplyr::rename_with(~ fastq_keep$fastq_id[match(.x, fastq_keep$column)], .cols = dplyr::all_of(fastq_keep$column)) %>%
  dplyr::left_join(genome2guild %>% dplyr::select(genome, guild), by = c("genome")) %>%
  dplyr::select(-genome) %>%
  dplyr::group_by(guild) %>%
  dplyr::summarise(across(everything(), sum), .groups = "drop") %>%
  dplyr::mutate(guild = factor(guild, levels = guild_levels)) %>%
  dplyr::arrange(guild)
stopifnot(all(abs(colSums(guild_relabundance[-1]) - 100) < 1e-6))
write.table(guild_relabundance, file.path(out_dir, "guild_relabundance_byfastq.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

guild_summary = guild_summary %>%
  dplyr::left_join(tibble::tibble(guild = guild_relabundance$guild,
                                  mean_relabundance = rowMeans(guild_relabundance[-1]),
                                  max_relabundance = apply(guild_relabundance[-1], 1, max),
                                  n_fastq_detected = rowSums(guild_relabundance[-1] > 0)),
                   by = "guild")
write.table(guild_summary, file.path(out_dir, "guild_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

########################
# 10. heatmap of guild trait profiles
########################
heat_guilds = guild_summary %>% dplyr::filter(numberofgenomes >= min_guild_size_heatmap) %>% dplyr::pull(guild) %>% as.character()
heat_traits = intersect(trait_variability$trait[trait_variability$sd_across_guilds > 0], clustering_traits)
heat_traits = trait_cols[trait_cols %in% heat_traits]   # keep table order
hm = guild_traitprofile_scaled %>%
  dplyr::filter(guild %in% heat_guilds) %>%
  tibble::column_to_rownames("guild") %>%
  dplyr::select(dplyr::all_of(heat_traits)) %>%
  as.matrix()
colnames(hm) = sub("^.*:", "", heat_traits)   # short names (last level)
rs = guild_summary %>% dplyr::filter(guild %in% heat_guilds) %>% dplyr::mutate(guild = as.character(guild))
rs = rs[match(rownames(hm), rs$guild), ]
strategy = trait_types$strategy[match(heat_traits, trait_types$trait)]
ttype = trait_types$type[match(heat_traits, trait_types$trait)]
top_phyla = names(sort(table(rs$top_phylum), decreasing = TRUE))
phylum_cols = setNames(grDevices::hcl.colors(length(top_phyla), "Dynamic"), top_phyla)
ra = ComplexHeatmap::rowAnnotation(
  genomes = ComplexHeatmap::anno_barplot(rs$numberofgenomes, width = unit(2, "cm")),
  `mean rel. abund. (%)` = ComplexHeatmap::anno_barplot(rs$mean_relabundance, width = unit(2, "cm")),
  phylum = rs$top_phylum,
  col = list(phylum = phylum_cols),
  annotation_name_side = "top")
ta = ComplexHeatmap::HeatmapAnnotation(
  type = ttype,
  col = list(type = c(binary = "grey30", count = "orange")))
ht = ComplexHeatmap::Heatmap(hm, name = "prevalence /\nscaled count",
                             col = circlize::colorRamp2(c(0, 0.5, 1), c("white", "#fdae61", "#a50026")),
                             cluster_rows = TRUE, cluster_columns = TRUE,
                             column_split = strategy, top_annotation = ta, right_annotation = ra,
                             row_names_gp = grid::gpar(fontsize = 6), column_names_gp = grid::gpar(fontsize = 5),
                             column_title_gp = grid::gpar(fontsize = 10), use_raster = FALSE)
heat_width = max(14, 0.09 * ncol(hm) + 8)
heat_height = max(8, 0.1 * nrow(hm) + 6)
pdf(file.path(out_dir, "guild_traitprofile_heatmap.pdf"), width = heat_width, height = heat_height)
ComplexHeatmap::draw(ht, merge_legend = TRUE)
invisible(dev.off())
png(file.path(out_dir, "guild_traitprofile_heatmap.png"), width = heat_width, height = heat_height, units = "in", res = 200)
ComplexHeatmap::draw(ht, merge_legend = TRUE)
invisible(dev.off())

message("done: ", nguilds, " guilds; outputs in ", out_dir)
