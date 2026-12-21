### Relative abundance of the ECOSYS guilds in the drought project samples (Snodgrass, 2023), by drought site
### Input:  data/bins2traits_final_wcoverage.txt (relative abundance within mapped reads, % per sample, of the 6,216
###           dereplicated genomes; written by prepare_analysis_inputs_traits.R from CoverM)
###         data/fastq2metadata.tsv (coverage column -> sample, drought site, timepoint, vegetation)
###         results/ecosys_guilds/genome2ecosysguilds.tsv (final guild columns guild_*)
### Output: results/ecosys_guilds/drought_guild_relabundance.{png,pdf}
###         results/ecosys_guilds/drought_guild_relabundance.tsv: one row per sample x guild
### A guild's relative abundance in a sample = sum of the relative abundances of its member genomes (% of the reads that
### mapped to the 6,216 genomes). Genomes can be in more than one guild, so guilds do not sum to 100%; "no final guild" =
### genomes in none of the ten.
suppressPackageStartupMessages({ library(ggplot2) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(repo, "results/ecosys_guilds")

m = read.delim(file.path(repo, "data/fastq2metadata.tsv"), check.names = FALSE, quote = "", colClasses = "character")
d = m[grepl("drought", m$project) & m$use %in% "TRUE", c("column", "sample", "drought_site", "drought_replicate", "drought_timepoint", "drought_vegetation", "sampling_date")]
stopifnot(nrow(d) == 42, !anyDuplicated(d$sample))
cv = as.data.frame(data.table::fread(file.path(repo, "data/bins2traits_final_wcoverage.txt"), select = c("genome", d$column), sep = "\t", quote = ""))
stopifnot(nrow(cv) == 6216, all(abs(colSums(cv[, -1]) - 100) < 1e-6))

g = read.delim(file.path(out_dir, "genome2ecosysguilds.tsv"), check.names = FALSE, quote = "", colClasses = c(genome = "character"))
final_cols = c("guild_H1_obligate_aerobes", "guild_H2_facultative_anaerobes", "guild_H4_acetogenic_fermenters", "guild_H5_acetotrophic_methanogens",
               "guild_H6_aerobic_N2_fixers", "guild_H7_anaerobic_N2_fixers", "guild_A1_NH4_oxidizers", "guild_A2_NO2_oxidizers",
               "guild_A3_CH4_oxidizers", "guild_A5_H2trophic_methanogens")
G = as.matrix(g[match(cv$genome, g$genome), final_cols]); stopifnot(!anyNA(G))
G = cbind(G, no_final_guild = as.integer(rowSums(G) == 0))
A = as.matrix(cv[, d$column])                                  # genomes x samples, % within mapped
ab = t(G) %*% A                                                 # guilds x samples, %
nice = c(guild_H1_obligate_aerobes = "H1 obligate aerobes", guild_H2_facultative_anaerobes = "H2 facultative anaerobes",
         guild_H4_acetogenic_fermenters = "H4 acetogenic fermenters", guild_H5_acetotrophic_methanogens = "H5 acetotrophic methanogens",
         guild_H6_aerobic_N2_fixers = "H6 aerobic N2 fixers", guild_H7_anaerobic_N2_fixers = "H7 anaerobic N2 fixers",
         guild_A1_NH4_oxidizers = "A1 NH4 oxidizers", guild_A2_NO2_oxidizers = "A2 NO2 oxidizers", guild_A3_CH4_oxidizers = "A3 CH4 oxidizers",
         guild_A5_H2trophic_methanogens = "A5 H2-trophic methanogens", no_final_guild = "no final guild")
long = do.call(rbind, lapply(rownames(ab), function(k) data.frame(guild = k, guild_label = nice[[k]], d[, -1], relabundance_pct = ab[k, ])))
long$site_label = factor(paste0("site ", long$drought_site, "\n", sub("conifer-meadow transition zone", "transition", long$drought_vegetation)),
                         levels = paste0("site ", c(2, 3, 4), "\n", c("conifer", "transition", "meadow")))
stopifnot(!anyNA(long$site_label))
long$guild_label = factor(long$guild_label, levels = unname(nice))
write.table(long[order(long$guild_label, long$drought_site, long$drought_timepoint, long$sample),
                 c("guild", "sample", "drought_site", "drought_vegetation", "drought_replicate", "drought_timepoint", "sampling_date", "relabundance_pct")],
            file.path(out_dir, "drought_guild_relabundance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# timepoints: viridis steps (ordered in time and distinct in hue and lightness; dark outline keeps T5 yellow visible)
tp_cols = c(T1 = "#fde725", T2 = "#5ec962", T3 = "#21918c", T4 = "#3b528b", T5 = "#440154")   # T1 yellow ... T5 dark purple
# within each site: replicate plots as points, side by side by timepoint (T1 to T5); one box per site (all
# timepoints together) drawn on top, unfilled
p = ggplot(long, aes(site_label, relabundance_pct)) +
  geom_point(aes(fill = drought_timepoint, group = drought_timepoint), shape = 21, colour = "#2b2a28", stroke = 0.35, size = 2,
             position = position_jitterdodge(jitter.width = 0.035, dodge.width = 0.74, seed = 1)) +
  geom_boxplot(aes(group = site_label), outlier.shape = NA, width = 0.8, colour = "#52514e", fill = NA, linewidth = 0.4) +
  facet_wrap(~ guild_label, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = tp_cols, name = "Timepoint (2023)",
                    labels = c(T1 = "T1 Jun 12", T2 = "T2 Jul 2", T3 = "T3 Jul 19", T4 = "T4 Aug 7", T5 = "T5 Aug 22"),
                    guide = guide_legend(override.aes = list(size = 6, stroke = 0.6))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Relative abundance (% of reads mapped to the 6,216 dereplicated genomes)",
       title = "ECOSYS guilds in the drought project samples (Snodgrass, 2023), by drought site",
       subtitle = "42 samples (points): 3 sites x 5 timepoints (left to right T1-T5 within a site) x up to 3 replicate plots; box: all samples of the site. Guild abundance = sum over member genomes.") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), strip.background = element_rect(fill = "#f2f1ee", colour = NA),
        strip.text = element_text(face = "bold"), legend.position = c(0.88, 0.12), legend.key.size = unit(22, "pt"), legend.text = element_text(size = 11), legend.title = element_text(size = 12), plot.subtitle = element_text(size = 8, colour = "#52514e"))
ggsave(file.path(out_dir, "drought_guild_relabundance.png"), p, width = 13.5, height = 8.5, dpi = 300)
ggsave(file.path(out_dir, "drought_guild_relabundance.pdf"), p, width = 13.5, height = 8.5, device = cairo_pdf)

s = aggregate(relabundance_pct ~ guild_label + drought_site, data = long, FUN = median)
w = reshape(s, idvar = "guild_label", timevar = "drought_site", direction = "wide"); names(w) = sub("relabundance_pct.", "site_", names(w))
w[, -1] = round(w[, -1], 2); print(w, row.names = FALSE)
kw = sapply(levels(long$guild_label), function(k) { z = long[long$guild_label == k, ]; kruskal.test(relabundance_pct ~ drought_site, data = z)$p.value })
print(signif(kw, 2))

# ---- per site, by timepoint ----
# rows = guilds (own y scale), columns = drought sites; points = replicate plots (up to 3 per site x timepoint),
# line = mean per timepoint. Output: results/ecosys_guilds/drought_guild_relabundance_by_timepoint.{png,pdf}
site_cols = c("site 2\nconifer" = "#7570b3", "site 3\ntransition" = "#e6ab02", "site 4\nmeadow" = "#1b9e77")
long$tp_label = factor(long$drought_timepoint, levels = c("T1", "T2", "T3", "T4", "T5"),
                       labels = c("T1\nJun 12", "T2\nJul 2", "T3\nJul 19", "T4\nAug 7", "T5\nAug 22"))
long$site_col = gsub("\n", " ", long$site_label)
mn = aggregate(relabundance_pct ~ guild_label + site_label + tp_label, data = long, FUN = mean)
p2 = ggplot(long, aes(tp_label, relabundance_pct, colour = site_label)) +
  geom_line(data = mn, aes(group = 1), linewidth = 0.6) +
  geom_point(size = 1.9, alpha = 0.85, position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  facet_grid(guild_label ~ site_label, scales = "free_y", labeller = labeller(guild_label = label_wrap_gen(14))) +
  scale_colour_manual(values = site_cols, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Timepoint (2023)", y = "Relative abundance (% of reads mapped to the 6,216 dereplicated genomes)",
       title = "ECOSYS guilds in the drought project samples (Snodgrass, 2023), by site and timepoint",
       subtitle = "Points: replicate plots (up to 3 per site and timepoint); line: mean. Each row has its own y scale.") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), strip.background = element_rect(fill = "#f2f1ee", colour = NA),
        strip.text.x = element_text(face = "bold", size = 9), strip.text.y = element_text(face = "bold", angle = 0, hjust = 0, size = 8),
        plot.subtitle = element_text(size = 8.5, colour = "#52514e"), axis.text.x = element_text(size = 7))
ggsave(file.path(out_dir, "drought_guild_relabundance_by_timepoint.png"), p2, width = 9.5, height = 14, dpi = 300)
ggsave(file.path(out_dir, "drought_guild_relabundance_by_timepoint.pdf"), p2, width = 9.5, height = 14, device = cairo_pdf)
w2 = reshape(aggregate(relabundance_pct ~ guild_label + drought_site + drought_timepoint, data = long, FUN = mean),
             idvar = c("guild_label", "drought_site"), timevar = "drought_timepoint", direction = "wide")
names(w2) = sub("relabundance_pct.", "", names(w2)); w2[, 3:7] = round(w2[, 3:7], 2)
print(w2[order(w2$guild_label, w2$drought_site), ], row.names = FALSE)
