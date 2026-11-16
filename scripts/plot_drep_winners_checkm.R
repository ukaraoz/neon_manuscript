### Completeness vs contamination of the 6,216 dRep winner genomes (CheckM)
### Input:  results/ecosys_guilds/genome2ecosysguilds.tsv (columns completeness, contamination, drep_winner;
###         CheckM values merged by scripts/merge_checkm_pooled.R)
### Output: results/checkm_drep_winners/drep_winners_completeness_contamination.{png,pdf}
### Scatter of all winners with marginal histograms; dashed lines mark the MIMAG high-quality thresholds
### (completeness >= 90%, contamination <= 5%). Winners were selected at completeness >= 50%, contamination <= 10%.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(repo, "results/checkm_drep_winners")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

g = read.delim(file.path(repo, "results/ecosys_guilds/genome2ecosysguilds.tsv"), check.names = FALSE, quote = "",
               colClasses = c(genome = "character"))[, c("genome", "drep_winner", "completeness", "contamination")]
w = g[g$drep_winner %in% c(TRUE, "TRUE"), ]
stopifnot(nrow(w) == 6216, !anyNA(w$completeness), !anyNA(w$contamination))

# palette (reference data-viz palette): one series, so one hue; recessive ink for axes and guides
col_point = "#2a78d6"; ink = "#0b0b0b"; ink2 = "#52514e"; grid = "#e6e5e1"; surface = "#ffffff"
hq = w$completeness >= 90 & w$contamination <= 5
n_hq = sum(hq)

theme_base = theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = surface, colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid, linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink),
        plot.title = element_text(colour = ink, face = "bold"), plot.subtitle = element_text(colour = ink2))

xlim = c(50, 100); ylim = c(0, 10)
main = ggplot(w, aes(completeness, contamination)) +
  geom_point(colour = col_point, alpha = 0.35, size = 1.1, stroke = 0) +
  geom_vline(xintercept = 90, linetype = "dashed", colour = ink2, linewidth = 0.4) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = ink2, linewidth = 0.4) +
  scale_x_continuous("CheckM completeness (%)", limits = xlim, breaks = seq(50, 100, 10), expand = expansion(mult = 0.01)) +
  scale_y_continuous("CheckM contamination (%)", limits = ylim, breaks = seq(0, 10, 2), expand = expansion(mult = 0.01)) +
  theme_base

top = ggplot(w, aes(completeness)) +
  geom_histogram(binwidth = 1, boundary = 50, fill = col_point, colour = surface, linewidth = 0.2) +
  geom_vline(xintercept = 90, linetype = "dashed", colour = ink2, linewidth = 0.4) +
  scale_x_continuous(limits = xlim, expand = expansion(mult = 0.01)) +
  labs(x = NULL, y = "genomes") + theme_base + theme(axis.text.x = element_blank())

right = ggplot(w, aes(contamination)) +
  geom_histogram(binwidth = 0.25, boundary = 0, fill = col_point, colour = surface, linewidth = 0.2) +
  geom_vline(xintercept = 5, linetype = "dashed", colour = ink2, linewidth = 0.4) +
  scale_x_continuous(limits = ylim, expand = expansion(mult = 0.01)) +
  coord_flip() + labs(x = NULL, y = "genomes") + theme_base + theme(axis.text.y = element_blank())

corner = ggplot() + theme_void() + theme(plot.background = element_rect(fill = surface, colour = NA))
p = top + corner + main + right +
  plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 4)) +
  plot_annotation(title = "dRep winner genomes: completeness and contamination",
                  subtitle = sprintf("n = %s, one point per genome.\nDashed lines: MIMAG high quality (completeness ≥ 90%%, contamination ≤ 5%%), met by %s (%.0f%%)",
                                     format(nrow(w), big.mark = ","), format(n_hq, big.mark = ","), 100 * n_hq / nrow(w)))

ggsave(file.path(out_dir, "drep_winners_completeness_contamination.png"), p, width = 8, height = 7, dpi = 300, bg = surface)
ggsave(file.path(out_dir, "drep_winners_completeness_contamination.pdf"), p, width = 8, height = 7, bg = surface, device = cairo_pdf)
message(sprintf("winners %d; completeness median %.1f (range %.1f-%.1f); contamination median %.2f (range %.2f-%.2f); high quality %d (%.1f%%)",
                nrow(w), median(w$completeness), min(w$completeness), max(w$completeness),
                median(w$contamination), min(w$contamination), max(w$contamination), n_hq, 100 * n_hq / nrow(w)))
