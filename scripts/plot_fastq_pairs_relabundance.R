### Genome relative abundances in paired CoverM columns: duplicated-name copies and samples with more than one fastq
### Input:  data/ER_allgenomes_allsample_coverm.txt, data/fastq2metadata.tsv
### Output: results/fastq_pairs/fastq_pairs_relabundance.{png,pdf}, results/fastq_pairs/fastq_pairs.tsv (one row per pair:
###           Spearman, log-scale r over genomes > 0 in both, genomes at 0 in only one column)
### Two kinds of pairs:
###   duplicated name: the same fastq_id mapped twice, as "<id>.filter-METAGENOME_mapped.sort" (use = TRUE) and
###                    "<id>_mapped.sort" (use = FALSE): the same sequencing run, two read files
###   multiple fastqs: one sample sequenced in two runs (different fastq_ids, both use = TRUE); NEON samples only (9; all
###                    9 duplicated-name libraries are NEON too). Other projects have more (60 in banfield-plant_types).
### Values: relative abundance within mapped reads (%, each column sums to 100 over the 6,216 genomes), as used in
### fastq2traits.txt. Log axes; genomes at 0 in a column are drawn at the floor value (counted in the panel label).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(repo, "results/fastq_pairs"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
m = read.delim(file.path(repo, "data/fastq2metadata.tsv"), quote = "", colClasses = "character", check.names = FALSE)

# pairs
dupid = unique(m$fastq_id[duplicated(m$fastq_id)])
dup = do.call(rbind, lapply(dupid, function(f) { r = m[m$fastq_id == f, ]
  data.frame(type = "duplicated name", sample = r$sample[1], x_col = r$column[r$use == "TRUE"], y_col = r$column[r$use == "FALSE"],
             x_lab = ".filter-METAGENOME (kept)", y_lab = "no .filter-METAGENOME (dropped)", run = f) }))
u = m[m$use == "TRUE" & m$project == "brodie-neon-Gs0149986", ]; ms = names(which(table(u$sample) > 1))
mul = do.call(rbind, lapply(ms, function(s) { r = u[u$sample == s, ]; stopifnot(nrow(r) == 2)
  data.frame(type = "multiple fastqs", sample = s, x_col = r$column[1], y_col = r$column[2], x_lab = r$fastq_id[1], y_lab = r$fastq_id[2], run = "") }))
pairs = rbind(dup[order(dup$sample, dup$run), ], mul[order(mul$sample), ]); stopifnot(nrow(dup) == 9, nrow(mul) == 9)

cm = fread(file.path(repo, "data/ER_allgenomes_allsample_coverm.txt"), select = c("Genome", unique(c(pairs$x_col, pairs$y_col))),
           sep = "\t", quote = "", check.names = FALSE, data.table = FALSE)
cm = cm[cm$Genome != "unmapped", ]; stopifnot(nrow(cm) == 6216)
ra = function(col) 100 * cm[[col]] / sum(cm[[col]])          # within mapped
floor_v = 1e-4

pairs$spearman = pairs$pearson_log = pairs$n_zero_x_only = pairs$n_zero_y_only = NA
pts = list()
for (i in seq_len(nrow(pairs))) {
  x = ra(pairs$x_col[i]); y = ra(pairs$y_col[i]); both = x > 0 & y > 0
  pairs$spearman[i] = cor(x, y, method = "spearman")
  pairs$pearson_log[i] = cor(log10(x[both]), log10(y[both]))
  pairs$n_zero_x_only[i] = sum(x == 0 & y > 0); pairs$n_zero_y_only[i] = sum(y == 0 & x > 0)
  pts[[i]] = data.frame(i = i, x = pmax(x, floor_v), y = pmax(y, floor_v), zero = !both)
}
fwrite(pairs[, c("type", "sample", "run", "x_lab", "y_lab", "spearman", "pearson_log", "n_zero_x_only", "n_zero_y_only")],
       file.path(out_dir, "fastq_pairs.tsv"), sep = "\t", quote = FALSE)

panel = function(i) {
  d = pts[[i]]; p = pairs[i, ]
  lab = sprintf("Spearman %.3f\nr (log, both > 0) %.3f\n0 in one only: %d", p$spearman, p$pearson_log, p$n_zero_x_only + p$n_zero_y_only)
  ggplot(d, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, colour = "#9a9892", linewidth = 0.3, linetype = "dashed") +
    geom_point(data = d[!d$zero, ], colour = "#2a78d6", size = 0.45, alpha = 0.45, stroke = 0) +
    geom_point(data = d[d$zero, ], colour = "#d6542a", size = 0.6, alpha = 0.6, stroke = 0) +
    annotate("text", x = floor_v * 1.6, y = 60, label = lab, hjust = 0, vjust = 1, size = 2.3, colour = "#2b2a28", lineheight = 0.95) +
    scale_x_log10(limits = c(floor_v, 100), breaks = 10^(-4:2), labels = c("0*", "0.001", "0.01", "0.1", "1", "10", "100")) +
    scale_y_log10(limits = c(floor_v, 100), breaks = 10^(-4:2), labels = c("0*", "0.001", "0.01", "0.1", "1", "10", "100")) +
    coord_equal() +
    labs(title = if (nzchar(p$run)) paste0(p$sample, "\n", p$run) else p$sample, x = p$x_lab, y = p$y_lab) +
    theme_bw(base_size = 7.5) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 7.5),
          axis.title = element_text(size = 6.5, colour = "#52514e"))
}
blk = function(type, title) wrap_plots(lapply(which(pairs$type == type), panel), ncol = 3) +
  plot_annotation(title = title)
pa = wrap_elements(full = blk("duplicated name", "Duplicated name: same run, two read files (x: kept, use = TRUE; y: dropped)"))
pb = wrap_elements(full = blk("multiple fastqs", "Multiple fastqs: one sample, two sequencing runs (both kept)"))
p = (pa | pb) + plot_annotation(
  title = "Genome relative abundance (% of mapped reads, 6,216 genomes) in paired CoverM columns",
  subtitle = "Each point is a genome. Dashed line: y = x. Orange: 0 in one column (drawn at 0*, the axis floor 1e-4 %).",
  theme = theme(plot.title = element_text(size = 13, face = "bold"), plot.subtitle = element_text(size = 9, colour = "#52514e")))
ggsave(file.path(out_dir, "fastq_pairs_relabundance.png"), p, width = 16, height = 8.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "fastq_pairs_relabundance.pdf"), p, width = 16, height = 8.6, device = cairo_pdf)
print(pairs[, c("type", "sample", "spearman", "pearson_log", "n_zero_x_only", "n_zero_y_only")], row.names = FALSE, digits = 3)
