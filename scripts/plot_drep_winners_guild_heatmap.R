### Heatmap of the 6,216 dRep winner genomes x ECOSYS guild columns
### Input:  results/ecosys_guilds/genome2ecosysguilds.tsv (written by scripts/define_guilds_forecosys.R)
### Output: results/ecosys_guilds/drep_winners_guild_heatmap.{png,pdf}
### Columns: the 10 final guild columns (guild_*), then one panel per guild that starts with its final call (dark) and is
### followed by the alternative definitions and the component calls the guild is built from (columns
### guild_H1_obligate_aerobes to a5:methyl_reducing of the input). dnf:nsteps_complete / dnf:nsteps_catalytic count
### denitrification steps (0-4) and are shown as >= 1.
### Rows: genomes grouped by the first final guild they belong to (H1, H2, H4, H5, H6, H7, A1, A2, A3, A5), genomes in no
### final guild last; within a final-guild pattern, ordered by clustering on all 103 columns.
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(grid) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(repo, "results/ecosys_guilds")
g = read.delim(file.path(out_dir, "genome2ecosysguilds.tsv"), check.names = FALSE, quote = "", colClasses = c(genome = "character"))
w = g[g$drep_winner %in% c(TRUE, "TRUE"), ]
first = match("guild_H1_obligate_aerobes", names(w)); last = match("a5:methyl_reducing", names(w))
cols = names(w)[first:last]
final_cols = grep("^guild_", cols, value = TRUE)
stopifnot(nrow(w) == 6216, length(cols) == 103, length(final_cols) == 10, !anyNA(w[cols]))
M = as.matrix(w[cols]); M = (M >= 1) * 1L; rownames(M) = w$genome

# column blocks: final guilds, then one block per guild in file order
code = sub("^guild_([HA][0-9]).*", "\\1", final_cols)
block_of = function(x) {
  if (x %in% final_cols) return("Final guilds")
  if (grepl("^(H1_|heterotrophy_|hcore:|hweak:|terminal_oxidase|tox:)", x)) return("H1")
  if (grepl("^(H2_|dnf:)", x)) return("H2")
  if (grepl("^(H4_|ferm:)", x)) return("H4")
  if (grepl("^(H5_|meth:)", x)) return("H5")
  if (grepl("^(H6_|nfix:)", x)) return("H6")
  if (grepl("^H7_", x)) return("H7")
  if (grepl("^(A1_|a1:)", x)) return("A1")
  if (grepl("^(A2_|a2:)", x)) return("A2")
  if (grepl("^(A3_|a3:)", x)) return("A3")
  if (grepl("^(A5_|a5:)", x)) return("A5")
  stop("unassigned column: ", x)
}
blocks = factor(sapply(cols, block_of), levels = c("Final guilds", code))
stopifnot(!anyNA(blocks))

# row order: by guild, in the order H1, H2, H4, H5, H6, H7, A1, A2, A3, A5. Genomes are sorted on their final-guild
# memberships taken in that order (members of the first guild first, then within them members of the next, ...), so each
# genome sits with the first guild it belongs to and genomes in no final guild come last; ties (same pattern) are
# ordered by clustering on all 103 columns (Jaccard distance, average linkage).
pattern = apply(M[, final_cols], 1, paste, collapse = "")
upat = unique(pattern)
all_order = hclust(dist(M, method = "binary"), method = "average")$order
row_ord = do.call(order, c(lapply(final_cols, function(x) -M[, x]), list(match(seq_len(nrow(M)), all_order))))
M = M[row_ord, ]
n_final = rowSums(M[, final_cols])

# palette: one hue (reference data-viz palette blue); final guilds a darker step of the same hue
blue = "#2a78d6"; blue_dark = "#174a8b"; ink = "#0b0b0b"; ink2 = "#52514e"; absent = "#ffffff"
n_cat = factor(ifelse(n_final >= 3, "3+", as.character(n_final)), levels = c("0", "1", "2", "3+"))
left = rowAnnotation(`final guilds per genome` = n_cat,
                     col = list(`final guilds per genome` = c("0" = "#e6e5e1", "1" = "#b4b2ab", "2" = "#7d7b74", "3+" = "#3f3e3a")),
                     show_annotation_name = FALSE,
                     annotation_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8)))
cell_w = 3.1   # mm per column, the same in every block
# column labels with the number and share of genomes where the column is present (value >= 1)
col_lab = function(cs) sprintf("%s  %s (%.1f%%)", cs, format(colSums(M[, cs, drop = FALSE] >= 1), big.mark = ","),
                               100 * colMeans(M[, cs, drop = FALSE] >= 1))
common = list(show_row_names = FALSE, cluster_rows = FALSE, cluster_columns = FALSE, use_raster = TRUE, raster_quality = 3,
              column_names_side = "top", column_names_gp = gpar(fontsize = 6.5, col = ink), column_names_rot = 90,
              column_title_gp = gpar(fontsize = 8.5, fontface = "bold", col = ink), border = TRUE, border_gp = gpar(col = "#c8c7c1", lwd = 0.5))
h_final = do.call(Heatmap, c(list(M[, final_cols], name = "final guild", col = c("0" = absent, "1" = blue_dark),
                                  column_title = "Final\nguilds", left_annotation = left, width = unit(cell_w * length(final_cols), "mm"), column_labels = col_lab(final_cols),
                                  heatmap_legend_param = list(at = c(1, 0), labels = c("member", "not a member"),
                                                              title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8))),
                             common))
# guild panels: the final call first (value 2, drawn in the final-guild colour), then the underlying columns
rest = setdiff(cols, final_cols)
guild_names = c(H1 = "obligate aerobes", H2 = "facultative anaerobes", H4 = "acetogenic fermenters",
                H5 = "acetotrophic methanogens", H6 = "aerobic N2 fixers", H7 = "anaerobic N2 fixers",
                A1 = "NH4 oxidizers", A2 = "NO2 oxidizers", A3 = "CH4 oxidizers", A5 = "H2-trophic methanogens")
panel_cols = unlist(lapply(code, function(k) c(final_cols[code == k], rest[blocks[rest] == k])), use.names = FALSE)
R = M[, panel_cols]
is_final = panel_cols %in% final_cols
R[, is_final] = R[, is_final] * 2L
colnames(R) = make.unique(panel_cols, sep = "#")
panel = factor(sapply(panel_cols, function(x) if (x %in% final_cols) sub("^guild_([HA][0-9]).*", "\\1", x) else as.character(blocks[[x]])), levels = code)
stopifnot(!anyNA(panel), ncol(R) == length(rest) + length(final_cols))
# panel titles: guild code and its final-guild name, wrapped to the panel width
panel_title = sapply(code, function(k) {
  n = sum(panel == k); width = max(9, floor(n * cell_w / 1.55))
  paste0(k, "\n", paste(strwrap(guild_names[[k]], width = width), collapse = "\n"))
})
h_rest = do.call(Heatmap, c(list(R, name = "underlying call", col = c("0" = absent, "1" = blue, "2" = blue_dark),
                                 column_split = panel, column_title = unname(panel_title), column_gap = unit(1.5, "mm"),
                                 column_labels = col_lab(panel_cols), width = unit(cell_w * ncol(R), "mm"),
                                 heatmap_legend_param = list(at = c(1, 0), labels = c("present", "absent"),
                                                             title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8))),
                            common))
ht = h_final + h_rest
title = sprintf("dRep winner genomes (n = %s) x ECOSYS guild columns", format(nrow(M), big.mark = ","))
sub = sprintf("Rows: genomes grouped by final guild (H1 to A5); the %s (%.0f%%) in no final guild are last. dnf:nsteps_* shown as >= 1 step.",
              format(sum(n_final == 0), big.mark = ","), 100 * mean(n_final == 0))
draw_it = function() draw(ht, ht_gap = unit(3, "mm"), merge_legends = TRUE, heatmap_legend_side = "right",
                          column_title = paste0(title, "\n", sub), column_title_gp = gpar(fontsize = 12, col = ink))
png(file.path(out_dir, "drep_winners_guild_heatmap.png"), width = 17, height = 12.5, units = "in", res = 300, bg = "white"); draw_it(); invisible(dev.off())
cairo_pdf(file.path(out_dir, "drep_winners_guild_heatmap.pdf"), width = 17, height = 12.5, bg = "white"); draw_it(); invisible(dev.off())
message(sprintf("genomes %d; columns %d (%d final); final-guild patterns %d; no final guild %d; H1 members %d",
                nrow(M), ncol(M), length(final_cols), length(upat), sum(n_final == 0), sum(M[, "guild_H1_obligate_aerobes"])))
