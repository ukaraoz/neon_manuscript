### Fastq x trait matrix by coverage weighting, following scripts/archive/prepare_analysis_inputs_covweighting.R, and comparison with
### make_fastq2traits.R (data/fastq2traits.txt)
### Input:  data/ER_allgenomes_allsample_coverm.txt (CoverM; Trimmed Mean and Relative Abundance per fastq)
###         data/bins2traits_final.txt (genomes x traits)
###         ../../ersynthesis_metadata.xlsx (sheet ersynthesis_metadata: filtered fastq bp per fastq)
###         data/fastq2traits.txt (from make_fastq2traits.R; for the comparison)
### Output: results/archive/fastq2traits_comparison/fastq2traits_covweighted.txt: fastq x trait, value = sum over genomes of
###           (trimmed mean coverage / filtered fastq bp * 1e6) * trait  -- what prepare_analysis_inputs_covweighting.R computes
###         results/archive/fastq2traits_comparison/: per-trait agreement table, figures
### Steps as in prepare_analysis_inputs_covweighting.R:
###   - fastqs: drop the raw-read copy of the 9 fastqs that were mapped twice (keep ".filter-METAGENOME_mapped.sort") and the
###     3 fastqs without sequencing depth in ersynthesis_metadata -> 974 fastqs
###   - coverage normalized by sequencing depth: trimmed mean / bp * 1e6 (scaling factor arbitrary)
###   - fastq x trait = t(normalized coverage) %*% traits (a sum over genomes, not a mean)
### Differences from the original: vectorized (matrix product instead of the double loop); the trait table is
### bins2traits_final (the original loop joins mags_microtrait_matrixatgranularity3, which that script never defines);
### the relative-abundance version (relabundance_norm, defined there as coverage_matrix but not used) is not written.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(repo, "data")
cmp_dir = file.path(repo, "results/archive/fastq2traits_comparison"); dir.create(cmp_dir, showWarnings = FALSE, recursive = TRUE)
id_re = "^[0-9]+\\.[0-9]+\\.[0-9]+\\.[A-Za-z0-9-]+"

# ---- sequencing depth (filtered fastq bp), as in the original ----
md = readxl::read_excel(file.path(dirname(dirname(repo)), "ersynthesis_metadata.xlsx"), sheet = "ersynthesis_metadata")
md = as.data.frame(md[md$modality == "MG" & md$coassembly == 0, c("sample", "QC_and_Genome_Assembly.Filtered Data", "QC_and_Genome_Assembly.Filtered Data.bp")])
fq = strsplit(as.character(md[[2]]), ","); bp = strsplit(as.character(md[[3]]), ",")
stopifnot(all(lengths(fq) == lengths(bp)))
depth = data.frame(fastq_id = sapply(unlist(fq), function(x) { y = regmatches(x, regexpr(id_re, x)); if (length(y)) y else NA }),
                   bp = as.numeric(unlist(bp)), row.names = NULL)
depth = depth[!is.na(depth$fastq_id) & !duplicated(depth$fastq_id), ]

# ---- coverage ----
cm = fread(file.path(data_dir, "ER_allgenomes_allsample_coverm.txt"), sep = "\t", quote = "", check.names = FALSE, data.table = FALSE)
cm = cm[cm$Genome != "unmapped", ]
tm_cols = grep(" Trimmed Mean$", names(cm), value = TRUE)
stem = sub(" Trimmed Mean$", "", tm_cols); fid = regmatches(stem, regexpr(id_re, stem))
stopifnot(length(fid) == 986)
dup = fid %in% fid[duplicated(fid)]
fastq_ids_toignore = c("52459.1.340408.GATGAGAC-GATGAGAC", "52459.1.340408.GTGGATAG-GTGGATAG", "52463.2.341579.TCTCGTGT-TCTCGTGT")
keep = !(dup & !grepl(".filter-METAGENOME_mapped.sort", stem, fixed = TRUE)) & !fid %in% fastq_ids_toignore
stopifnot(sum(keep) == 974, !anyDuplicated(fid[keep]), all(fid[keep] %in% depth$fastq_id))
C = as.matrix(cm[, tm_cols[keep]]); rownames(C) = cm$Genome; colnames(C) = fid[keep]
seqbp = depth$bp[match(colnames(C), depth$fastq_id)]; stopifnot(!anyNA(seqbp), all(seqbp > 0))
C_norm = sweep(C, 2, seqbp, "/") * 1e6                     # trimmed mean coverage per bp sequenced (x 1e6)

# ---- traits ----
tr = fread(file.path(data_dir, "bins2traits_final.txt"), sep = "\t", quote = "", check.names = FALSE, data.table = FALSE)
tax_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")
trait_cols = setdiff(names(tr), c("id", tax_cols))
Tm = as.matrix(tr[match(rownames(C), tr$id), trait_cols]); stopifnot(!anyNA(Tm), length(trait_cols) == 236)

# ---- fastq x trait (sum over genomes) ----
FT = crossprod(C_norm, Tm)
fwrite(data.frame(fastq = rownames(FT), FT, check.names = FALSE), file.path(cmp_dir, "fastq2traits_covweighted.txt"), sep = "\t", quote = FALSE)
message(sprintf("wrote results/archive/fastq2traits_comparison/fastq2traits_covweighted.txt: %d fastqs x %d traits", nrow(FT), ncol(FT)))

# =====================================================================================================================
# comparison with make_fastq2traits.R
# CWM (make_fastq2traits.R):  sum_g p_g * trait_g, p = relative abundance within mapped reads (sums to 1)
# covweighted (this script):  sum_g c_g * trait_g, c = trimmed mean coverage / bp * 1e6
#                          =  S * sum_g (c_g / S) * trait_g,  S = sum_g c_g  (total normalized coverage of the fastq)
# so covweighted = S x (a coverage-weighted mean). Two things separate it from the CWM:
#   (1) the factor S, the same for every trait of a fastq (how much of the fastq the 6,216 genomes cover per bp sequenced);
#   (2) coverage vs relative-abundance weights: CoverM relative abundance ~ reads, coverage ~ reads / genome length, so
#       coverage weights favour small genomes relative to the CWM weights.
# =====================================================================================================================
cw = fread(file.path(data_dir, "fastq2traits.txt"), sep = "\t", quote = "", check.names = FALSE, data.table = FALSE)
cw = cw[cw$use == "TRUE", ]; rownames(cw) = cw$fastq_id
common = intersect(rownames(FT), rownames(cw)); stopifnot(length(common) == 974)
X = as.matrix(cw[common, trait_cols])                       # CWM, relative-abundance weights
Y = FT[common, trait_cols]                                  # coverage-weighted sum
S = colSums(C_norm)[common]
Z = Y / S                                                   # coverage-weighted mean (removes S)

pear = function(a, b) if (sd(a) > 0 && sd(b) > 0) cor(a, b) else NA
spear = function(a, b) if (sd(a) > 0 && sd(b) > 0) cor(a, b, method = "spearman") else NA
binary = apply(Tm, 2, function(x) all(x %in% c(0, 1)))
agree = data.frame(trait = trait_cols, type = ifelse(binary, "0/1", "count"),
                   spearman_cwm_vs_covweighted = sapply(trait_cols, function(t) spear(X[, t], Y[, t])),
                   spearman_cwm_vs_covweighted_mean = sapply(trait_cols, function(t) spear(X[, t], Z[, t])),
                   pearson_cwm_vs_covweighted_mean = sapply(trait_cols, function(t) pear(X[, t], Z[, t])),
                   mean_cwm = colMeans(X), mean_covweighted_mean = colMeans(Z), row.names = NULL)
agree$ratio_covweighted_mean_to_cwm = agree$mean_covweighted_mean / agree$mean_cwm
fwrite(agree, file.path(cmp_dir, "trait_agreement.tsv"), sep = "\t", quote = FALSE)

# per-fastq profile agreement (traits standardized across fastqs, then correlated within each fastq)
zs = function(M) { M = scale(M); M[, colSums(is.na(M)) == 0] }
Xs = zs(X); Ys = zs(Y); Zs = zs(Z); k = intersect(intersect(colnames(Xs), colnames(Ys)), colnames(Zs))
prof = data.frame(fastq = common, S = S,
                  r_profile_cwm_vs_covweighted = sapply(seq_along(common), function(i) cor(Xs[i, k], Ys[i, k])),
                  r_profile_cwm_vs_covweighted_mean = sapply(seq_along(common), function(i) cor(Xs[i, k], Zs[i, k])))
prof = merge(prof, cw[, c("fastq_id", "sample", "project", "percent_reads_mapped")], by.x = "fastq", by.y = "fastq_id")
fwrite(prof, file.path(cmp_dir, "fastq_agreement.tsv"), sep = "\t", quote = FALSE)

# how much of each covweighted trait's variation across fastqs is the per-fastq factor S
logvar = sapply(trait_cols, function(t) { y = Y[, t]; ok = y > 0; if (sum(ok) < 10) return(NA)
  summary(lm(log(y[ok]) ~ log(S[ok])))$r.squared })
agree$r2_log_covweighted_on_log_S = logvar
fwrite(agree, file.path(cmp_dir, "trait_agreement.tsv"), sep = "\t", quote = FALSE)

q = function(x) sprintf("median %.2f (IQR %.2f-%.2f)", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
cat("\nfastqs compared:", length(common), "| traits:", length(trait_cols), "\n")
cat("per-trait Spearman, CWM vs coverage-weighted sum :", q(agree$spearman_cwm_vs_covweighted), "\n")
cat("per-trait Spearman, CWM vs coverage-weighted mean:", q(agree$spearman_cwm_vs_covweighted_mean), "\n")
cat("R2 of log(covweighted) on log(S) per trait      :", q(agree$r2_log_covweighted_on_log_S), "\n")
cat("S (total normalized coverage) across fastqs     :", sprintf("median %.3g, 5-95%% %.3g-%.3g (%.0f-fold)", median(S), quantile(S, .05), quantile(S, .95), quantile(S, .95) / quantile(S, .05)), "; Spearman with % reads mapped:",
    round(cor(prof$S, prof$percent_reads_mapped, method = "spearman"), 2), "\n")
cat("S range by project:\n"); print(aggregate(S ~ project, prof, function(x) signif(c(median = median(x), min = min(x), max = max(x)), 2)))
cat("per-fastq profile r, CWM vs covweighted sum     :", q(prof$r_profile_cwm_vs_covweighted), "\n")
cat("per-fastq profile r, CWM vs covweighted mean    :", q(prof$r_profile_cwm_vs_covweighted_mean), "\n")
cat("ratio of trait means (covweighted mean / CWM)   :", q(agree$ratio_covweighted_mean_to_cwm), "\n")
cat("\nlowest agreement (CWM vs covweighted mean):\n")
print(head(agree[order(agree$spearman_cwm_vs_covweighted_mean), c("trait", "type", "spearman_cwm_vs_covweighted", "spearman_cwm_vs_covweighted_mean", "ratio_covweighted_mean_to_cwm")], 10), row.names = FALSE, digits = 2)

# ---- figures ----
long = rbind(data.frame(comparison = "CWM vs coverage-weighted sum (original)", r = agree$spearman_cwm_vs_covweighted),
             data.frame(comparison = "CWM vs coverage-weighted mean (sum / S)", r = agree$spearman_cwm_vs_covweighted_mean))
p1 = ggplot(long, aes(r)) + geom_histogram(binwidth = 0.025, fill = "#2a78d6", colour = "white", linewidth = 0.2) +
  facet_wrap(~ comparison, ncol = 1) + coord_cartesian(xlim = c(min(long$r, na.rm = TRUE), 1)) +
  labs(x = "Spearman correlation across 974 fastqs, per trait", y = "Traits",
       title = "Agreement of the two fastq x trait matrices, per trait") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#f2f1ee", colour = NA))
ggsave(file.path(cmp_dir, "trait_agreement_hist.png"), p1, width = 7, height = 5.5, dpi = 300)

ex = c("Resource Acquisition:Substrate uptake:aromatic acid transport", trait_cols[which.min(agree$spearman_cwm_vs_covweighted_mean)])
sc = do.call(rbind, lapply(ex, function(t) rbind(
  data.frame(trait = t, panel = "coverage-weighted sum (original)", x = X[, t], y = Y[, t], project = cw[common, "project"]),
  data.frame(trait = t, panel = "coverage-weighted mean (sum / S)", x = X[, t], y = Z[, t], project = cw[common, "project"]))))
sc$trait = factor(sub(".*:", "", sc$trait), levels = unique(sub(".*:", "", ex)))
p2 = ggplot(sc, aes(x, y)) + geom_point(size = 0.8, alpha = 0.5, colour = "#2a78d6") +
  facet_wrap(trait ~ panel, scales = "free", ncol = 2) +
  labs(x = "CWM, relative-abundance weights (make_fastq2traits.R)", y = "Coverage weighting (make_fastq2traits_covweighting.R)",
       title = "Aromatic acid transport and the least concordant trait") +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#f2f1ee", colour = NA))
ggsave(file.path(cmp_dir, "example_traits_scatter.png"), p2, width = 8, height = 7, dpi = 300)
