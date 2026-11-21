### Community (fastq) x trait matrix from genome abundances and genome traits
### Input:  data/ER_allgenomes_allsample_coverm.txt (CoverM genome mode: per fastq "Relative Abundance (%)" for the 6,216
###           dereplicated genomes plus an "unmapped" row)
###         data/bins2traits_final.txt (genomes x traits: id, 8 taxonomy columns, 236 trait columns; written by
###           prepare_analysis_inputs_traits.R)
###         data/fastq2metadata.tsv (fastq_id -> sample, project, use)
### Output: data/fastq2traits.txt: wide matrix, fastq x trait: one row per fastq used in the analyses (use = TRUE, 977),
###           column fastq_id, then the 236 traits in the order of bins2traits_final.txt. The 9 duplicated-name copies
###           (use = FALSE) are left out.
###         with_metadata = TRUE (--with_metadata) also writes data/fastq2traits_annotated.txt: the same rows with coverm_id,
###           sample, project, percent_reads_mapped before the traits
### Each fastq is represented by the abundance-weighted mean of its genomes' trait values (community-weighted mean):
###   trait[fastq] = sum over genomes g of w[g, fastq] * trait[g],  w = relative abundance within mapped reads / 100
### (weights sum to 1 in every fastq). For a 0/1 trait this is the fraction of the mapped community that carries the trait;
### for the count-valued traits (e.g. number of transporter or CAZyme families) it is the abundance-weighted mean count
### per genome. Set binarize = TRUE to first turn every trait into presence (value >= 1), so all columns are fractions.
### Weights: CoverM relative abundance is proportional to mean coverage (= mapped bases / genome length), so genomes count by
### copies (~cells), not by share of the DNA.
### Option count_per_mbp = TRUE: divide the count traits by genome size (Mbp) before weighting, so they become families per
### Mbp and are not inflated in communities of large-genome organisms (0/1 traits unchanged). Genome size from
### data/pooled_bins_checkm.tsv: genome_size = "estimated" (assembled length / (completeness / 100); default) or "assembled"
### (assembled length). Outputs get the suffix _countpermbp. Not combined with binarize.
### percent_reads_mapped = 100 - unmapped (%): the share of the fastq the weighted mean describes.
###
### Per sample (several samples were sequenced in more than one fastq: 70, e.g. 9 NEON, 60 banfield-plant_types):
### Output: data/sample2relabundance.txt: genomes x samples, relative abundance within mapped reads (%), one column per
###           sample (sample names are unique across projects)
###         data/sample2traits.txt: wide matrix, sample x trait: column sample, then the 236 traits
###         with_metadata = TRUE also writes data/sample2traits_annotated.txt: sample, project, n_fastqs, fastq_ids,
###           fastq_bp, mapped_bp, percent_reads_mapped, then the 236 traits
### Output names get the suffix _binarized / _countpermbp before _annotated when those options are set.
### Only fastqs with use = TRUE and a sample in fastq2metadata.tsv (974; 3 fastqs have no metadata). The runs of a sample
### are pooled as if their reads had been mapped together: each fastq is weighted by its mapped bp
### (fastq_bp x percent_reads_mapped / 100),
###   relabundance[g, sample] = sum_r mapped_bp[r] * relabundance[g, r] / sum_r mapped_bp[r]
### The trait CWM is linear in the weights, so sample traits = the same mapped-bp-weighted mean of the fastq rows (checked).
suppressPackageStartupMessages({ library(data.table) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(repo, "data")
binarize = FALSE
count_per_mbp = FALSE
genome_size = "estimated"                               # "estimated" or "assembled"; used when count_per_mbp = TRUE
with_metadata = FALSE                                   # also write *_annotated.txt with the fastq / sample information
# command line overrides: Rscript make_fastq2traits.R [--binarize] [--count_per_mbp] [--genome_size=assembled] [--with_metadata]
args = commandArgs(trailingOnly = TRUE)
if ("--with_metadata" %in% args) with_metadata = TRUE
if ("--binarize" %in% args) binarize = TRUE
if ("--count_per_mbp" %in% args) count_per_mbp = TRUE
if (any(grepl("^--genome_size=", args))) genome_size = sub("^--genome_size=", "", grep("^--genome_size=", args, value = TRUE)[1])
stopifnot(!(binarize && count_per_mbp), genome_size %in% c("estimated", "assembled"))
suffix = if (binarize) "_binarized" else if (count_per_mbp) "_countpermbp" else ""

# genome relative abundance per fastq (CoverM), as genomes x fastqs
cm = fread(file.path(data_dir, "ER_allgenomes_allsample_coverm.txt"), sep = "\t", quote = "", check.names = FALSE, data.table = FALSE)
ra_cols = grep(" Relative Abundance \\(%\\)$", names(cm), value = TRUE)
m = read.delim(file.path(data_dir, "fastq2metadata.tsv"), check.names = FALSE, quote = "", colClasses = "character")
mi = match(ra_cols, m$column)                           # metadata "column" = CoverM column name
stopifnot(!anyNA(mi))
fastq_id = m$fastq_id[mi]                               # suffixes .anqdpht_mapped.sort / .filter-METAGENOME_mapped.sort dropped
# 9 fastqs were mapped twice (raw reads, use = FALSE; filtered reads, use = TRUE), so fastq_id is not unique: rows are
# keyed by coverm_id (the CoverM column name without " Relative Abundance (%)")
coverm_id = sub(" Relative Abundance \\(%\\)$", "", ra_cols)
stopifnot(length(ra_cols) == 986, !anyDuplicated(coverm_id), sum(duplicated(fastq_id)) == 9, sum(cm$Genome == "unmapped") == 1)
unmapped = unlist(cm[cm$Genome == "unmapped", ra_cols])
A = as.matrix(cm[cm$Genome != "unmapped", ra_cols]); rownames(A) = cm$Genome[cm$Genome != "unmapped"]; colnames(A) = coverm_id
stopifnot(nrow(A) == 6216, !anyNA(A), all(colSums(A) > 0))
W = sweep(A, 2, colSums(A), "/")                      # within-mapped weights; each column sums to 1

# genome traits, in the same genome order
tr = fread(file.path(data_dir, "bins2traits_final.txt"), sep = "\t", quote = "", check.names = FALSE, data.table = FALSE)
tax_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")
trait_cols = setdiff(names(tr), c("id", tax_cols))
stopifnot(length(trait_cols) == 236, all(rownames(A) %in% tr$id))
Tm = as.matrix(tr[match(rownames(A), tr$id), trait_cols]); rownames(Tm) = rownames(A)
stopifnot(!anyNA(Tm))
bin = apply(Tm, 2, function(x) all(x %in% c(0, 1)))      # 0/1 traits; the others are counts
if (binarize) Tm = (Tm >= 1) * 1
if (count_per_mbp) {
  ck = read.delim(file.path(data_dir, "pooled_bins_checkm.tsv"), quote = "", check.names = FALSE, colClasses = c(genome = "character"))
  ck = ck[match(rownames(Tm), ck$genome), ]
  stopifnot(!anyNA(ck$length), all(ck$length > 0), all(ck$completeness > 0))
  size_mbp = ck$length / 1e6 * if (genome_size == "estimated") 100 / ck$completeness else 1
  Tm[, !bin] = Tm[, !bin] / size_mbp
  message(sprintf("count traits per Mbp of %s genome size (median %.2f Mbp, range %.2f-%.2f)", genome_size,
                  median(size_mbp), min(size_mbp), max(size_mbp)))
}

# fastq x trait = t(W) %*% traits
FT = crossprod(W, Tm)                                    # fastqs x traits

# checks: binary traits lie in [0, 1]
stopifnot(all(FT[, bin] >= -1e-12 & FT[, bin] <= 1 + 1e-12))

# fastq x trait output: fastqs with use = TRUE, keyed by fastq_id (unique among them)
uf = which(m$use[mi] == "TRUE"); stopifnot(length(uf) == 977, !anyDuplicated(fastq_id[uf]))
out_file = file.path(data_dir, paste0("fastq2traits", suffix, ".txt"))
fwrite(data.frame(fastq_id = fastq_id[uf], FT[uf, , drop = FALSE], check.names = FALSE), out_file, sep = "\t", quote = FALSE)
if (with_metadata)
  fwrite(data.frame(fastq_id = fastq_id[uf], coverm_id = coverm_id[uf], sample = m$sample[mi][uf], project = m$project[mi][uf],
                    percent_reads_mapped = round(100 - unname(unmapped[uf]), 4), FT[uf, , drop = FALSE], check.names = FALSE),
         file.path(data_dir, paste0("fastq2traits", suffix, "_annotated.txt")), sep = "\t", quote = FALSE)
message(sprintf("wrote %s%s: %d fastqs x %d traits (%d 0/1 traits as fractions of the community, %d count traits as weighted mean counts%s)",
                out_file, if (with_metadata) " (+ _annotated)" else "", length(uf), ncol(FT), sum(bin), sum(!bin), if (count_per_mbp) " per Mbp" else ""))

# ---- per sample: pool the fastqs of a sample, weighted by mapped bp ----
u = which(m$use[mi] == "TRUE" & !is.na(m$sample[mi]) & nzchar(m$sample[mi]))
bp = suppressWarnings(as.numeric(m$fastq_bp[mi]))
stopifnot(length(u) == 974, all(is.finite(bp[u]) & bp[u] > 0))
mapped_bp = bp * (100 - unname(unmapped)) / 100
key = m$sample[mi]                                      # sample names are unique across projects
stopifnot(all(tapply(m$project[mi][u], key[u], function(x) length(unique(x))) == 1))
keys = unique(key[u])
S = matrix(0, nrow = length(coverm_id), ncol = length(keys), dimnames = list(coverm_id, keys))   # fastq -> sample weights
for (k in keys) { r = u[key[u] == k]; S[r, k] = mapped_bp[r] / sum(mapped_bp[r]) }
stopifnot(all(abs(colSums(S) - 1) < 1e-12))
RA_s = 100 * W %*% S                                     # genomes x samples, % within mapped; each column sums to 100
ST = crossprod(S, FT)                                    # samples x traits: weighted mean of the fastq rows
stopifnot(max(abs(ST - crossprod(RA_s / 100, Tm))) < 1e-9, all(abs(colSums(RA_s) - 100) < 1e-8))

fwrite(data.frame(genome = rownames(RA_s), RA_s, check.names = FALSE),
       file.path(data_dir, "sample2relabundance.txt"), sep = "\t", quote = FALSE)
info = do.call(rbind, lapply(keys, function(k) { r = u[key[u] == k]
  data.frame(sample = m$sample[mi][r[1]], project = m$project[mi][r[1]], n_fastqs = length(r),
             fastq_ids = paste(fastq_id[r], collapse = ","), fastq_bp = sum(bp[r]), mapped_bp = round(sum(mapped_bp[r])),
             percent_reads_mapped = round(100 * sum(mapped_bp[r]) / sum(bp[r]), 4)) }))
stopifnot(identical(info$sample, rownames(ST)))
fwrite(data.frame(sample = info$sample, ST, check.names = FALSE), file.path(data_dir, paste0("sample2traits", suffix, ".txt")),
       sep = "\t", quote = FALSE)
if (with_metadata)
  fwrite(data.frame(info, ST, check.names = FALSE), file.path(data_dir, paste0("sample2traits", suffix, "_annotated.txt")),
         sep = "\t", quote = FALSE)
message(sprintf("wrote data/sample2relabundance.txt (%d genomes x %d samples) and data/sample2traits%s.txt%s; %d samples pooled from >1 fastq",
                nrow(RA_s), ncol(RA_s), suffix, if (with_metadata) " (+ _annotated)" else "", sum(info$n_fastqs > 1)))
print(table(project = info$project, n_fastqs = info$n_fastqs))
