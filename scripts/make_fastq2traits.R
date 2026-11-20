### Community (fastq) x trait matrix from genome abundances and genome traits
### Input:  data/ER_allgenomes_allsample_coverm.txt (CoverM genome mode: per fastq "Relative Abundance (%)" for the 6,216
###           dereplicated genomes plus an "unmapped" row)
###         data/bins2traits_final.txt (genomes x traits: id, 8 taxonomy columns, 236 trait columns; written by
###           prepare_analysis_inputs_traits.R)
###         data/fastq2metadata.tsv (fastq_id -> sample, project, use)
### Output: data/fastq2traits.txt: one row per CoverM fastq column (986), columns coverm_id, fastq_id, sample, project, use
###           (TRUE for the 977 fastqs used in the analyses), percent_reads_mapped,
###           then the 236 traits in the order of bins2traits_final.txt
### Each fastq is represented by the abundance-weighted mean of its genomes' trait values (community-weighted mean):
###   trait[fastq] = sum over genomes g of w[g, fastq] * trait[g],  w = relative abundance within mapped reads / 100
### (weights sum to 1 in every fastq). For a 0/1 trait this is the fraction of the mapped community that carries the trait;
### for the count-valued traits (e.g. number of transporter or CAZyme families) it is the abundance-weighted mean count
### per genome. Set binarize = TRUE to first turn every trait into presence (value >= 1), so all columns are fractions.
### percent_reads_mapped = 100 - unmapped (%): the share of the fastq the weighted mean describes.
suppressPackageStartupMessages({ library(data.table) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(repo, "data")
binarize = FALSE
out_file = file.path(data_dir, if (binarize) "fastq2traits_binarized.txt" else "fastq2traits.txt")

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
if (binarize) Tm = (Tm >= 1) * 1

# fastq x trait = t(W) %*% traits
FT = crossprod(W, Tm)                                    # fastqs x traits

# fastq annotation (mi from above)
out = data.frame(coverm_id = coverm_id, fastq_id = fastq_id, sample = m$sample[mi], project = m$project[mi], use = m$use[mi],
                 percent_reads_mapped = round(100 - unname(unmapped), 4), FT, check.names = FALSE)
fwrite(out, out_file, sep = "\t", quote = FALSE)

# checks: binary traits lie in [0, 1]; a trait carried by every genome would be 1 everywhere
bin = apply(Tm, 2, function(x) all(x %in% c(0, 1)))
stopifnot(all(FT[, bin] >= -1e-12 & FT[, bin] <= 1 + 1e-12))
message(sprintf("wrote %s: %d fastqs x %d traits (%d 0/1 traits as fractions of the community, %d count traits as weighted mean counts); %d fastqs with use = TRUE",
                out_file, nrow(FT), ncol(FT), sum(bin), sum(!bin), sum(out$use == "TRUE")))
