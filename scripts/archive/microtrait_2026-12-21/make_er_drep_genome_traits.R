### Genome x trait matrix of the 6,216 dereplicated (dRep) East River genomes: the genomes whose abundances make the
### community trait tables (make_fastq2traits.R, make_er_community_traits.R)
### Input:  data/bins2traits_final.txt: 12,898 genomes x (id, GTDB classification, domain .. species, 236 microTrait and
###           additional-HMM traits); written by prepare_analysis_inputs_traits.R
###         data/microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity1.txt: per-genome microTrait
###           predictions mingentime (minimum generation time, h, from codon usage bias) and optimumT (optimum growth
###           temperature, C)
###         data/pooled_bins_checkm.tsv: completeness and contamination (%) of the 12,898 genomes
###         data/sample2relabundance.txt: the 6,216 dRep genomes (rows) and their abundances in the 904 samples
### Output: results/er_genome_traits/ER_drep_genome_traits.tsv: tab-separated, one row per dRep genome, in the order of
###           sample2relabundance.txt: genome, the 8 taxonomy columns of bins2traits_final.txt (classification, domain,
###           phylum .. species), completeness, contamination, the 236 traits, then mingentime_h and optimumT_C (values copied
###           as text, unchanged)
###         the same name with .source.json: inputs and commits, counts
### mingentime_h is the prediction as is: a few genomes have implausible values (11 over 100 h, up to 1.4e20 h), which the
###   community tables leave out (make_er_community_traits.R --max_mgt); filter them here the same way when using the column.
### Usage: Rscript scripts/make_er_drep_genome_traits.R
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
traits_file = "data/bins2traits_final.txt"
mt_file = "data/microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity1.txt"
checkm_file = "data/pooled_bins_checkm.tsv"
abund_file = "data/sample2relabundance.txt"
out = file.path(repo, "results", "er_genome_traits", "ER_drep_genome_traits.tsv")

bt = fread(file.path(repo, traits_file), sep = "\t", quote = "", colClasses = "character", check.names = FALSE, data.table = FALSE)
tax = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")
stopifnot(names(bt)[1] == "id", identical(names(bt)[2:9], tax), !anyDuplicated(bt$id))
mt = fread(file.path(repo, mt_file), sep = "\t", quote = "", select = c("id", "mingentime", "optimumT"),
           colClasses = "character", data.table = FALSE)
stopifnot(!anyDuplicated(mt$id))
drep = fread(file.path(repo, abund_file), sep = "\t", quote = "", select = 1, colClasses = "character", data.table = FALSE)[[1]]
ck = fread(file.path(repo, checkm_file), sep = "\t", quote = "", select = c("genome", "completeness", "contamination"),
           colClasses = "character", data.table = FALSE)
stopifnot(!anyDuplicated(ck$genome))
stopifnot(!anyDuplicated(drep), all(drep %in% bt$id), all(drep %in% mt$id), all(drep %in% ck$genome))

b = bt[match(drep, bt$id), ]
m = mt[match(drep, mt$id), ]
c = ck[match(drep, ck$genome), ]
stopifnot(!anyNA(as.numeric(m$mingentime)), !anyNA(as.numeric(m$optimumT)),
          !anyNA(as.numeric(c$completeness)), !anyNA(as.numeric(c$contamination)))
res = data.frame(genome = drep, b[, tax], completeness = c$completeness, contamination = c$contamination, b[, -(1:9)], mingentime_h = m$mingentime, optimumT_C = m$optimumT,
                 check.names = FALSE)
dir.create(dirname(out), showWarnings = FALSE)
fwrite(res, out, sep = "\t", quote = FALSE, na = "NA", eol = "\n")

gitc = function(f) system2("git", c("-C", repo, "log", "-1", "--format=%H", "--", f), stdout = TRUE)
mg = as.numeric(m$mingentime)
meta = list(traits_file = traits_file, microtrait_file = mt_file, checkm_file = checkm_file, drep_genomes_from = abund_file,
            input_commits = list(traits_file = gitc(traits_file), microtrait_file = gitc(mt_file), checkm_file = gitc(checkm_file),
                                 abund_file = gitc(abund_file)),
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_genomes = nrow(res), n_genomes_all = nrow(bt), n_traits = ncol(bt) - 9,
            n_mingentime_over_100h = sum(mg > 100))
write_json(meta, sub("\\.tsv$", ".source.json", out), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%d dRep genomes (of %d) x %d columns; %d with mingentime > 100 h\nWrote %s\n",
            nrow(res), nrow(bt), ncol(res), sum(mg > 100), out))
