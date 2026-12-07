### East River community microbial trait matrix keyed by SampleSiteCode (the target table for the AlphaSubsurface
### prediction tasks; github.com/NicolaFalco/AlphaSubsurface pulls the output from here)
### Input:  data/sample2traits_countpermbp.txt (default) or data/sample2traits.txt (--version=raw): sample x trait, column
###           sample, then 236 microTrait traits, one row per metagenome sample (904); written by make_fastq2traits.R
###         the ER 2018 soil table (ESS-DIVE submission, 438 soil samples keyed by SampleSiteCode and IGSN):
###           /Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/ESSDIVE-submission/ER_2018_NEON_soil-physical-chemical-measurements.csv
###         /Users/ukaraoz/Work/EastRiver/synthesis/ersynthesis_metadata.xlsx (sheet ersynthesis_metadata: sample -> IGSN)
### Output: results/er_community_traits/ER_community_microbial_traits_countpermbp.csv (or ER_community_microbial_traits.csv
###           for --version=raw): comma-separated, SampleSiteCode then the kept traits, one row per sample (904), in the
###           order of the input; trait names containing commas are quoted; values copied as text, unchanged
###         the same name with .source.json: input file and its commit, soil table and MD5, counts, the dropped traits
### SampleSiteCode: the ER 2018 soil metagenomes (project brodie-neon-Gs0149986) are named <SampleSiteCode>-SC-SDNA, e.g.
###   285-ER18-SC-SDNA for soil sample 285-ER18. When that prefix is a SampleSiteCode of the soil table the sample gets that
###   code (250 samples); every other sample (other East River synthesis projects) keeps its sample name as SampleSiteCode.
###   Every name match is checked on IGSN (metadata IGSN of the sample = soil-table IGSN of the code); the script stops on
###   any disagreement.
### Traits dropped: those that are 0 in every sample, and redundant traits whose values equal those of an earlier trait in
###   every sample (mostly one gene set listed under several branches of the microTrait hierarchy, e.g. heat shock proteins
###   under General and under temperature:high); the first trait of each identical group is kept.
### Usage: Rscript scripts/make_er_community_traits.R [--version=raw|countpermbp]
suppressPackageStartupMessages({ library(data.table); library(readxl); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
soil_csv = "/Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/ESSDIVE-submission/ER_2018_NEON_soil-physical-chemical-measurements.csv"
metadata_xlsx = "/Users/ukaraoz/Work/EastRiver/synthesis/ersynthesis_metadata.xlsx"
version = "countpermbp"
args = commandArgs(trailingOnly = TRUE)
if (any(grepl("^--version=", args))) version = sub("^--version=", "", grep("^--version=", args, value = TRUE)[1])
stopifnot(version %in% c("raw", "countpermbp"))
suffix = if (version == "countpermbp") "_countpermbp" else ""
input = file.path("data", paste0("sample2traits", suffix, ".txt"))
out_dir = file.path(repo, "results", "er_community_traits")
out = file.path(out_dir, paste0("ER_community_microbial_traits", suffix, ".csv"))
out_meta = sub("\\.csv$", ".source.json", out)

# sample x trait matrix, as text
st = fread(file.path(repo, input), sep = "\t", quote = "", check.names = FALSE, colClasses = "character", data.table = FALSE)
stopifnot(names(st)[1] == "sample", !anyDuplicated(st$sample))
traits = names(st)[-1]
V = as.matrix(st[, traits]); X = matrix(as.numeric(V), nrow(V))
stopifnot(!anyNA(X))

# SampleSiteCode: <code>-SC-SDNA -> code when code is in the soil table
soil = fread(soil_csv, colClasses = "character", data.table = FALSE)
stopifnot(names(soil)[1] == "SampleSiteCode", !anyDuplicated(soil$SampleSiteCode))
prefix = sub("^(\\d{3}-ER18)-SC-SDNA$", "\\1", st$sample)
matched = prefix != st$sample & prefix %in% soil$SampleSiteCode
stopifnot(!anyDuplicated(prefix[matched]))
code = ifelse(matched, prefix, st$sample)
stopifnot(!anyDuplicated(code))

# IGSN check of every name match
md = as.data.frame(read_excel(metadata_xlsx, sheet = "ersynthesis_metadata"))[, c("sample", "IGSN")]
md = md[!is.na(md$sample) & !is.na(md$IGSN), ]
igsn = trimws(as.character(md$IGSN[match(st$sample[matched], md$sample)]))
code_by_igsn = soil$SampleSiteCode[match(igsn, trimws(soil$IGSN))]
bad = which(is.na(code_by_igsn) | code_by_igsn != code[matched])
if (length(bad)) stop("IGSN check failed for ", length(bad), " samples: ", paste(st$sample[matched][head(bad)], collapse = ", "))

# drop all-zero traits, then traits identical to an earlier kept trait
nonzero = colSums(X != 0) > 0
dropped_zero = traits[!nonzero]
keep = which(nonzero)
dup = duplicated(t(X[, keep, drop = FALSE]))
key = apply(X[, keep, drop = FALSE], 2, paste, collapse = ",")
redundant = setNames(as.list(traits[keep][match(key[dup], key)]), traits[keep][dup])
keep = keep[!dup]

dir.create(out_dir, showWarnings = FALSE)
res = data.frame(SampleSiteCode = code, V[, keep, drop = FALSE], check.names = FALSE)
fwrite(res, out, sep = ",", quote = "auto", eol = "\n")
commit = system2("git", c("-C", repo, "log", "-1", "--format=%H", "--", input), stdout = TRUE)
meta = list(input = input, input_commit = commit, version = version,
            soil_table = soil_csv, soil_table_md5 = unname(tools::md5sum(soil_csv)), metadata = metadata_xlsx,
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_samples = nrow(res), n_source_traits = length(traits), n_soil_samples = nrow(soil),
            n_matched_soil_samples = sum(matched), igsn_checked = TRUE, n_traits = length(keep),
            dropped_zero_sum_traits = dropped_zero, dropped_redundant_traits = redundant)
write_json(meta, out_meta, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%s: %d samples x %d traits\n", input, nrow(st), length(traits)))
cat(sprintf("%d samples matched to a soil SampleSiteCode (IGSN check passed); the other %d keyed by sample name\n", sum(matched), nrow(st) - sum(matched)))
cat(sprintf("Dropped %d all-zero and %d redundant traits; kept %d\nWrote %s\nWrote %s\n", length(dropped_zero), length(redundant), length(keep), out, out_meta))
