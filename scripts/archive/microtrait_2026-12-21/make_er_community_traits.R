### East River community microbial trait matrix keyed by SampleSiteCode (the target table for the AlphaSubsurface
### prediction tasks; github.com/NicolaFalco/AlphaSubsurface pulls the output from here)
### Input:  data/sample2traits_countpermbp.txt (default) or data/sample2traits.txt (--version=raw): sample x trait, column
###           sample, then 236 microTrait traits, one row per metagenome sample (904); written by make_fastq2traits.R
###         data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv: the ER 2018 soil table (438 soil samples keyed
###           by SampleSiteCode and IGSN), built from the raw files by make_er18_soil_table.R; same values as the ESS-DIVE
###           submission (biogeo_remote/ESSDIVE-submission/, which has CRLF line endings)
###         /Users/ukaraoz/Work/EastRiver/synthesis/ersynthesis_metadata.xlsx (sheet ersynthesis_metadata: sample -> IGSN,
###           latitude, longitude)
###         data/microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity1.txt: per-genome microTrait
###           predictions mingentime (minimum generation time, h, from codon usage bias) and optimumT (optimum growth
###           temperature, C) for the 12,898 genomes
###         data/sample2relabundance.txt: genome x sample relative abundance (%) of the 6,216 dRep genomes in the 904 samples
### Output: results/er_community_traits/ER_community_microbial_traits_countpermbp.csv (or ER_community_microbial_traits.csv
###           for --version=raw): comma-separated, SampleSiteCode, latitude, longitude (decimal degrees, from the
###           metadata sheet; NA for the 5 tas-riverwater samples without coordinates), the sample metadata columns below,
###           the kept traits, then the 4 growth rate/temperature columns; one row per sample (904), in the
###           order of the input; trait names containing commas are quoted; values copied as text, unchanged
###         the same name with .source.json: input file and its commit, soil table and MD5, counts, the dropped traits
### SampleSiteCode: the ER 2018 soil metagenomes (project brodie-neon-Gs0149986) are named <SampleSiteCode>-SC-SDNA, e.g.
###   285-ER18-SC-SDNA for soil sample 285-ER18. When that prefix is a SampleSiteCode of the soil table the sample gets that
###   code (250 samples); every other sample (other East River synthesis projects) keeps its sample name as SampleSiteCode.
###   Every name match is checked on IGSN (metadata IGSN of the sample = soil-table IGSN of the code); the script stops on
###   any disagreement.
### Sample metadata (after longitude; from the metadata sheet, the text "NA" read as missing):
###   IGSN; sampling_date (YYYY-MM-DD); depth_cm (as written in the sheet, e.g. "0-5", "30", "15-..") with depth_top_cm and
###   depth_bottom_cm parsed from it (a single depth gives top = bottom; "15-.." gives top 15, bottom NA; the 6 Mancos shale
###   samples' "50000" is not a plausible depth and gives NA for both); then the design factors, each recorded for one or
###   two projects: vegetation, vegetation_stream (banfield plant_types), meander_stream (banfield floodplain), snowpit
###   (brodie snowmelt), flooded_drained (keiluweit floodplain time series), drought_site, drought_vegetation,
###   drought_timepoint, drought_replicate (banfield drought), vegetation_type, plant_species (brodie NEON)
### Growth rate and optimum temperature (appended after the traits, the same in both versions): abundance-weighted mean and
###   median over the genomes in each sample: mgt_wmean_h, mgt_wmedian_h, ogt_wmean_C, ogt_wmedian_C. Generation times above
###   --max_mgt hours (default 100) are failed predictions (a few genomes reach 10^3-10^20 h) and are left out, with the
###   other genomes' abundances renormalized.
### Traits dropped: those that are 0 in every sample, and redundant traits whose values equal those of an earlier trait in
###   every sample (mostly one gene set listed under several branches of the microTrait hierarchy, e.g. heat shock proteins
###   under General and under temperature:high); the first trait of each identical group is kept.
### Usage: Rscript scripts/make_er_community_traits.R [--version=raw|countpermbp] [--max_mgt=100]
suppressPackageStartupMessages({ library(data.table); library(readxl); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
soil_csv = "data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv"   # relative to the repo
metadata_xlsx = "/Users/ukaraoz/Work/EastRiver/synthesis/ersynthesis_metadata.xlsx"
version = "countpermbp"
args = commandArgs(trailingOnly = TRUE)
if (any(grepl("^--version=", args))) version = sub("^--version=", "", grep("^--version=", args, value = TRUE)[1])
stopifnot(version %in% c("raw", "countpermbp"))
max_mgt = 100
if (any(grepl("^--max_mgt=", args))) max_mgt = as.numeric(sub("^--max_mgt=", "", grep("^--max_mgt=", args, value = TRUE)[1]))
genome_file = "data/microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity1.txt"
abund_file = "data/sample2relabundance.txt"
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
soil = fread(file.path(repo, soil_csv), colClasses = "character", data.table = FALSE)
stopifnot(names(soil)[1] == "SampleSiteCode", !anyDuplicated(soil$SampleSiteCode))
prefix = sub("^(\\d{3}-ER18)-SC-SDNA$", "\\1", st$sample)
matched = prefix != st$sample & prefix %in% soil$SampleSiteCode
stopifnot(!anyDuplicated(prefix[matched]))
code = ifelse(matched, prefix, st$sample)
stopifnot(!anyDuplicated(code))

# IGSN check of every name match
md_all = as.data.frame(read_excel(metadata_xlsx, sheet = "ersynthesis_metadata"))
md = md_all[!is.na(md_all$sample) & !is.na(md_all$IGSN), c("sample", "IGSN")]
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

# community growth rate and optimum temperature: genome predictions weighted by relative abundance
g = fread(file.path(repo, genome_file), sep = "\t", quote = "", select = c("id", "mingentime", "optimumT"),
          colClasses = c(id = "character"), data.table = FALSE)
a = fread(file.path(repo, abund_file), sep = "\t", quote = "", colClasses = c(genome = "character"), data.table = FALSE)
stopifnot(!anyDuplicated(g$id), all(a$genome %in% g$id), setequal(names(a)[-1], st$sample))
g = g[match(a$genome, g$id), ]
A = as.matrix(a[, st$sample]); stopifnot(!anyNA(A), !anyNA(g$mingentime), !anyNA(g$optimumT))
W = sweep(A, 2, colSums(A), "/")
wmedian = function(x, w) { o = order(x); x[o][which(cumsum(w[o]) / sum(w) >= 0.5)[1]] }
ok = g$mingentime <= max_mgt
gt = data.frame(
  mgt_wmean_h = apply(W[ok, ], 2, function(w) sum(w * g$mingentime[ok]) / sum(w)),
  mgt_wmedian_h = apply(W[ok, ], 2, function(w) wmedian(g$mingentime[ok], w)),
  ogt_wmean_C = colSums(W * g$optimumT),
  ogt_wmedian_C = apply(W, 2, function(w) wmedian(g$optimumT, w)))

dir.create(out_dir, showWarnings = FALSE)
# sample coordinates from the metadata sheet (every sample name is in it once); the ER 2018 soil samples agree with the
# soil table's Latitude/Longitude
md_all = md_all[!is.na(md_all$sample), ]
stopifnot(all(st$sample %in% md_all$sample), !anyDuplicated(md_all$sample[md_all$sample %in% st$sample]))
lat = as.numeric(md_all$latitude[match(st$sample, md_all$sample)])
lon = as.numeric(md_all$longitude[match(st$sample, md_all$sample)])
stopifnot(identical(is.na(lat), is.na(lon)), all(is.na(lat) | (lat > 38 & lat < 40 & lon > -108 & lon < -106)))
i = match(code[matched], soil$SampleSiteCode)
stopifnot(isTRUE(all.equal(lat[matched], as.numeric(soil$Latitude[i]))), isTRUE(all.equal(lon[matched], as.numeric(soil$Longitude[i]))))

# sample metadata and design factors
mrow = md_all[match(st$sample, md_all$sample), ]
txt = function(x) { x = trimws(as.character(x)); x[x %in% c("", "NA")] = NA; x }
depth = txt(mrow[["depth (cm)"]])
dpart = strsplit(ifelse(is.na(depth), "", depth), "-", fixed = TRUE)
num = function(x) suppressWarnings(as.numeric(x))
depth_top = num(vapply(dpart, function(x) if (length(x)) x[1] else NA_character_, ""))
depth_bottom = num(vapply(dpart, function(x) if (length(x) == 2) x[2] else if (length(x) == 1) x[1] else NA_character_, ""))
bad_depth = !is.na(depth_top) & depth_top > 1000
depth_top[bad_depth] = NA; depth_bottom[bad_depth] = NA
stopifnot(all(is.na(depth) | !is.na(depth_top) | bad_depth), all(depth_top <= depth_bottom, na.rm = TRUE))
date = as.Date(mrow$sampling_date)
stopifnot(all(is.na(date) | (date >= as.Date("2009-01-01") & date <= as.Date("2024-12-31"))))
design = c(vegetation = "vegetation", vegetation_stream = "vegetation_stream", meander_stream = "meander_stream",
           snowpit = "snowpit", flooded_drained = "flooded/drained", drought_site = "drought_site",
           drought_vegetation = "drought_vegetation", drought_timepoint = "drought_timepoint",
           drought_replicate = "drought_replicate", vegetation_type = "Vegetation Type", plant_species = "Plant Species")
smeta = data.frame(IGSN = txt(mrow$IGSN), sampling_date = format(date, "%Y-%m-%d"), depth_cm = depth,
                   depth_top_cm = depth_top, depth_bottom_cm = depth_bottom,
                   lapply(design, function(x) txt(mrow[[x]])), check.names = FALSE)

res = data.frame(SampleSiteCode = code, latitude = lat, longitude = lon, smeta, V[, keep, drop = FALSE], gt, check.names = FALSE)
fwrite(res, out, sep = ",", quote = "auto", eol = "\n")
gitc = function(f) system2("git", c("-C", repo, "log", "-1", "--format=%H", "--", f), stdout = TRUE)
commit = gitc(input)
meta = list(input = input, input_commit = commit, version = version,
            soil_table = soil_csv, soil_table_md5 = unname(tools::md5sum(file.path(repo, soil_csv))), metadata = metadata_xlsx,
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_samples = nrow(res), n_source_traits = length(traits), n_soil_samples = nrow(soil),
            n_matched_soil_samples = sum(matched), igsn_checked = TRUE, n_samples_with_coordinates = sum(!is.na(lat)),
            sample_metadata = list(columns = names(smeta), design_factor_source_columns = as.list(design),
              n_samples_with_value = as.list(colSums(!is.na(smeta))), implausible_depth_set_to_NA = sum(bad_depth)), n_traits = length(keep),
            dropped_zero_sum_traits = dropped_zero, dropped_redundant_traits = redundant,
            growth_temperature = list(genome_file = genome_file, genome_file_commit = gitc(genome_file),
              abundance_file = abund_file, abundance_file_commit = gitc(abund_file), n_genomes = nrow(g),
              max_mgt_h = max_mgt, dropped_mgt_genomes = setNames(as.list(g$mingentime[!ok]), g$id[!ok]),
              columns = names(gt)))
write_json(meta, out_meta, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(sprintf("%s: %d samples x %d traits\n", input, nrow(st), length(traits)))
cat(sprintf("%d samples matched to a soil SampleSiteCode (IGSN check passed); the other %d keyed by sample name\n", sum(matched), nrow(st) - sum(matched)))
cat(sprintf("Growth rate/temperature from %d genomes; %d genomes with mingentime > %g h left out\n", nrow(g), sum(!ok), max_mgt))
cat(sprintf("Dropped %d all-zero and %d redundant traits; kept %d\nWrote %s\nWrote %s\n", length(dropped_zero), length(redundant), length(keep), out, out_meta))
