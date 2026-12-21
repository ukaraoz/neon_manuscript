### Step 1: microtrait on every genome, then genome x trait / HMM / rule matrices.
### Replaces scripts/bins_run.microtrait.R.
###   input   genomes.fasta_dir (+ fasta_ext), optionally genomes.ids_file
###   output  microtrait.per_genome_dir: <id>.microtrait.rds and, with save_tempfiles, <id>.prodigal.faa (used by step 2)
###           microtrait.tables_dir: trait_matrixatgranularity1/2/3.txt, hmm_matrix.txt, rule_matrix.txt
### Genomes with an existing .rds are skipped, so the script can be rerun after an interruption.
### Usage (Perlmutter, R env with microtrait): Rscript 01_run_microtrait.R <config.yaml>
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R"))
suppressPackageStartupMessages({ library(microtrait); library(parallel) })
cfg = config_arg(); g = cfg$genomes; mt = cfg$microtrait
dir.create(mt$per_genome_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(mt$tables_dir, recursive = TRUE, showWarnings = FALSE)

ids = genome_ids(cfg)
done = sub("\\.microtrait\\.rds$", "", list.files(mt$per_genome_dir, pattern = "\\.microtrait\\.rds$"))
todo = setdiff(ids, done)
message(sprintf("%d genomes: %d done, %d to run on %d cores", length(ids), length(intersect(ids, done)), length(todo), mt$ncores_extract))

# ---- per-genome trait extraction ----
if (length(todo)) {
  res = parallel::mclapply(todo, function(id) {
    tryCatch({
      microtrait::extract.traits(file.path(g$fasta_dir, paste0(id, g$fasta_ext)), mt$per_genome_dir,
                                 optimalT_predict = mt$optimalT_predict, save_tempfiles = mt$save_tempfiles,
                                 type = mt$type, mode = mt$mode)
      "ok"
    }, error = function(e) conditionMessage(e))
  }, mc.cores = mt$ncores_extract)
  failed = todo[unlist(res) != "ok"]
  if (length(failed)) {
    writeLines(failed, file.path(mt$tables_dir, "failed_ids.txt"))
    warning(length(failed), " genomes failed, listed in ", file.path(mt$tables_dir, "failed_ids.txt"))
  }
}

# ---- genome x trait/HMM/rule matrices ----
rds = file.path(mt$per_genome_dir, paste0(ids, ".microtrait.rds"))
rds = rds[file.exists(rds)]
message("combining ", length(rds), " genomes")
res = microtrait::make.genomeset.results(rds_files = rds, ids = sub("\\.microtrait\\.rds$", "", basename(rds)),
                                         growthrate = mt$growthrate, optimumT = mt$optimalT_predict, ncores = mt$ncores_combine)
for (o in c("trait_matrixatgranularity1", "trait_matrixatgranularity2", "trait_matrixatgranularity3", "hmm_matrix", "rule_matrix"))
  write_tsv_plain(res[[o]], file.path(mt$tables_dir, paste0(o, ".txt")))
