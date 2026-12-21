### Step 3b: form I vs form II CoxL (large subunit of Mo-Cu CO dehydrogenase) by the active-site motif.
### The KEGG coxL model (K03520) and the Diamond et al. coxL_v2 model both hit form I CoxL (CO dehydrogenase; motif
### AYxCSFR) and form II CoxL-like proteins (function unknown, not CO oxidation; motif AYxGAGR) as well as other
### molybdopterin enzymes of the same family (neither motif) (King & Weber 2007, Nat Rev Microbiol 5:107).
### Only form I is evidence for aerobic CO oxidation.
###   input   additional_hmms.domtblout_dir   per-genome domtblout of the additional HMMs (step 2)
###           <microtrait.per_genome_dir>/<id>.prodigal.faa (step 1)
###   output  <coxl_forms.out_dir>/coxl_proteins.tsv   per protein hit: genome, protein, models, length, form (I/II/none)
###           <coxl_forms.out_dir>/coxl_genome_calls.tsv  per genome: n_form1, n_form2, n_none
### Hits: every protein above the trusted cutoff of either model (hmmsearch --cut_tc, step 2). Unlike step 3 there is no
### HMM-coverage filter and no best-model assignment: the active-site motif is the evidence. (With step 3's 80% coverage
### filter, 355 form I proteins in 330 genomes were lost, half of them full length (>= 700 aa) with the hit split into
### several domains, the rest gene fragments with the motif intact; 166 genomes lost all their form I.)
### Used by step 4 (coxl_form1 -> "CO oxidation:aerobic (form I CoxL)").
### Usage: Rscript 03b_coxl_forms.R <config.yaml>
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R"))
cfg = config_arg(); a = cfg$additional_hmms; x = cfg$coxl_forms
models = x$models %||% c("K03520", "coxL_v2")
m1 = x$form1_motif %||% "AY.CSFR"; m2 = x$form2_motif %||% "AY.GAGR"

files = list.files(a$domtblout_dir, pattern = paste0(gsub(".", "\\.", a$domtblout_suffix, fixed = TRUE), "$"), full.names = TRUE)
if (!length(files)) stop("no *", a$domtblout_suffix, " files in ", a$domtblout_dir)
res = parallel::mclapply(files, function(f) {
  id = sub(a$domtblout_suffix, "", basename(f), fixed = TRUE)
  # domtblout columns 1 (target = protein) and 4 (query = HMM name)
  l = grep("^#", readLines(f), value = TRUE, invert = TRUE)
  w = strsplit(l, " +")
  d = data.frame(gene_name = vapply(w, `[`, "", 1), hmm_name = vapply(w, `[`, "", 4))
  d = d[d$hmm_name %in% models, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  hits = d %>% dplyr::group_by(gene_name) %>% dplyr::summarise(models = paste(sort(unique(hmm_name)), collapse = ","), .groups = "drop")
  faa = file.path(cfg$microtrait$per_genome_dir, paste0(id, ".prodigal.faa"))
  if (!file.exists(faa)) stop("missing ", faa)
  s = Biostrings::readAAStringSet(faa); names(s) = sub(" .*", "", names(s))
  miss = setdiff(hits$gene_name, names(s)); if (length(miss)) stop(id, ": proteins not in ", faa, ": ", paste(head(miss), collapse = " "))
  seq = as.character(s[hits$gene_name])
  tibble(genome = id, protein = hits$gene_name, models = hits$models, length = nchar(seq),
         form = ifelse(grepl(m1, seq), "I", ifelse(grepl(m2, seq), "II", "none")))
}, mc.cores = a$ncores %||% 1)
bad = vapply(res, inherits, NA, "try-error"); if (any(bad)) stop(res[[which(bad)[1]]])
p = dplyr::bind_rows(res)
write_tsv_plain(p, file.path(x$out_dir, "coxl_proteins.tsv"))
g = p %>% dplyr::group_by(genome) %>%
  dplyr::summarise(n_form1 = sum(form == "I"), n_form2 = sum(form == "II"), n_none = sum(form == "none"), .groups = "drop")
write_tsv_plain(g, file.path(x$out_dir, "coxl_genome_calls.tsv"))
message(sprintf("%d CoxL hits in %d genomes: form I %d, form II %d, neither %d; genomes with form I: %d",
                nrow(p), nrow(g), sum(p$form == "I"), sum(p$form == "II"), sum(p$form == "none"), sum(g$n_form1 > 0)))
