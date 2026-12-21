### Shared helpers for the genome_traits scripts: config reading, trait-rule evaluation, readers.
suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(tidyr); library(readr); library(stringr)
})

# ---- config --------------------------------------------------------------------------------------------------------
# Reads the YAML config. Relative paths are resolved against the config file's folder.
read_config <- function(path) {
  cfg = yaml::read_yaml(path)
  base = dirname(normalizePath(path))
  resolve = function(x, key) {
    if (is.list(x)) return(Map(resolve, x, if (is.null(names(x))) rep(key, length(x)) else names(x)))   # unnamed list: keep parent key
    if (is.character(x) && grepl("(_file|_files|_dir)$", key) && !grepl("^(/|~)", x)) return(normalizePath(file.path(base, x), mustWork = FALSE))
    x
  }
  cfg = Map(resolve, cfg, names(cfg))
  cfg$.config_file = normalizePath(path)
  cfg
}
`%||%` <- function(a, b) if (is.null(a)) b else a

config_arg <- function() {
  a = commandArgs(trailingOnly = TRUE)
  if (length(a) < 1) stop("usage: Rscript <script>.R <config.yaml>")
  read_config(a[1])
}

genome_ids <- function(cfg) {
  g = cfg$genomes
  if (!is.null(g$ids_file)) return(sub(paste0(g$fasta_ext, "$"), "", readLines(g$ids_file)))
  sub(paste0(g$fasta_ext, "$"), "", list.files(g$fasta_dir, pattern = paste0(gsub(".", "\\.", g$fasta_ext, fixed = TRUE), "$")))
}

write_tsv_plain <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  write.table(as.data.frame(x), file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  message("wrote ", file, " (", nrow(x), " x ", ncol(x), ")")
}

read_tsv_plain <- function(file) read.table(file, header = TRUE, check.names = FALSE, quote = "", sep = "\t", comment.char = "") %>% as_tibble()

# ---- trait rules ---------------------------------------------------------------------------------------------------
# A rule defines a trait column (1/0) from other columns of the genome x feature table.
#   rule(name, expr, replace = FALSE)
#   expr uses:  any_hit(c(cols))  at least one column == 1
#               all_hit(c(cols))  all columns == 1
#               has(col)          one column == 1 (e.g. a trait defined by an earlier rule)
#   and R's | & ! to combine them. NA counts as "not 1".
#   replace = TRUE: an existing column of that name is dropped and the new one appended (it redefines a trait);
#   otherwise the column is added, or overwritten in place if it exists.
# Rules run in order, so a rule can use traits defined by earlier rules.
rule <- function(name, expr, replace = FALSE) list(name = name, expr = substitute(expr), replace = replace, env = parent.frame())

apply_rules <- function(d, rules) {
  d = as.data.frame(d, check.names = FALSE, stringsAsFactors = FALSE)
  is1 = function(col) { v = d[[col]]; !is.na(v) & v == 1 }
  need = function(cols) { m = setdiff(cols, names(d)); if (length(m)) stop("columns missing: ", paste(m, collapse = ", "), call. = FALSE) }
  env = list(
    any_hit = function(cols) { need(cols); Reduce(`|`, lapply(cols, is1)) },
    all_hit = function(cols) { need(cols); Reduce(`&`, lapply(cols, is1)) },
    has     = function(col)  { need(col); is1(col) })
  for (r in rules) {
    v = tryCatch(eval(r$expr, envir = env, enclos = r$env),
                 error = function(e) stop("rule '", r$name, "': ", conditionMessage(e), call. = FALSE))
    if (r$replace) d[[r$name]] = NULL
    d[[r$name]] = as.numeric(v)
  }
  as_tibble(d, .name_repair = "minimal")
}

# ---- readers -------------------------------------------------------------------------------------------------------
# GTDB-Tk summary file(s) -> user_genome, classification, domain..species (prefixes removed; class..genus prefixed by
# their parent ranks, as in scripts/misc.R read_gtdbtaxonomy()$taxonomy).
# id_col / classification_col: column names in the file(s); defaults are GTDB-Tk's. Any table with a GTDB-format
# lineage (d__...;p__...;...;s__...) works, e.g. Table S5 (`MAG ID`, `GTDBtk Lineage`).
read_gtdb_taxonomy <- function(files, id_col = "user_genome", classification_col = "classification") {
  ranks = c("domain", "phylum", "class", "order", "family", "genus", "species")
  bind_rows(lapply(files, function(f) readr::read_tsv(f, show_col_types = FALSE, col_types = readr::cols(.default = "c")))) %>%
    dplyr::select(user_genome = all_of(id_col), classification = all_of(classification_col)) %>%
    tidyr::separate(classification, into = ranks, sep = ";", remove = FALSE) %>%
    dplyr::mutate(across(all_of(ranks), ~ str_replace(., "d__|p__|c__|o__|f__|g__|s__", ""))) %>%
    dplyr::mutate(class = paste0(phylum, "__", class), order = paste0(class, "__", order),
                  family = paste0(order, "__", family), genus = paste0(family, "__", genus))
}
