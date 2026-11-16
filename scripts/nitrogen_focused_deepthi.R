# make a N focused set for Deepthi's project
library(dplyr)
library(tibble)
library(tidyr)
library(stringr)

source(file.path(base, "scripts/misc.R"))
source(file.path(base, "scripts/neon_microtrait_utils.R"))

base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(base, "data")
coverage_file = file.path(data_dir, "ER_allgenomes_allsample_coverm.txt")
bins2traitshmm_megamatrix = read.table(file = file.path(data_dir, "bins2traitshmm_megamatrix.txt"), header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()

bins2traitshmm_megamatrix_denitrification = bins2traitshmm_megamatrix %>%
    dplyr::select(id, select_traitsrulesgenes$denitrification_genes) %>%
    as_tibble()

select_traitsrulesgenes = select_traitsrulesgenes()

taxonomy_file = file.path(base, "data/gtdbtk.ar53bac120.summary.tsv")
taxonomy = read_gtdbtaxonomy(taxonomy_file)$taxonomy
taxonomy_cols = colnames(taxonomy)[-1]

coverage = read_coverm_genome(coverage_file)
towrite_temp = coverage$relabundance_withinmapped %>%
    rownames_to_column(var = "genome") %>% tibble::as_tibble() %>%
    dplyr::left_join(taxonomy, by = c("genome" = "user_genome")) %>%
    dplyr::left_join(bins2traitshmm_megamatrix_denitrification, by = c("genome" = "id")) %>%
    dplyr::select(genome, taxonomy_cols, select_traitsrulesgenes$denitrification_genes, everything())


write.table(towrite_temp, 
            file = file.path(base, "results/eastriver_derepMAGs_denitrificationgenes.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)
