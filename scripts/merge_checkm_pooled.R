#########
### CheckM completeness / contamination for all 12,898 pooled genomes
### (pooled_bins_comp50cont25_wneoncoassembly):
###   - 10,026 genomes: genomeInfo.csv from the Banfield dRep run on pooled_bins_comp50cont10
###     (CheckM lineage_wf run inside dRep)
###   - 2,872 genomes not in genomeInfo.csv: CheckM 1.2.4 lineage_wf + qa -o 2, run on Perlmutter
###     2026-11-13 (results copied to /global/cfs/cdirs/m4915/checkm_pooled_missing2872; local copies in data/checkm_missing2872/)
### Output: data/pooled_bins_checkm.tsv (genome, completeness, contamination, strain_heterogeneity,
###         length, N50, checkm_source, source_file, marker_lineage, passes_comp50cont25, passes_comp50cont10);
###         all 12,898 genomes, nothing filtered; source_file = file the values were read from (Perlmutter paths)
#########
suppressPackageStartupMessages(library(dplyr))
base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(base, "data")

genome_info = read.csv(file.path(data_dir, "drep_data_tables/genomeInfo.csv"), check.names = FALSE) %>%
  dplyr::transmute(genome = sub("\\.fa$", "", genome), completeness, contamination, strain_heterogeneity,
                   length, N50, checkm_source = "dRep genomeInfo.csv (Banfield run)",
                   source_file = "/global/cfs/cdirs/m4915/Ulas_Preston_shared_network_folder/drep_data_tables/genomeInfo.csv")

qa_files = list.files(file.path(data_dir, "checkm_missing2872"), pattern = "qa_o2\\.tsv$", full.names = TRUE)
qa = dplyr::bind_rows(lapply(qa_files, function(f) read.delim(f, check.names = FALSE, quote = "") %>%
                               dplyr::mutate(source_file = file.path("/global/cfs/cdirs/m4915/checkm_pooled_missing2872/out", basename(f))))) %>%
  dplyr::transmute(genome = `Bin Id`, completeness = Completeness, contamination = Contamination,
                   strain_heterogeneity = `Strain heterogeneity`, length = `Genome size (bp)`,
                   N50 = `N50 (contigs)`, marker_lineage = `Marker lineage`, source_file,
                   checkm_source = "CheckM 1.2.4 lineage_wf, Perlmutter 2026-11-13")
# lineage_wf tables must agree with qa -o 2 on completeness/contamination
lw = dplyr::bind_rows(lapply(list.files(file.path(data_dir, "checkm_missing2872"), pattern = "lineage_wf\\.tsv$", full.names = TRUE),
                             function(f) read.delim(f, check.names = FALSE, quote = "")))
chk = qa %>% dplyr::inner_join(lw %>% dplyr::select(genome = `Bin Id`, c2 = Completeness, x2 = Contamination), by = "genome")
stopifnot(nrow(chk) == nrow(qa), max(abs(chk$completeness - chk$c2)) < 0.01, max(abs(chk$contamination - chk$x2)) < 0.01)

pooled = sub("\\.fa$", "", readLines(file.path(data_dir, "checkm_missing2872/genomes.txt")))
stopifnot(setequal(pooled, qa$genome), !any(qa$genome %in% genome_info$genome))

all_checkm = dplyr::bind_rows(genome_info, qa) %>%
  dplyr::mutate(passes_comp50cont25 = completeness >= 50 & contamination <= 25,
                passes_comp50cont10 = completeness >= 50 & contamination <= 10)
# every genome of the pooled set (and of bins2traits_final.txt) must have exactly one row
traits_ids = read.delim(file.path(data_dir, "bins2traits_final.txt"), check.names = FALSE, quote = "")$id
stopifnot(!any(duplicated(all_checkm$genome)), setequal(all_checkm$genome, traits_ids), nrow(all_checkm) == 12898)
write.table(all_checkm, file.path(data_dir, "pooled_bins_checkm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

message(nrow(all_checkm), " genomes (", nrow(genome_info), " from genomeInfo.csv, ", nrow(qa), " new CheckM)")
print(all_checkm %>% dplyr::group_by(checkm_source) %>%
        dplyr::summarise(n = dplyr::n(), comp_lt50 = sum(completeness < 50), cont_gt10 = sum(contamination > 10),
                         cont_gt25 = sum(contamination > 25), pass_comp50cont25 = sum(passes_comp50cont25),
                         median_comp = median(completeness), median_cont = median(contamination), .groups = "drop") %>% as.data.frame())
fails = all_checkm %>% dplyr::filter(!passes_comp50cont25) %>% dplyr::arrange(completeness)
message("genomes failing comp >= 50 / cont <= 25: ", nrow(fails))
print(head(fails %>% dplyr::select(genome, completeness, contamination, checkm_source), 25) %>% as.data.frame())
