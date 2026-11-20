#########
### prepares inputs for coverage-weighting analysis from primary outputs
#########
required_packages = c("dplyr", "tibble", "tidyr", "stringr", "readxl", "microtrait")
missing_packages = setdiff(required_packages, rownames(installed.packages()))
if(length(missing_packages) > 0) {
  install.packages(missing_packages)
}
invisible(lapply(required_packages, library, character.only = TRUE))

base = "/Users/ukaraoz/Work/EastRiver/synthesis"
data_dir = file.path(base, "scripts/neon_manuscript/data")
source(file.path(base, "scripts/neon_manuscript/scripts/misc.R"))
source(file.path(base, "scripts/neon_manuscript/scripts/neon_microtrait_utils.R"))
out_dir = data_dir

########################
# read sample metadata
########################
ersynthesis_metadata_file = file.path(base, "ersynthesis_metadata.xlsx")
ersynthesis_metadata = readxl::read_excel(ersynthesis_metadata_file, sheet = "ersynthesis_metadata") %>%
  dplyr::filter(modality == "MG" & coassembly == 0) %>%
  dplyr::select(`sample`, `QC_and_Genome_Assembly.Filtered Data`, `QC_and_Genome_Assembly.Filtered Data.bp`) %>%
  tidyr::separate_rows(`QC_and_Genome_Assembly.Filtered Data`, `QC_and_Genome_Assembly.Filtered Data.bp`, sep = ",") %>%
  dplyr::mutate(`QC_and_Genome_Assembly.Filtered Data.bp` = as.numeric(`QC_and_Genome_Assembly.Filtered Data.bp`)) %>%
  dplyr::mutate(`fastq_id` = stringr::str_extract(`QC_and_Genome_Assembly.Filtered Data`, "^[0-9]+\\.[0-9]+\\.[0-9]+\\.[A-Za-z0-9-]+"), .before = 1)

########################
# read coverage data
########################
coverage_file = file.path(data_dir, "ER_allgenomes_allsample_coverm.txt")
coverage = read_coverm_genome(coverage_file)
# for duplicated ids (same fastq_id, differing only by ".filter-METAGENOME" stem), keep the ".filter-METAGENOME_mapped.sort..." column
# ignore these columns from coverage file-see below
fastq_ids_toignore = c("52459.1.340408.GATGAGAC-GATGAGAC", "52459.1.340408.GTGGATAG-GTGGATAG", "52463.2.341579.TCTCGTGT-TCTCGTGT")
coverage_matrices = list(relabundance = coverage$relabundance_withinmapped, meancoverage = coverage$meancoverage)
for(matrix_name in names(coverage_matrices)) {
  matrix = coverage_matrices[[matrix_name]] %>% tibble::as_tibble(rownames = "Genome")
  fastq_cols = setdiff(colnames(matrix), "Genome")
  matrix_ids = stringr::str_extract(fastq_cols, "^[0-9]+\\.[0-9]+\\.[0-9]+\\.[A-Za-z0-9-]+")
  duplicate_ids = unique(matrix_ids[duplicated(matrix_ids)])
  cols_todrop = fastq_cols[(matrix_ids %in% duplicate_ids &
                             !stringr::str_detect(fastq_cols, stringr::fixed(".filter-METAGENOME_mapped.sort"))) |
                             matrix_ids %in% fastq_ids_toignore]
  matrix = matrix %>%
    dplyr::select(-dplyr::all_of(cols_todrop)) %>%
    dplyr::rename_with(~ stringr::str_extract(.x, "^[0-9]+\\.[0-9]+\\.[0-9]+\\.[A-Za-z0-9-]+"), .cols = -Genome)
  assign(matrix_name, matrix)
}
all_fastqs = setdiff(colnames(relabundance), "Genome")


########################
# read trait data
########################
bins2traits_final = read.table(file = file.path(data_dir, "bins2traits_final.txt"),
                               header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()
genomeid_col = "id"
taxonomy_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")
trait_cols = setdiff(colnames(bins2traits_final), c(genomeid_col, taxonomy_cols))

# trait matrix is for non dereplicated genomes
# make the intersection between genomes btw trait matrix and coverage matrix
all_genomes = intersect(coverage$relabundance_withinmapped %>% rownames(),
                        bins2traits_final %>% pull(genomeid_col))
bins2traits_final = bins2traits_final %>%
  dplyr::filter(id %in% all_genomes) %>%
  dplyr::select(id, trait_cols)

########################
# pull sequencing depth
########################
# assess overlap: colnames(relabundance) (977, all unique) vs ersynthesis_metadata's fastq_id (1008 rows, 977 unique non-NA + 31 NA)
#  974 fastq_ids in common
#  3 in relabundance not in metadata-likely were in fastq folder: 52459.1.340408.GATGAGAC-GATGAGAC; 52459.1.340408.GTGGATAG-GTGGATAG; 52463.2.341579.TCTCGTGT-TCTCGTGT
#  4 in metadata not in relabundance (3 real + NA)-all ok as there is another fastq from same sample: 11764.3.218225.CCAGTGT-AACACTG; 11764.3.218225.CTTGCTG-ACAGCAA; 11764.4.218230.CGAACTG-ACAGTTC; NA
seq_depth = colnames(coverage$relabundance_withinmapped) %>%
  stringr::str_extract("^[0-9]+\\.[0-9]+\\.[0-9]+\\.[A-Za-z0-9-]+") %>%
  tibble::tibble(fastq_id = .) %>%
  dplyr::inner_join(ersynthesis_metadata, by = "fastq_id") %>%
  dplyr::mutate(`QC_and_Genome_Assembly.Filtered Data.gbp` = `QC_and_Genome_Assembly.Filtered Data.bp` / 1e9) %>%
  dplyr::select(fastq_id, `QC_and_Genome_Assembly.Filtered Data.bp`, `QC_and_Genome_Assembly.Filtered Data.gbp`)


########################
# normalize coverage by sequencing depth (both relabundance and meancoverage)
########################
scaling_factor = 1E6 # arbitrary
norm_matrices = list(relabundance = relabundance, meancoverage = meancoverage)
for(matrix_name in names(norm_matrices)) {
  matrix = norm_matrices[[matrix_name]]
  matrix_norm = matrix
  fastq_cols = setdiff(colnames(matrix_norm), "Genome")
  for(fastq_col in fastq_cols) {
    bp = seq_depth %>% dplyr::filter(fastq_id == fastq_col) %>% dplyr::pull(`QC_and_Genome_Assembly.Filtered Data.bp`)
    temp = (matrix %>% dplyr::pull(fastq_col)/bp)
    matrix_norm[, fastq_col] = temp * scaling_factor
  }
  assign(paste0(matrix_name, "_norm"), matrix_norm)
}

########################
# weigth MAG traits by coverage
########################
count_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "count") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
binary_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "binary") %>% dplyr::filter(`microtrait_trait-name` != "Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()

trait_matrix = bins2traits_final
coverage_matrix = relabundance_norm
all_fastqs = setdiff(colnames(relabundance_norm), "Genome")
all_traits = trait_cols

# 1. traits
#all_genomes = rownames(relabundance)
fastqs_by_traits = matrix(nrow = length(all_fastqs), ncol = length(all_traits))
rownames(fastqs_by_traits) = all_fastqs
colnames(fastqs_by_traits) = all_traits
for(i in 1:length(all_fastqs)) {
  cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_fastqs[i]) %>%
      dplyr::left_join(mags_microtrait_matrixatgranularity3, by = c("Genome" = "mag-id"))
  for(j in 1:length(all_traits)) {
    fastqs_by_traits[all_fastqs[i], all_traits[j]] = 
      (temp1 %>% dplyr::pull(all_fastqs[i])) %*% (temp1 %>% dplyr::pull(all_traits[j]))
  }
}
fastqs_by_traits = data.frame(fastq = rownames(fastqs_by_traits), fastqs_by_traits, check.names = F) %>% tibble::as_tibble()

