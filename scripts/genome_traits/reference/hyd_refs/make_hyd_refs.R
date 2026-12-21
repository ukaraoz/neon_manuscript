### [NiFe]-hydrogenase large-subunit reference list for steps 8-9 (hydrogenase subgroup tree).
###   input   source/Greening2016_ISMEJ_TableS1.xlsx   Supplementary Table S1 of Greening et al. 2016 ISME J 10:761
###           ("Genomic and metagenomic surveys of hydrogenase distribution..."): per [NiFe] group, every classified
###           catalytic (large) subunit with organism, subgroup, NCBI protein accession, sequence, phylum, order.
###           (downloaded 2026-12-03 from https://static-content.springer.com/esm/art%3A10.1038%2Fismej.2015.153/
###            MediaObjects/41396_2016_BFismej2015153_MOESM95_ESM.xlsx)
###   output  nife_lsu_greening2016.tsv   all [NiFe] sequences of the table, relabelled to the HydDB scheme
###           hyd_refs.tsv                the curated reference list used by step 8 (edit this file to change the set)
### Relabelling to HydDB (Sondergaard, Pedersen & Greening 2016, Sci Rep 6:34212, Table 1 and text): three lineages
### of the 2016 Group 1a became new subgroups: Coriobacteriales -> 1i, Archaeoglobales -> 1j, Methanosarcinales -> 1k;
### "Group 1h/5" -> 1h; Sulfolobales (Metallosphaera) of the 2016 Group 2a -> 2e (HydDB Metallosphaera-type). Methanocellales sequences of the 2016 Group 1a are left out (not placed by the HydDB text).
### HydDB defines group 1 as 1a-1k; no subgroup 1l is defined there.
### Selection (deterministic): per subgroup at most n_max sequences, spread over phylum/order (round robin, orders
### with most sequences first, organisms alphabetically), complete sequences only (no X, >= 300 aa), identical
### sequences once. Group 2/3/4 subgroups are included as outgroups (few each).
### hyd_refs_curation.tsv (optional; accession, status, reason): references dropped after the leave-one-out check
### (step 8b), kept in hyd_refs.tsv with status 'drop' and the reason.
### Usage (local; needs readxl): Rscript make_hyd_refs.R   (run from this folder)
suppressPackageStartupMessages({ library(readxl); library(dplyr) })
src = "source/Greening2016_ISMEJ_TableS1.xlsx"
rd = function(s) suppressMessages(read_excel(src, sheet = s)) %>%
  transmute(organism = Organism, subgroup_2016 = .[[2]], accession = `NCBI Accession`, sequence = `Protein Sequence`,
            phylum = Phylum, order = Order)
d = bind_rows(lapply(c("NiFe 1", "NiFe 2", "NiFe 3", "NiFe 4"), rd)) %>%
  mutate(subgroup_2016 = sub("^Group ", "", subgroup_2016),
         subgroup = case_when(subgroup_2016 == "1a" & order == "Coriobacteriales" ~ "1i",
                              subgroup_2016 == "1a" & order == "Archaeoglobales" ~ "1j",
                              subgroup_2016 == "1a" & order == "Methanosarcinales" ~ "1k",
                              subgroup_2016 == "1a" & order == "Methanocellales" ~ NA_character_,
                              subgroup_2016 == "2a" & order == "Sulfolobales" ~ "2e",   # HydDB: Metallosphaera-type
                              subgroup_2016 == "1h/5" ~ "1h",
                              TRUE ~ subgroup_2016),
         group = substr(subgroup_2016, 1, 1), sequence = gsub("[^A-Za-z]", "", sequence), length = nchar(sequence))
write.table(d %>% select(accession, organism, phylum, order, subgroup_2016, subgroup, group, length, sequence),
            "nife_lsu_greening2016.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")

n_max = c("1a" = 16, "1b" = 16, "1c" = 16, "1d" = 24, "1e" = 12, "1f" = 22, "1g" = 8, "1h" = 30, "1i" = 8, "1j" = 5,
          "1k" = 8, "2a" = 10, "2b" = 4, "2c" = 3, "2d" = 4, "2e" = 2, "3b" = 3, "3d" = 3, "4a" = 3, "4e" = 3)
# well-characterized enzymes always included (accessions from the table)
anchors = c(
  "WP_003894103.1",  # 1h Mycobacterium smegmatis Hhy (Greening et al. 2014 PNAS)
  "WP_010988762.1",  # 1h Streptomyces avermitilis HhyL (Constant et al. 2010)
  "WP_003935326.1",  # 1h Rhodococcus
  "WP_011153987.1",  # 1h Ralstonia eutropha (Cupriavidus necator) AH
  "WP_003893634.1",  # 2a Mycobacterium smegmatis Huc
  "WP_011153927.1",  # 1d Ralstonia eutropha MBH
  "WP_021522685.1",  # 1d Escherichia coli Hya (hydrogenase-1)
  "WP_010880393.1",  # 1d Aquifex aeolicus Hyd1
  "WP_015668917.1",  # 1d Bradyrhizobium uptake hydrogenase
  "WP_021568771.1",  # 1c Escherichia coli Hyb (hydrogenase-2)
  "WP_010939204.1",  # 1a Desulfovibrio vulgaris (periplasmic)
  "WP_010939208.1",  # 1b Desulfovibrio vulgaris
  "WP_021760964.1",  # 1b Desulfovibrio gigas
  "WP_011139497.1",  # 1b Wolinella succinogenes
  "WP_012971230.1",  # 1e Allochromatium vinosum Isp
  "AAC38282.1",      # 1e Thiocapsa roseopersicina
  "WP_010880593.1",  # 1e Aquifex aeolicus Hyd2
  "WP_010880487.1",  # 2d Aquifex aeolicus
  "WP_011153946.1",  # 2b Ralstonia eutropha RH (H2 sensor)
  "WP_011154013.1",  # 3d Ralstonia eutropha SH
  # added 2026-12-03 (subgroup 1a/1b/1d/1f validation): characterized Geobacter enzymes and every acidobacterial
  # and Frankia sequence of the table, so soil Acidobacteriota/Actinomycetota proteins have close references
  "WP_010941450.1",  # 1c Geobacter sulfurreducens Hyb (uptake hydrogenase needed for growth on H2)
  "WP_010940798.1",  # 1f Geobacter sulfurreducens Hya
  "WP_011688559.1", "WP_011525039.1",                                      # 1c Solibacter usitatus, Koribacter versatilis
  "WP_015898101.1", "WP_026441619.1",                                      # 1f Acidobacterium capsulatum, sp. PMMR2
  "WP_018502767.1", "WP_018637732.1", "WP_020460947.1", "WP_006544185.1",  # 1f Frankia spp.
  "WP_014267363.1", "WP_011688202.1")                                      # 1h Granulicella mallensis, Solibacter
pick = function(x, n) {   # anchors first, then round robin over phyla, and over orders within a phylum
  x = x %>% arrange(organism) %>% group_by(phylum, order) %>% mutate(k_ord = row_number()) %>% ungroup() %>%
    arrange(phylum, k_ord, order, organism) %>% group_by(phylum) %>% mutate(k_phy = row_number()) %>% ungroup() %>%
    arrange(desc(accession %in% anchors), k_phy, phylum)
  head(x, n)
}
sel = d %>% filter(!is.na(subgroup), subgroup %in% names(n_max), !grepl("X", sequence), length >= 300) %>%
  distinct(sequence, .keep_all = TRUE) %>%
  group_split(subgroup) %>% lapply(function(x) pick(x, n_max[[x$subgroup[1]]])) %>% bind_rows() %>%
  mutate(role = ifelse(group == "1", "group1", "outgroup"),
         ref_id = paste0("nife", subgroup, "_", sub("\\.\\d+$", "", accession)),
         source = "greening2016_tableS1",
         note = ifelse(subgroup != subgroup_2016,
                       paste0("Greening 2016 'Group ", subgroup_2016, "' (", order, "), HydDB 2016 subgroup ", subgroup),
                       paste0("Greening et al. 2016 ISME J Table S1, Group ", subgroup_2016))) %>%
  arrange(group, subgroup, phylum, order, organism) %>%
  select(ref_id, source, accession, subgroup, group, role, organism, phylum, order, length, note)
# curation from the leave-one-out check (08b_validate_hyd_refs.sh): hyd_refs_curation.tsv (accession, status, reason);
# status 'drop' rows stay listed in hyd_refs.tsv with their reason but are not used by step 8
cur_f = "hyd_refs_curation.tsv"
cur = if (file.exists(cur_f)) read.delim(cur_f, colClasses = "character") else
  data.frame(accession = character(), status = character(), reason = character())
sel = sel %>% left_join(cur, by = "accession") %>%
  mutate(status = ifelse(is.na(status) | status == "", "keep", status), curation_reason = ifelse(is.na(reason), "", reason)) %>%
  select(-reason)
write.table(sel, "hyd_refs.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
message(nrow(d), " [NiFe] sequences in the table; ", nrow(sel), " selected (", sum(sel$status == "drop"),
        " dropped by curation): ",
        paste(names(table(sel$subgroup)), table(sel$subgroup), sep = "=", collapse = " "))
