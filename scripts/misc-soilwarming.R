read_metadata <- function(file) {
  # file = "/Users/ukaraoz/Work/soil-column-warming/mg/sample2metadata.txt"
  library(paletteer)
  # metadata -  has everything from Ricardo, sequenced or not; restrict to MG=1
  select_cols = c("sample", "Ga_or_other_matchingid", "taxonid_or_other_matchingid",
    "Ga", "mg", "proteome-available",
    "replicate", "plot", "treatment", "depth", "depth_consolidated", 
    "date", "date-exact", "treatment-length", 
    "NCBI_BioSampleAccession", "NCBI_SRASample",
    "ncbi_biosample_latlong", "Sample_Information.Elevation",
    "fastq", "proteome-EMSL-sampleid", 
    "taxonid", "IMG-samplename-fromfolder", "Table_3.Library_prep_methods", 
    "Table_3.Sequence_size_GBp", "Table_2.GOLDBiosample", "Total_bases_assembled", 
    "percent_of_Sequences_assembled", 
    "proteome-EMSL-sampleid-additional")

  sample2metadata = read.table(file, sep = "\t", header = T, check.names = F, colClasses = "character", comment.char = "") %>% tibble::as_tibble() %>% 
    dplyr::select(all_of(select_cols)) %>%
    dplyr::filter(mg == 1) %>%
    dplyr::mutate(across('fastq', stringr::str_replace_all, '.filter-METAGENOME.fastq.gz|.anqdpht.fastq.gz', '')) %>%
    # map treatment to pch
    dplyr::mutate(`pch` = case_when(`treatment` == "control" ~ as.integer(17),
                                    `treatment` == "heated" ~ as.integer(19))) %>%
    # map colors/shades to dates/depths
    dplyr::mutate(`color` = case_when(`date` == "052021" & `depth` == "0-10" ~ paletteer_d("colorBlindness::LightBlue2DarkBlue10Steps")[10],
                                      `date` == "052021" & `depth` == "10-30" ~ paletteer_d("colorBlindness::LightBlue2DarkBlue10Steps")[8],
                                      `date` == "052021" & `depth` == "30-50" ~ paletteer_d("colorBlindness::LightBlue2DarkBlue10Steps")[6],
                                      `date` == "052021" & `depth` == "50-70" ~ paletteer_d("colorBlindness::LightBlue2DarkBlue10Steps")[4],
                                      `date` == "052021" & `depth` == "70-90" ~ paletteer_d("colorBlindness::LightBlue2DarkBlue10Steps")[2],
                                      `date` == "062018" & `depth` == "0-10" ~  paletteer_c("ggthemes::Red", 30)[30],
                                      `date` == "062018" & `depth` == "10-30" ~ paletteer_c("ggthemes::Red", 30)[20],
                                      `date` == "062018" & `depth` == "30-45" ~ paletteer_c("ggthemes::Red", 30)[15],
                                      `date` == "062018" & `depth` == "45-60" ~ paletteer_c("ggthemes::Red", 30)[10],
                                      `date` == "062018" & `depth` == "60-80" ~ paletteer_c("ggthemes::Red", 30)[5],
                                      `date` == "052016" & `depth` == "10-20" ~ paletteer_c("ggthemes::Classic Green", 30)[30],
                                      `date` == "052016" & `depth` == "50-60" ~ paletteer_c("ggthemes::Classic Green", 30)[15],
                                      `date` == "052016" & `depth` == "80-90" ~ paletteer_c("ggthemes::Classic Green", 30)[5],
                                      `date` == "062015" & `depth` == "10-20" ~ paletteer_d("ggsci::yellow_material")[9],
                                      `date` == "062015" & `depth` == "50-60" ~ paletteer_d("ggsci::yellow_material")[7],
                                      `date` == "062015" & `depth` == "80-90" ~ paletteer_d("ggsci::yellow_material")[4],
                                      `date` == "122014" & `depth` == "10-20" ~ prismatic::color("#500072"),
                                      `date` == "122014" & `depth` == "50-60" ~ prismatic::color("#c847ff"),
                                      #`date` == "122014" & `depth` == "80-90" ~ "",
                                      `date` == "062014" & `depth` == "10-20" ~ prismatic::color("#515151"),
                                      #`date` == "62014" & `depth` == "50-60" ~ paletteer_d("ggsci::grey_material")[8],
                                      `date` == "062014" & `depth` == "80-90" ~ prismatic::color("#b7b7b7")
                                      )) %>%
    dplyr::mutate(replicate = factor(replicate, levels = c("1", "2", "3"), ordered = T),
                  plot = factor(plot, 
                                levels = c("control1", "control2", "control3", "heated1", "heated2", "heated3"), 
                                ordered = T),
                  treatment = factor(treatment, levels = c("control", "heated"), ordered = T),
                  depth = factor(depth, 
                                 levels = c("0-10", "10-20", "10-30", "30-45", 
                                            "30-50", "45-60", "50-60", "50-70", 
                                            "60-80", "70-90", "80-90"), 
                                 ordered = T),
                  depth_consolidated = factor(depth_consolidated, 
                                              levels = c("0-10", "10-30", "30-50", "45-70", "60-90"), 
                                              ordered = T),
                  date = factor(date, 
                                levels = c("062014", "122014", "062015", "052016", "062018", "052021"), 
                                ordered = T),
                  date_depth = factor(paste0(date, ":", depth), 
                                      levels = c("052021:0-10", "052021:10-30", "052021:30-50", "052021:50-70", "052021:70-90",
                                                 "062018:0-10" ,"062018:10-30","062018:30-45","062018:45-60","062018:60-80",
                                                 "052016:10-20","052016:50-60","052016:80-90","062015:10-20","062015:50-60",
                                                 "062015:80-90","122014:10-20","122014:50-60","062014:10-20","062014:80-90")
                                      )) %>%
    # add file name prefix for convenience, the file names had "unheated" for "control"
    dplyr::mutate(`orf-file-prefix` = case_when(`taxonid` != "" ~ paste0(taxonid, ".a.gte1kb.faa"),
                                                `taxonid` == "" ~ paste0(sub("_control_", "_unheated_", sample), ".slf.prodigal.faa")))

    # seecol(list(paletteer_c("ggthemes::Blue", 10), paletteer_c("ggthemes::Orange Light", 10)))
    # a = rev(paletteer_d("colorBlindness::LightBlue2DarkBlue10Steps")[c(2,4,6,8,10)])
    # b = paletteer_c("ggthemes::Red", 30)[c(5,10,15,20,30)]
    # c = paletteer_c("ggthemes::Classic Green", 30)[c(5,10,15,20,30)]
    # d = paletteer_d("ggsci::yellow_material")[c(4,7,9)]
    # e = paletteer_d("ggsci::brown_material")[c(4,7,10)]
    # f = paletteer_d("ggsci::grey_material")[c(6,8,10)]
    #paletteer_dynamic("cartography::green.pal", 20)
  return(sample2metadata)
}

get_coassembly_metadata <- function() {
  coassemblies = c("soilwarming_heated_10-20_052016_S40S43S46", "soilwarming_heated_10-30_052018_S17S22S27",
                 "soilwarming_unheated_10-20_052016_S31S34S37", "soilwarming_unheated_80-90_052016_S33S36S39",
                 "soilwarming_heated_50-60_052016_S41S44S47", "soilwarming_heated_60-80_052018_S20S25S30",
                 "soilwarming_heated_80-90_052016_S42S45S48", "soilwarming_unheated_10-30_052018_S2S7S12",
                 "soilwarming_unheated_30-45_052018_S3S8S13", "soilwarming_unheated_45-60_052018_S4S9S14",
                 "soilwarming_unheated_50-60_052016_S32S35S38", "soilwarming_heated_30-45_052018_S18S23S28",
                 "soilwarming_heated_45-60_052018_S19S24S29", "soilwarming_unheated_0-10_052018_S1S6S11")
  # enter latlong from plot1, "38.91207 N,-120.6615 W"-for MIMAG cannot be empty
  ncbi_biosample_latlong = "38.91207 N,-120.6615 W"
  date2treatmentlength = c("052016" = "2.5", "052018" = "4.5")
  coassembly_metadata = 
    data.frame(coassembly = coassemblies,
               plot = rep("123", length(coassemblies)),
               treatment = unlist(lapply(strsplit(coassemblies, "_"), "[[",2)),
               depth = unlist(lapply(strsplit(coassemblies, "_"), "[[",3)),
               date = unlist(lapply(strsplit(coassemblies, "_"), "[[",4)),
               `treatment-length` = date2treatmentlength[unlist(lapply(strsplit(coassemblies, "_"), "[[",4))],
               ncbi_biosample_latlong = ncbi_biosample_latlong,
               samples = unlist(lapply(strsplit(coassemblies, "_"), "[[",5)),
               check.names = F) %>% tibble::as_tibble() %>%
    dplyr::mutate(treatment = case_when(treatment == "heated" ~ "heated",
                                        treatment == "unheated" ~ "control",
                                        TRUE ~ treatment)) %>%
    dplyr::mutate(date = case_when(date == "052018" ~ "062018",
                                   TRUE ~ date))
  return(coassembly_metadata)
}

read_colorpalette <- function() {
  library(paletteer)
  # library(palettes)
  # plot(pal_colour(lineage2color %>% pull(color)))
  colors1 = c("#7F3C8D", "#11A579", "#3969AC", "#F2B701",
           "#E73F74", "#80BA5A", "#E68310", "#008695",
           "#CF1C90", "#f97b72", "#4b4b8f", "#A5AA99",
           "yellow", "blue3", "brown", "green")
  colors2 = as.vector(paletteer_d("ggsci::default_igv"))
  colors3 = as.vector(paletteer_d("ggsci::category20_d3"))
  colors4 = as.vector(paletteer_d("dichromat::SteppedSequential_5"))
  colors5 = as.vector(paletteer_d("ggsci::default_jama"))
  colors6 = as.vector(paletteer_d("ggsci::nrc_npg"))
  colors = unique(c(colors1, colors2, colors3, colors4, colors5, colors6))
  colors
}


getlineage2color <- function(type) {
  # type is either tree (for bins in the tree) or marker (for rank abundance curves)
  #"d__Bacteria-p__Armatimonadota"
  #"d__Bacteria-p__Chlamydiota",
  #"d__Bacteria-p__Cyanobacteria", "#BA6338FF",
  #"d__Bacteria-p__Eisenbacteria", "#5DB1DDFF")
  # library(palettes)
  # plot(pal_colour(lineage2color %>% pull(color)))
  if(type == "tree") {
    temp = c("d__Archaea", "yellow",
             "d__Bacteria-p__Acidobacteriota", "#3969AC",
             "d__Bacteria-p__Actinobacteriota", "#7F3C8D",
             "d__Bacteria-p__Bacteroidota-c__Bacteroidia", "#F0E685FF",
             "d__Bacteria-p__CSP1-3", "#5050FFFF",
             "d__Bacteria-p__Chloroflexota", "#E73F74",
             "d__Bacteria-p__Desulfobacterota_B-c__Binatia", "#A5AA99",
             "d__Bacteria-p__Dormibacterota", "#F2B701",
             "d__Bacteria-p__Eremiobacterota", "#CE3D32FF",
             "d__Bacteria-p__Firmicutes", "brown",
             "d__Bacteria-p__Gemmatimonadota", "#80BA5A",
             "d__Bacteria-p__Methylomirabilota", "#CF1C90",
             "d__Bacteria-p__Myxococcota", "#008695",
             "d__Bacteria-p__Nitrospirota-c__Nitrospiria", "#749B58FF",
             "d__Bacteria-p__Patescibacteria", "green",
             "d__Bacteria-p__Planctomycetota", "blue3",
             "d__Bacteria-p__Proteobacteria-c__Alphaproteobacteria", "#11A579",
             "d__Bacteria-p__Proteobacteria-c__Gammaproteobacteria", "#466983FF",
             "d__Bacteria-p__Verrucomicrobiota-c__Verrucomicrobiae", "#E68310")
  
    lineage2color = matrix(temp, nrow = length(temp)/2, ncol = 2, byrow= T)  %>% tibble::as_tibble()
    colnames(lineage2color) = c("lineage", "color")
  }
  if(type == "marker") {
    temp = c("d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria","yellow","Proteobacteria:Gammaproteobacteria",
             "d__Bacteria;p__Proteobacteria;c__Alphaproteobacteria","brown","Proteobacteria:Alphaproteobacteria",
             "d__Bacteria;p__Myxococcota;c__Myxococcia","#BCBD22FF","Myxococcota:Myxococcia",
             "d__Bacteria;p__Gemmatimonadota;c__Gemmatimonadetes","#2CA02CFF","Gemmatimonadota:Gemmatimonadetes",
             "d__Bacteria;p__Dormibacterota;c__Dormibacteria","blue3","Dormibacterota:Dormibacteria",
             "d__Bacteria;p__Actinobacteriota","#DBDB8DFF","Actinobacteriota",
             "d__Bacteria;p__Acidobacteriota","#3969AC","Acidobacteriota",
             "d__Bacteria;p__Chloroflexota;c__Limnocylindria","#1F77B4FF","Chloroflexota:Limnocylindria",
             "d__Bacteria;p__Actinobacteriota;c__Actinomycetia","#98DF8AFF","Actinobacteriota:Actinomycetia",
             "d__Bacteria;p__Acidobacteriota;c__Acidobacteriae","#009292FF","Acidobacteriota:Acidobacteriae",
             "d__Bacteria;p__Nitrospirota;c__Nitrospiria", "#B6DBFFFF", "Nitrospirota:Nitrospiria",
             "d__Bacteria;p__Acidobacteriota;c__Terriglobia","#F7B6D2FF","Acidobacteriota:Terriglobia",
             "d__Bacteria;p__Acidobacteriota;c__Blastocatellia","#C5B0D5FF","Acidobacteriota:Blastocatellia",
             "d__Bacteria;p__Verrucomicrobiota;c__Verrucomicrobiae","#CF1C90","Verrucomicrobiota:Verrucomicrobiae",
             "d__Bacteria;p__Actinobacteriota;c__Thermoleophilia","#FF9896FF","Actinobacteriota:Thermoleophilia",
             "d__Bacteria;p__Acidobacteriota;c__Vicinamibacteria","#E68310","Acidobacteriota:Vicinamibacteria",
             "d__Bacteria;p__CSP1-3","green","CSP1-3",
             "d__Bacteria;p__Actinobacteriota;c__Acidimicrobiia","#17BECFFF","Actinobacteriota:Acidimicrobiia",
             "d__Bacteria;p__Acidobacteriota;c__Thermoanaerobaculia","#C49C94FF","Acidobacteriota:Thermoanaerobaculia",
             "d__Bacteria;p__Methylomirabilota;c__Methylomirabilia","#AEC7E8FF","Methylomirabilota:Methylomirabilia",
             "d__Archaea;p__Thermoproteota;c__Bathyarchaeia","#7F7F7FFF","Thermoproteota:Bathyarchaeia",
             "d__Archaea;p__Thermoplasmatota;c__Thermoplasmata","#f97b72","Thermoplasmatota:Thermoplasmata",
             "d__Bacteria;p__Desulfobacterota_B;c__Binatia","#F2B701","Desulfobacterota_B:Binatia",
             "d__Bacteria;p__Chloroflexota","#E377C2FF","Chloroflexota",
             "d__Bacteria;p__Bacteroidota;c__Bacteroidia","#008695","Bacteroidota:Bacteroidia",
             "d__Bacteria;p__Planctomycetota;c__Planctomycetia","#C7C7C7FF","Planctomycetota:Planctomycetia",
             "d__Bacteria;p__Patescibacteria","#7F3C8D","Patescibacteria",
             "d__Bacteria;p__Firmicutes;c__Bacilli","#8C564BFF","Firmicutes:Bacilli",
             "d__Bacteria;p__Chloroflexota;c__UBA6077","#9EDAE5FF","Chloroflexota:UBA6077",
             "d__Bacteria;p__Myxococcota;c__Polyangia","#D62728FF","Myxococcota:Polyangia",
             "d__Bacteria;p__Cyanobacteria","#E73F74","Cyanobacteria",
             "d__Archaea;p__Thermoproteota;c__Nitrososphaeria","#80BA5A","Thermoproteota:Nitrososphaeria")
    lineage2color = matrix(temp, nrow = length(temp)/3, ncol = 3, byrow= T)  %>% tibble::as_tibble()
    colnames(lineage2color) = c("lineage", "color", "lineage_display")
  }
  lineage2color
}


summarize_taxa <- function(taxonomy, out_file) {
  # get a summary of taxa within this selection in taxonomy
  allphyla = data.frame(table(taxonomy %>% pull(phylum)), stringsAsFactors = F) %>% 
      tibble::as_tibble() %>% 
      dplyr::rename(taxa = Var1, count = Freq) %>%
      dplyr::mutate(taxa = as.character(taxa)) %>%
      dplyr::mutate(level = "phylum")
  allclass = data.frame(table(taxonomy %>% pull(class)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "class")
  allorder = data.frame(table(taxonomy %>% pull(order)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "order")
  allfamily = data.frame(table(taxonomy %>% pull(family)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "family")
  allgenus = data.frame(table(taxonomy %>% pull(genus)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "genus")
  alltaxa = rbind(allphyla, allclass, allorder, allfamily, allgenus)
  alltaxa$level = factor(alltaxa$level, levels = c("phylum", "class", "order", "family", "genus"), ordered = T)
  alltaxa = alltaxa %>% arrange(level, desc(count))
  if(!exists(out_file)) {
    write.table(alltaxa, out_file,row.names = F, col.names = T, sep = "\t", quote = F)
  }
  return(alltaxa)
}

hmm2rule2trait = function() {
  rules_temp = rules %>% 
    dplyr::select(`microtrait_rule-name`, `microtrait_rule-booleanunwrapped`) %>%
    dplyr::mutate(microtrait_hmmsinrule = str_replace_all(`microtrait_rule-booleanunwrapped`, "[\\(\\)]*", "")) %>%
    dplyr::mutate(microtrait_hmmsinrule = str_replace_all(microtrait_hmmsinrule, " & ", ",")) %>%
    dplyr::mutate(microtrait_hmmsinrule = str_replace_all(microtrait_hmmsinrule, " \\| ", ",")) %>%
    dplyr::mutate(microtrait_hmmsinrule = str_replace_all(microtrait_hmmsinrule, "'|!", "")) %>%
    dplyr::select(`microtrait_rule-name`, `microtrait_hmmsinrule`) %>%
    tidyr::separate_longer_delim(microtrait_hmmsinrule, delim = ",")

    # not all rules appear in the final traits
    # right join drops the ones that don't
    hmm2rule2trait = rules_temp %>%
      dplyr::right_join(rule2trait, by = c("microtrait_rule-name" = "microtrait_rule-name")) %>%
      dplyr::select(`microtrait_hmmsinrule`, `microtrait_rule-name`, `microtrait_trait-name3`) %>%
      # do distinct on the whole hmm-rule-trait
      dplyr::distinct() %>%
      dplyr::group_by(microtrait_hmmsinrule) %>% 
      dplyr::summarise(`microtrait_rule-name`=paste(`microtrait_rule-name`, collapse="/"),
                       `microtrait_trait-name3`=paste(`microtrait_trait-name3`, collapse="/"))
    return(hmm2rule2trait)
}

read_gtdbtaxonomy <- function(file) {
  #file = "/Users/ukaraoz/Work/soil-column-warming/mg/binning/gtdbtk.ar53bac120.summary.tsv"
  taxonomy = readr::read_tsv(file) %>%
    dplyr::select(user_genome, classification) %>%
    tidyr::separate(classification, 
                    into = c("domain", "phylum", "class", "order", "family", "genus", "species"), 
                    sep = ";",
                    remove = F) %>%
    dplyr::mutate(across(.cols = c("domain", "phylum", "class", "order", "family", "genus", "species"),
                           .fns = ~str_replace(., "d__|p__|c__|o__|f__|g__|s__", ""))) %>%
    dplyr::mutate(class = paste0(phylum, "__", class),
                  order = paste0(class, "__", order),
                  family = paste0(order, "__", family),
                  genus = paste0(family, "__", genus))
  
  taxonomy_reformat = readr::read_tsv(file) %>%
    dplyr::select(user_genome, classification) %>%
    tidyr::separate(classification, 
                    into = c("domain", "phylum", "class", "order", "family", "genus", "species"), 
                    sep = ";",
                    remove = F) %>%
    dplyr::mutate(phylum = paste0(domain, "-", phylum),
                  class = paste0(phylum, "-", class),
                  order = paste0(class, "-", order),
                  family = paste0(order, "-", family),
                  genus = paste0(family, "-", genus))
  
  allphyla = data.frame(table(taxonomy %>% pull(phylum)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "phylum")
  allclass = data.frame(table(taxonomy %>% pull(class)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "class")
  allorder = data.frame(table(taxonomy %>% pull(order)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "order")
  allfamily = data.frame(table(taxonomy %>% pull(family)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "family")
  alltaxa = rbind(allphyla, allclass, allorder, allfamily)
  result = list(taxonomy_reformat = taxonomy_reformat, 
                taxonomy = taxonomy,
                alltaxa = alltaxa)
  #alltaxa = read_gtdbtaxonomy("/Users/ukaraoz/Work/nick/data/mag2gtdbtk.summary.tsv")$alltaxa
  #write.table(alltaxa, 
  #             file = file.path(base, "results/alltaxa.xls"), 
  #             row.names = F, col.names = F, sep = "\t", quote = F)
  #
}

get_taxonomy_cols <- function() {
  taxonomy_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")
  return(taxonomy_cols)
}

read_metaprotresults <- function(file, sample2metadata = NULL, threshold_by_sc = NULL) {
  # file = file.path("/Users/ukaraoz/Work/soil-column-warming/mg", "results/set1/EMSL50964_BrodieAllMAGs_Globals_SC.txt")
  # file = file.path("/Users/ukaraoz/Work/soil-column-warming/mg", "results/set1/EMSL50964_BrodieAllMAGs_Globals_SCwNSAF.txt")
  # file = "/global/homes/u/ukaraoz/soil-column-warming/EMSL50964_BrodieAllMAGs_Globals_SC.txt"
  # 122375
  metaprot_contaminants = read.table(file, sep = "\t", header = T, quote = "", colClasses = "character", check.names = F, comment.char = "") %>% tibble::as_tibble() %>%
    dplyr::select(-c(Description, SeqLen, `Grand Total`)) %>%
    dplyr::filter(stringr::str_detect(Protein, "^Grand|^Contaminant"))

  # pull duplicated proteins from the Description column
  metaprot_temp_wduplicate = read.table(file, sep = "\t", header = T, quote = "", colClasses = "character", check.names = F, comment.char = "") %>% tibble::as_tibble() %>%
    dplyr::select(c(Protein, `Description`)) %>%
    dplyr::filter(stringr::str_detect(Description, "Duplicate")) %>%
    dplyr::mutate(DuplicateProtein = stringr::str_replace_all(Description,"^#(.*?) Duplicate proteins: (.*)","\\2")) %>%
    dplyr::mutate(DuplicateProtein = stringr::str_replace_all(DuplicateProtein, "; Duplicate proteins: ", ",")) %>%
    dplyr::mutate(DuplicateProtein = stringr::str_replace_all(DuplicateProtein, "^,", "")) %>%
    dplyr::select(Protein, DuplicateProtein)
  metaprot_temp_noduplicate = read.table(file, sep = "\t", header = T, quote = "", colClasses = "character", check.names = F, comment.char = "") %>% tibble::as_tibble() %>%
    dplyr::select(c(Protein, `Description`)) %>%
    dplyr::filter(!stringr::str_detect(Description, "Duplicate")) %>%
    dplyr::mutate(Description = "") %>%
    dplyr::rename(DuplicateProtein = Description) %>%
    dplyr::filter(!stringr::str_detect(Protein, "^Grand")) %>%
    dplyr::filter(!stringr::str_detect(Protein, "^Contaminant"))
  metaprot_protein2duplicate = rbind(metaprot_temp_wduplicate, metaprot_temp_noduplicate)

  # compute nsaf
  metaprot_temp = read.table(file, sep = "\t", header = T, quote = "", colClasses = "character", check.names = F, comment.char = "") %>% tibble::as_tibble() %>%
    dplyr::select(-c(Description, `Grand Total`))

  # 122370
  metaprot_nsaf = metaprot_temp %>%
    dplyr::filter(!stringr::str_detect(Protein, "^Grand")) %>%
    dplyr::mutate(across(!c(Protein), ~ifelse(. == "", 0, as.numeric(.)))) %>%
    dplyr::mutate(across(.cols = !c(Protein, SeqLen), 
                         .fns = ~./SeqLen,
                         .names = "saf_{.col}")) %>%
    dplyr::mutate(across(.cols = starts_with("saf_"), 
                         .fns = ~./sum(.),
                         .names = "nsaf_{.col}")) %>%
    dplyr::select(c("Protein", starts_with("nsaf"))) %>%
    dplyr::filter(!stringr::str_detect(Protein, "^Contaminant")) %>%
    dplyr::rename_with(~gsub("nsaf_saf_", "", .x, fixed = TRUE), starts_with("nsaf_")) %>%
    dplyr::mutate(sample = case_when(stringr::str_detect(Protein, "^Ga") ~ stringr::str_replace_all(Protein,"(.*)_(.*)_(.*)_(.*)","\\1"),
                                     stringr::str_detect(Protein, "^soilwarming") ~ stringr::str_replace_all(Protein,"(.*)_(.*)_(.*)","\\1"),
                                     TRUE ~ Protein),
                  assembly = case_when(stringr::str_detect(Protein, "^Ga") ~ stringr::str_replace_all(Protein,"(.*)_(.*)_(.*)","\\1"),
                                       stringr::str_detect(Protein, "^soilwarming") ~ stringr::str_replace_all(Protein,"(.*)_(.*)","\\1"),
                                       TRUE ~ Protein)) %>%
    # add the info on duplicate proteins
    dplyr::left_join(metaprot_protein2duplicate, by = c("Protein" = "Protein")) %>%
    dplyr::select(sample, assembly, Protein, DuplicateProtein, everything())

  metaprot = metaprot_temp  %>%
    dplyr::select(-SeqLen) %>%
    dplyr::filter(!stringr::str_detect(Protein, "^Grand|^Contaminant")) %>%
    dplyr::mutate(sample = case_when(stringr::str_detect(Protein, "^Ga") ~ stringr::str_replace_all(Protein,"(.*)_(.*)_(.*)_(.*)","\\1"),
                                     stringr::str_detect(Protein, "^soilwarming") ~ stringr::str_replace_all(Protein,"(.*)_(.*)_(.*)","\\1"),
                                     TRUE ~ Protein),
                  assembly = case_when(stringr::str_detect(Protein, "^Ga") ~ stringr::str_replace_all(Protein,"(.*)_(.*)_(.*)","\\1"),
                                       stringr::str_detect(Protein, "^soilwarming") ~ stringr::str_replace_all(Protein,"(.*)_(.*)","\\1"),
                                       TRUE ~ Protein)) %>%
    dplyr::select(sample, assembly, Protein, everything()) %>%
    dplyr::mutate(across(!c(sample, assembly, Protein), ~ifelse(. == "", 0, as.numeric(.)))) %>%
    # add the info on duplicate proteins
    dplyr::left_join(metaprot_protein2duplicate, by = c("Protein" = "Protein")) %>%
    dplyr::select(sample, assembly, Protein, DuplicateProtein, everything())

  if(!is.null(sample2metadata)) {
    metaprot_nsaf = metaprot_nsaf %>%
      dplyr::left_join(sample2metadata, by = c("sample" = "Ga_or_other_matchingid")) %>%
      dplyr::select(sample, taxonid, assembly, Protein, DuplicateProtein, `orf-file-prefix`, everything())
  
    metaprot = metaprot %>%
      dplyr::left_join(sample2metadata, by = c("sample" = "Ga_or_other_matchingid")) %>%
      dplyr::select(sample, taxonid, assembly, Protein, DuplicateProtein, `orf-file-prefix`, everything())
  }

  if(!is.null(threshold_by_sc)) {
    #threshold based on spectral counts
    sc_threshold = threshold_by_sc
    metaprot_nondatacols = metaprot %>%
      dplyr::select(Protein, !starts_with("50964"))
    metaprot_sc_long = metaprot %>%
      dplyr::select(Protein, starts_with("50964")) %>%
      tidyr::pivot_longer(starts_with("50964"), names_to = "sample", values_to = "sc")
    metaprot_nsaf_long = metaprot_nsaf %>%
      dplyr::select(Protein, starts_with("50964")) %>%
      tidyr::pivot_longer(starts_with("50964"), names_to = "sample", values_to = "nsaf")
    metaprot_sc_nsaf = metaprot_sc_long %>%
      dplyr::left_join(metaprot_nsaf_long, by = c("Protein" = "Protein", "sample" = "sample")) %>%
      # threshold nsaf here based on sc count
      dplyr::mutate(nsaf_thresholdedbysc = case_when(sc >= sc_threshold ~ nsaf,
                                                     sc < sc_threshold ~ 0
                                                     )) %>%
      dplyr::select(Protein, sample, nsaf_thresholdedbysc)
    # check fill rate here
    # all orfs x all samples = 6,852,720
    # non-zero cells: 457492
    # threshold 2: 114890
    # threshold 3: 49263
    fill_count = metaprot_sc_nsaf %>% filter(nsaf_thresholdedbysc != 0) %>% nrow()
    metaprot_nsaf_thresholdedbysc = metaprot_sc_nsaf %>%
      tidyr::pivot_wider(names_from = sample, values_from = nsaf_thresholdedbysc) %>%
      # add back the metadata columns
      dplyr::left_join(metaprot_nondatacols, by = c("Protein" = "Protein")) %>%
      dplyr::select(colnames(metaprot))
  }

  result = list(metaprot = metaprot,
                metaprot_nsaf = metaprot_nsaf,
                metaprot_nsaf_thresholdedbysc = metaprot_nsaf_thresholdedbysc,
                metaprot_contaminants = metaprot_contaminants)
  result
}

select_traitsrulesgenes <- function() {
  ###########
  #### traits
  ###########
  denitrification_traits = 
    c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitrite",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitric oxide",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitrous oxide",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitrogen")
  NH4_NO2_oxidation_traits = 
    c("Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation",
      "Resource Use:Chemotrophy:chemolithoautotrophy:nitrite oxidation")
  nitrogenfixation_traits = c("Resource Acquisition:Substrate assimilation:N compounds:nitrogen fixation")
  nitrogen_assimilation_traits = 
    c("Resource Acquisition:Substrate assimilation:N compounds:nitrogen fixation",
      "Resource Acquisition:Substrate assimilation:N compounds:assimilatory nitrate reduction",
      "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to aspartate",
      "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamate",
      "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamine")  
  nitrogen_uptake_traits = 
    c("Resource Acquisition:Substrate uptake:N compound transport:amide transport",
      "Resource Acquisition:Substrate uptake:N compound transport:ammonium transport",
      "Resource Acquisition:Substrate uptake:N compound transport:nitrate transport",
      "Resource Acquisition:Substrate uptake:N compound transport:nitrite transport",
      "Resource Acquisition:Substrate uptake:N compound transport:nitrogen transport",
      "Resource Acquisition:Substrate uptake:N compound transport:urea transport",
      "Resource Acquisition:Substrate uptake:N compound transport:uric acid transport")
  nitrogen_traits = c(denitrification_traits, NH4_NO2_oxidation_traits, nitrogen_assimilation_traits, nitrogen_uptake_traits)

  methanemethanoloxidation_traits = 
    c("Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway",
      "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methanol oxidation pathway")
  acetoclasticmethanogenesis_traits = c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:acetoclastic methanogenesis")
  hydrogenotrophicmethanogenesis_traits = c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:hydrogenotrophic methanogenesis")
  methylotrophicmethanogenesis_traits = 
    c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanethiol",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanol",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from TMAO",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from monomethylamine",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from dimethylamine",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from trimethylamine")
  fermentation_traits = 
    c("Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to acetone",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to lactate and ethanol", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to alcohols", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to SCFAs",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to butylene glycol", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to isobutanol", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate and ethanol")
  heterotrophic_traits = 
    c("Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:ED pathway", 
    "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:EMP pathway",
    "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:fructose degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:fucose degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:maltose degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:galactose degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:mannose degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:trehalose degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:sugar acid degradation:galacturonate degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:sugar acid degradation:glucuronate degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:alcohol degradation:glycerol degradation",
    "Resource Acquisition:Substrate degradation:simple compound degradation:phenol degradation:resorcinol degradation")
  ETC_traits = c("Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex I",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex II", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex III",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex IV")
  
  sulfurcycle_traits = c("Resource Acquisition:Substrate uptake:S compound transport", 
                         "Resource Acquisition:Substrate assimilation:S compounds:assimilatory sulfate reduction", 
                         "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfur", 
                         "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfate", 
                         "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfite", 
                         "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSO", 
                         "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSP", 
                         "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:thiosulfate", 
                         "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:tetrathionate", 
                         "Resource Use:Chemotrophy:chemolithoautotrophy:sulfide oxidation", 
                         "Resource Use:Chemotrophy:chemolithoautotrophy:sulfur oxidation", 
                         "Resource Use:Chemotrophy:chemolithoautotrophy:sulfite oxidation", 
                         "Resource Use:Chemotrophy:chemolithoautotrophy:thiosulfate oxidation")
  select_traits = 
    c(denitrification_traits, 
      NH4_NO2_oxidation_traits, 
      nitrogenfixation_traits, 
      nitrogen_assimilation_traits, 
      nitrogen_uptake_traits, 
      methanemethanoloxidation_traits,
      hydrogenotrophicmethanogenesis_traits,
      acetoclasticmethanogenesis_traits,
      methylotrophicmethanogenesis_traits,
      fermentation_traits,
      heterotrophic_traits, 
      ETC_traits,
      sulfurcycle_traits
      )

  ###########
  #### rules
  ###########
  denitrification_rules = c("nitrite->nitricoxide_partial", "nitricoxide->nitrousoxide_partial", "nitrousoxide->dinitrogen")  
  NH4_NO2_oxidation_rules = c("pmoamoABC_or", "hydroxylamine->nitrite", "nitrite->nitrate_partial")
  nitrogenfixation_rules = c("dinitrogen->ammonia_partial")
  nitrogen_rules = c("narGHI_or", "napAB_or", "nirSK_or", "norBC_or", "norVW_or", "nosZ",
    "dinitrogen->ammonia_key", "pmoamoABC_or", "hydroxylamine->nitrite",
    "nirB", "nirD", "nrfA", "nrfH",
    "dissimilatory nitrite reduction_partial",
    "hzsA", "hzsB", "hzsC", "hdh",
    "glutamine to aspartate", "ammonia assimilation to glutamate-GDH", "ammonia assimilation to glutamate-GS_GOGAT", "ammonia assimilation to glutamine-GS",
    "amiS", "amt", "nrtA", "nrtB", "nrtC", "nrtD",
    "ptsP", "ptsO", "ntrEIIA", 
    "urtB", "urtD", "urtE", "urtA", "urtC",
    "utp", "pucJ")

  methanemethanoloxidation_rules = c("CH4->CH3OH", "CH3OH->CH2O")
  acetoclasticmethanogenesis_rules = c("acetyl-P<->acetate", "acetyl-P->acetyl-CoA", "acetyl-CoA+methylH4MPT->methylH4SPT+CO_partial", "methylCoM+CoB->CoM+CH4_or")
  hydrogenotrophicmethanogenesis_rules = c("MF+CO2->formylMF_or", "formylMF+H4MPT->MF+formylH4MPT", "formylH4MPT->methenylH4MPT", "methenylH4MPT->methyleneH4MPT", "methyleneH4MPT->methyl-H4SPT", "methylCoM+CoB->CoM+CH4_or")
  methylotrophicmethanogenesis_rules = c("methanethiol->methylCoM", "methanol->methylCoM_or", "TMAO->trimethylamine", "monomethylamine->methylCoM-direct_or", "dimethylamine->methylCoM", "trimethylamine->methylCoM", "methylCoM+CoB->CoM+CH4_or")
  fermentation_rules = c("acetoacetyl-CoA->acetone", "pyruvate->lactate and ethanol", "pyruvate->alcohols", "pyruvate->SCFAs", "pyruvate->butyleneglycol", "pyruvate->butanol", "acetylene->acetate", "acetylene->acetate+ethanol")
  heterotrophic_rules = c("glycolysis-ED_full", "glycolysis-EMP_full", "fructose degradation", "fucose degradation", "maltose degradation", "galactose degradation", "mannose degradation", "trehalose degradation", "galacturonate degradation", "glucuronate degradation", "glycerol degradation", "resorcinol degradation")
  ETC_rules = c("nuo_and", "succinate->fumarate_key", "cytochromecreductase_or", "cytochromeoubiquinol_and", "cytochromec_and", "cytochromeaa3600menaquinol_and", "cytochromeccbb3oxidase_and")


  Scompoundtransport_rules = c("cys_full", "cys_partial", "ssu_full", "ssu_key", "ylnA")
  assimilatorysulfatereduction_rules = c("sulfite->sulfide-assimilatory_or")
  Sasterminalelectronacceptor__sulfur_rules = c("sreABC_and", "shyd_and")
  Sasterminalelectronacceptor__sulfate_rules = c("APS<->sulfite_and", "sulfate<->APS", "sulfite->sulfide-reduction")
  Sasterminalelectronacceptor__sulfite_rules = c("sulfite->sulfide-reduction")
  Sasterminalelectronacceptor__DMSO_rules = c("DMSO->DMS_and")
  Sasterminalelectronacceptor__DMSP_rules = c("DMSP->DMS")
  Sasterminalelectronacceptor__thiosulfate_rules = c("phsABC_and")
  Sasterminalelectronacceptor__tetrathionate_rules = c("ttrABC_and")
  sulfideoxidation_rules = c("sulfide->sulfur-oxidation")
  sulfuroxidation_rules = c("sulfur->sulfite-oxidation")
  sulfiteoxidation_rules = c("sulfite->sulfate-oxidation")
  thiosulfateoxidation_rules = c("thiosulfate->tetrathionate-oxidation")
  sulfurcycle_rules = c(Scompoundtransport_rules, assimilatorysulfatereduction_rules, 
                        Sasterminalelectronacceptor__sulfur_rules, Sasterminalelectronacceptor__sulfate_rules, Sasterminalelectronacceptor__sulfite_rules,
                        Sasterminalelectronacceptor__DMSO_rules, Sasterminalelectronacceptor__DMSP_rules, 
                        Sasterminalelectronacceptor__thiosulfate_rules, Sasterminalelectronacceptor__tetrathionate_rules,
                        sulfideoxidation_rules, sulfuroxidation_rules, sulfiteoxidation_rules, thiosulfateoxidation_rules)

  select_rules = c(denitrification_rules, NH4_NO2_oxidation_rules, nitrogenfixation_rules,
                   methanemethanoloxidation_rules, acetoclasticmethanogenesis_rules, hydrogenotrophicmethanogenesis_rules,
                   methylotrophicmethanogenesis_rules, fermentation_rules, heterotrophic_rules,
                   ETC_rules, sulfurcycle_rules)

  ###########
  #### genes
  ###########
  denitrification_genes = c("narG", "narH", "narI_dsrM", "napA", "napB", "nirS", "nirK", "norB", "norC", "norV", "norW", "nosZ")
  NH4_NO2_oxidation_genes = c("pmoA-amoA", "pmoB-amoB", "pmoC-amoC", "hao", "narG", "narH")
  nitrogenfixation_genes = c("nifD", "nifK", "nifH", "anfG", "vnfD", "vnfG", "vnfK", "vnfH")
  nitrogen_genes = c("narG", "narH", "narI_dsrM", "napA", "napB", "nirS", "nirK", "norB", "norC", "norV", "norW", "nosZ",
    "nifD", "nifK", "nifH", "anfG", "vnfD", "vnfG", "vnfK", "vnfH",
    "pmoA-amoA", "pmoB-amoB", "pmoC-amoC",
    "hao", 
    "nirB", "nirD", "nrfA", "nrfH",
    "hzsA", "hzsB", "hzsC", "hdh",
    "aspB", "aspC", "yhdR",
    "gudB", "gdh2", "gdhA_1", "gdhA_2", 
    "gltB", "gltD", "gltS1", "glnA",
    "amiS", "amt", "nrtA", "nrtB", "nrtC", "nrtD",
    "ptsP", "ptsO", "ntrEIIA", 
    "urtB", "urtD", "urtE", "urtA", "urtC",
    "utp", "pucJ")
  methaneoxidation_genes = c("mmoX", "mmoY", "mmoZ", "mmoC", "mmoD", "pmoA-amoA", "pmoB-amoB", "pmoC-amoC")
  methanoloxidation_genes = c("mxaF", "mxaJ", "mxaG", "mxaI", "mxaA", "mxaC", "mxaD", "mxaK", "mxaL", "xoxF")
  methanogenesislowerbranch_genes = c("tmtrA", "tmtrB", "tmtrC", "tmtrD", "tmtrE", "tmtrF", "tmtrG", "tmtrH", "mcrA", "mcrB", "mcrG", "mcr2", "mcrC", "mcrD")
  methanogenesisacetoclastic_genes = c("ackA", "pta1", "pta2", "cdhC", "acsC", "acsD")
  methanogenesishydrogenotrophic_genes = c("fwdA", "fwdB", "fwdC", "fwdD", "fwdF", "fwdH", "fwdG", "fwdE", "ftr", "mtdch", "hmd", "mer")
  methanogenesismethylotrophic_genes = c("mmtsA", "mtaB", "mtaC", "torA", "torZ", "torC", "torY", "mtbA", "mtmB", "mtmC", "mtbA", "mtbB", "mtbC", "mtbA", "mttB", "mttC")
  ETCI_genes = c("nuoA", "nuoB", "nuoBCD", "nuoC", "nuoCD", "nuoD", "nuoE", "nuoF", "nuoG", "nuoH", "nuoI", "nuoJ", "nuoK", "nuoL", "nuoLM", "nuoM", "nuoN")
  ETCII_genes = c("sdhA", "sdhB", "sdhC", "sdhD", "frdA", "frdB", "frdC", "frdD", "sdhD_arch1", "sdhD_arch2")
  ETCIII_genes = c("qcrA", "fbcH", "petB_2", "petB_1", "qcrB")
  ETCIV_genes = c("cyoA", "cyoB", "cyoC", "coxA", "coxB", "coxC", "qoxA", "qoxB", "qoxC", "ccoN", "ccoO", "ccoP")
  
  Scompoundtransport_genes = c("sbp", "cysU", "cysA", "cysW", "cysP", "ssuB", "ssuC", "ssuA", "ylnA")
  assimilatorysulfatereduction_genes = c("cysI", "cysJ", "sir")
  Sasterminalelectronacceptor__sulfur_genes = c("sreA", "sreB", "sreC", "hydG", "hydB_4")
  Sasterminalelectronacceptor__sulfate_genes = c("aprA", "aprB", "sat", "dsrA", "dsrB", "dsrD", "dsrE", "dsrF", "dsrH", "asrA", "asrB", "asrC", "mccA")
  Sasterminalelectronacceptor__sulfite_genes = c("dsrA", "dsrB", "dsrD", "dsrE", "dsrF", "dsrH", "asrA", "asrB", "asrC", "mccA")
  Sasterminalelectronacceptor__DMSO_genes = c("dmsA", "dmsB", "dmsC")
  Sasterminalelectronacceptor__DMSP_genes = c("dddL")
  Sasterminalelectronacceptor__thiosulfate_genes = c("phsA", "phsB", "phsC")
  Sasterminalelectronacceptor__tetrathionate_genes = c("ttrA", "ttrB_dsrO", "ttrC")
  sulfideoxidation_genes = c("fccA", "fccB", "sqr")
  sulfuroxidation_genes = c("dsrA", "dsrB", "dsrE", "dsrF", "dsrH", "dsrD")
  sulfiteoxidation_genes = c("aprA", "aprB", "sat", "sorA", "sorB", "soeA", "soeB", "soeC")
  thiosulfateoxidation_genes = c("doxA", "doxD", "tsdA")

  sulfurcycle_genes = c(Scompoundtransport_genes, assimilatorysulfatereduction_genes, 
                        Sasterminalelectronacceptor__sulfur_genes,Sasterminalelectronacceptor__sulfate_genes, Sasterminalelectronacceptor__sulfite_genes, 
                        Sasterminalelectronacceptor__DMSO_genes, Sasterminalelectronacceptor__DMSP_genes,
                        Sasterminalelectronacceptor__thiosulfate_genes, Sasterminalelectronacceptor__tetrathionate_genes,
                        sulfideoxidation_genes, sulfuroxidation_genes, sulfiteoxidation_genes, thiosulfateoxidation_genes
                       )

  select_genes = c(denitrification_genes, NH4_NO2_oxidation_genes, nitrogenfixation_genes, 
                   methaneoxidation_genes, methanoloxidation_genes,
                   methanogenesislowerbranch_genes, methanogenesisacetoclastic_genes, 
                   methanogenesishydrogenotrophic_genes, methanogenesismethylotrophic_genes,
                   ETCI_genes, ETCII_genes, ETCIII_genes, ETCIV_genes,
                   sulfurcycle_genes)
  results = list(denitrification_traits = denitrification_traits,
                 NH4_NO2_oxidation_traits = NH4_NO2_oxidation_traits,
                 nitrogenfixation_traits = nitrogenfixation_traits,
                 nitrogen_assimilation_traits = nitrogen_assimilation_traits, 
                 nitrogen_uptake_traits = nitrogen_uptake_traits, 
                 nitrogen_traits = nitrogen_traits,
                 methanemethanoloxidation_traits = methanemethanoloxidation_traits,
                 hydrogenotrophicmethanogenesis_traits = hydrogenotrophicmethanogenesis_traits,
                 acetoclasticmethanogenesis_traits = acetoclasticmethanogenesis_traits,
                 methylotrophicmethanogenesis_traits = methylotrophicmethanogenesis_traits,
                 fermentation_traits = fermentation_traits,
                 heterotrophic_traits = heterotrophic_traits,
                 ETC_traits = ETC_traits,
                 sulfurcycle_traits = sulfurcycle_traits,
                 denitrification_rules = denitrification_rules,
                 NH4_NO2_oxidation_rules = NH4_NO2_oxidation_rules,
                 nitrogenfixation_rules = nitrogenfixation_rules,
                 nitrogen_rules = nitrogen_rules,
                 methanemethanoloxidation_rules = methanemethanoloxidation_rules,
                 acetoclasticmethanogenesis_rules = acetoclasticmethanogenesis_rules,
                 hydrogenotrophicmethanogenesis_rules = hydrogenotrophicmethanogenesis_rules,
                 methylotrophicmethanogenesis_rules = methylotrophicmethanogenesis_rules,
                 fermentation_rules = fermentation_rules,
                 heterotrophic_rules = heterotrophic_rules,
                 ETC_rules = ETC_rules,
                 Scompoundtransport_rules = Scompoundtransport_rules,
                 assimilatorysulfatereduction_rules = assimilatorysulfatereduction_rules,
                 Sasterminalelectronacceptor__sulfur_rules = Sasterminalelectronacceptor__sulfur_rules,
                 Sasterminalelectronacceptor__sulfate_rules = Sasterminalelectronacceptor__sulfate_rules,
                 Sasterminalelectronacceptor__sulfite_rules = Sasterminalelectronacceptor__sulfite_rules,
                 Sasterminalelectronacceptor__DMSO_rules = Sasterminalelectronacceptor__DMSO_rules,
                 Sasterminalelectronacceptor__DMSP_rules = Sasterminalelectronacceptor__DMSP_rules, 
                 Sasterminalelectronacceptor__thiosulfate_rules = Sasterminalelectronacceptor__thiosulfate_rules,
                 Sasterminalelectronacceptor__tetrathionate_rules = Sasterminalelectronacceptor__tetrathionate_rules,
                 sulfideoxidation_rules = sulfideoxidation_rules,
                 sulfuroxidation_rules = sulfuroxidation_rules,
                 sulfiteoxidation_rules = sulfiteoxidation_rules,
                 thiosulfateoxidation_rules = thiosulfateoxidation_rules,
                 sulfurcycle_rules = sulfurcycle_rules,
                 denitrification_genes = denitrification_genes,
                 NH4_NO2_oxidation_genes = NH4_NO2_oxidation_genes,
                 nitrogenfixation_genes = nitrogenfixation_genes,
                 nitrogen_genes = nitrogen_genes,
                 methaneoxidation_genes = methaneoxidation_genes,
                 methanoloxidation_genes = methanoloxidation_genes,
                 methanogenesislowerbranch_genes = methanogenesislowerbranch_genes,
                 methanogenesisacetoclastic_genes = methanogenesisacetoclastic_genes,
                 methanogenesishydrogenotrophic_genes = methanogenesishydrogenotrophic_genes,
                 methanogenesismethylotrophic_genes = methanogenesismethylotrophic_genes,
                 ETCI_genes = ETCI_genes,
                 ETCII_genes = ETCII_genes,
                 ETCIII_genes = ETCIII_genes,
                 ETCIV_genes = ETCIV_genes,
                 Scompoundtransport_genes = Scompoundtransport_genes,
                 assimilatorysulfatereduction_genes = assimilatorysulfatereduction_genes,
                 Sasterminalelectronacceptor__sulfur_genes =  Sasterminalelectronacceptor__sulfur_genes,
                 Sasterminalelectronacceptor__sulfate_genes = Sasterminalelectronacceptor__sulfate_genes,
                 Sasterminalelectronacceptor__sulfite_genes = Sasterminalelectronacceptor__sulfite_genes, 
                 Sasterminalelectronacceptor__DMSO_genes =  Sasterminalelectronacceptor__DMSO_genes,
                 Sasterminalelectronacceptor__DMSP_genes = Sasterminalelectronacceptor__DMSP_genes,
                 Sasterminalelectronacceptor__thiosulfate_genes = Sasterminalelectronacceptor__thiosulfate_genes,
                 Sasterminalelectronacceptor__tetrathionate_genes = Sasterminalelectronacceptor__tetrathionate_genes,
                 sulfideoxidation_genes = sulfideoxidation_genes,
                 sulfuroxidation_genes =  sulfuroxidation_genes,
                 sulfiteoxidation_genes = sulfiteoxidation_genes,
                 thiosulfateoxidation_genes = thiosulfateoxidation_genes,
                 sulfurcycle_genes = sulfurcycle_genes,
                 select_traits = select_traits, 
                 select_rules = select_rules, 
                 select_genes = select_genes)
  results
}

read_usearch_clusterinfo <- function(fasta_clusters_dir, centroid_fasta_file) {
  # base = "/Users/ukaraoz/Work/soil-column-warming/mg"
  # fasta_clusters_dir = file.path(base, "marker/rpsC_lf_centroids.clusters")
  # centroid_fasta_file = file.path(base, "marker/rpsC_lf.centroids.faa")
  require(seqinr)
  fasta_files = list.files(fasta_clusters_dir, full.names = T)
  #fasta = read.fasta(fasta_files[1], as.string = T, forceDNAtolower = F)
  results = parallel::mclapply(1:length(fasta_files),
                        function(i) {
                          fasta = seqinr::read.fasta(fasta_files[i], as.string = T, forceDNAtolower = F)
                          res = cbind(basename(fasta_files[i]), names(fasta), unlist(getSequence(fasta, as.string = TRUE)), length(fasta))
                          res
                        })
  results = do.call(rbind, results) %>% tibble::as_tibble()
  colnames(results) = c("cluster-id", "marker-id", "marker-sequence", "cluster-size")

  centroids_fasta = seqinr::read.fasta(centroid_fasta_file, as.string = T, forceDNAtolower = F)
  centroids = data.frame(`marker-id` = getName(centroids_fasta), iscentroid = as.integer(1), stringsAsFactors = F, check.names = F) %>% tibble::as_tibble()

  results = results %>% 
    dplyr::left_join(centroids, by = c("marker-id" = "marker-id")) %>%
    dplyr::mutate(iscentroid = tidyr::replace_na(iscentroid, as.integer(0))) %>%
    # parse scaffold name from orf name; 
    # Type 1: soilwarming_unheated_45-60_052018_S4S9S14_219481_1: soilwarming_unheated_45-60_052018_S4S9S14_219481
    # Type 2: Ga0577632_0545142_347_1102: Ga0577632_0545142  
    dplyr::mutate(`marker-scaffold` = case_when(startsWith(`marker-id`, "soilwarming") ~ stringr::str_replace(`marker-id`, "(.*)_(.*)$", "\\1"),
                                       startsWith(`marker-id`, "Ga") ~ stringr::str_replace(`marker-id`, "(.*)_(.*)_(.*)_(.*)$", "\\1_\\2"))) %>%
    dplyr::select(c("cluster-id", "cluster-size", "marker-id", "marker-scaffold", "iscentroid", "marker-sequence"))
  results
}

markercluster2longestscaffold <- function(scaffold2length_file, clusters) {
  # base = "/Users/ukaraoz/Work/soil-column-warming/mg"
  # scaffold2length_file = file.path(base, "marker/rpsC.scaffoldswrploci.fa.length_gc.txt")
  # clusters = read_usearch_clusterinfo(file.path(base, "marker/rpsC_lf_centroids.clusters"), 
  #                                   file.path(base, "marker/rpsC_lf.centroids.faa"))
  scaffold2length = read.table(scaffold2length_file, sep = "\t") %>% as_tibble() %>% 
    dplyr::mutate(scaffold = V1, length = V2, gc = V3) %>%
    dplyr::select(scaffold, length) %>%
    arrange(desc(length))

  clusters = clusters %>%
    dplyr::left_join(scaffold2length, by = c("marker-scaffold" = "scaffold")) %>%
    dplyr::rename(`marker-scaffold-length` = length)

  # clustersids = clusters%>%pull(`cluster-id`) %>% unique()
  # pick the longest scaffold
  # also pull the cluster centroid
  # potential ties with scaffolds with the same size
  cluster2longestscaffold = clusters %>% 
    dplyr::group_by(`cluster-id`) %>% 
    # sorting by centroid status to prefer the centroid containing scaffold in case of ties
    dplyr::arrange(desc(iscentroid)) %>% 
    dplyr::slice_max(`marker-scaffold-length`, n=1, with_ties = FALSE) %>%
    # dplyr::filter(`marker-scaffold-length` == max(`marker-scaffold-length`)) %>%
    dplyr::select(c(`cluster-id`, `marker-scaffold`, `marker-scaffold-length`)) %>%
    dplyr::rename(`cluster-longestscaffold` = `marker-scaffold`,
                  `cluster-longestscaffold-length` = `marker-scaffold-length`) %>%
    ungroup()

  # merge with the cluster info to establish link between centroid and 
  # the corresponding longest scaffold id
  cluster2longestscaffold = cluster2longestscaffold %>% 
    dplyr::left_join(clusters, by = c("cluster-id" = "cluster-id")) %>%
    dplyr::filter(iscentroid == 1) %>%
    dplyr::select(c(`cluster-id`, `cluster-longestscaffold`, 
                    `cluster-longestscaffold-length`, `cluster-size`,
                    `marker-id`, `marker-scaffold`, `marker-sequence`)) %>%
     dplyr::rename(`centroid-id` = `marker-id`,
                   `centroid-scaffold` = `marker-scaffold`)

  #write.table(clusters, 
  #            file.path(base, paste0("marker/", "rpsC_lf_centroids.faa.clusters.info.xls")), 
  #            row.names = F, col.names = T, sep = "\t", quote = F)
  #write.table(cluster2longestscaffold, 
  #            file.path(base, paste0("marker/", "rpsC_lf_centroids.faa.longestscaffold.info.xls")), 
  #            row.names = F, col.names = T, sep = "\t", quote = F)
  cluster2longestscaffold
}

marker_run_negbinomialmodels <- function(readcounts, FDR = 0.05) {
  FDR = 0.05
  readcounts_tibble = readcounts %>% tibble::as_tibble(rownames = "marker-id")
  
  marker_ids_all = readcounts_tibble %>% dplyr::select(`marker-id`)
  # use only 4.5 and 7.5 years samples
  # adjust metadata and readcounts matrix accordingly
  colData = metadata %>%
    dplyr::filter(fastq %in% colnames(readcounts)) %>%
    dplyr::select(fastq, treatment, depth, depth_consolidated, `treatment-length`, replicate, plot) %>%
    dplyr::filter(`treatment-length` %in% c("4.5", "7.5")) %>%
    dplyr::mutate_if(is.factor, as.character)
  readcounts_tibble = readcounts_tibble %>%
    dplyr::select(c("marker-id", colData %>% pull(fastq)))

  readcounts_means_depths = readcounts_tibble %>% 
    tidyr::pivot_longer(cols = -`marker-id`, names_to = "sample", values_to = "readcount") %>%
    dplyr::left_join(colData, by = c("sample" = "fastq")) %>%
    dplyr::select(`marker-id`, treatment, depth_consolidated, readcount) %>%
    dplyr::group_by(`marker-id`, treatment, depth_consolidated) %>%
    dplyr::summarise(readcount = mean(readcount)) %>%
    tidyr::pivot_wider(names_from = c(treatment, depth_consolidated),
                       values_from = readcount)

  dds_full = DESeqDataSetFromMatrix(countData = readcounts[, colData %>% pull(fastq)],
                                    colData = colData,
                                    design = ~ replicate + treatment + depth)
  geoMeans = apply(readcounts[, colData %>% pull(fastq)], 1, function(row) if (all(row == 0)) 0 else exp(mean(log(row[row != 0]))))
  dds_full <- estimateSizeFactors(dds_full, geoMeans = geoMeans)
  dds_full <- estimateDispersions(dds_full)
  dds_depth <- DESeq(dds_full, test = "LRT", sfType = "iterate",
                     reduced = ~ replicate + treatment)
  results_depth = results(dds_depth, format = "DataFrame", pAdjustMethod = "BH", independentFiltering = T, alpha = 0.1)
  results_depth = data.frame(marker = rownames(results_depth), results_depth) %>% tibble::as_tibble() %>% 
    dplyr::select(-c(baseMean, lfcSE, stat, log2FoldChange, pvalue)) %>%
    dplyr::filter(padj <= FDR) %>%
    dplyr::rename(padj_depth = padj) %>%
    dplyr::mutate(padj_depth = "S")
  results_depth = marker_ids_all %>% 
    dplyr::left_join(results_depth, by = c("marker-id" = "marker")) %>%
    dplyr::mutate(padj_depth = replace_na(padj_depth, "NS"))

  ### Treatment effect
  # test treatment effects separately per depth
  colData_subselect = colData %>% dplyr::filter(`treatment-length` %in% c("4.5", "7.5"))
  levels = list(`0_10` = c("0-10"),
                `10_30` = c("10-30"),
                `30_50` = c("30-45", "30-50"),
                `45_70` = c("45-60", "50-70"),
                `60_90` = c("60-80", "70-90"))
  results_treatment.list = list()
  for(i in 1:length(levels)) {
    cat(i, "\n")
    fastq_select = colData_subselect %>% dplyr::filter(depth %in% levels[[i]]) %>% dplyr::pull(fastq)
  
  #fastq_select = colData %>% dplyr::filter(depth %in% c("10-20", "10-30")) %>% dplyr::pull(fastq)
  #fastq_select = colData %>% dplyr::filter(depth %in% c("30-45", "30-50")) %>% dplyr::pull(fastq)
  #fastq_select = colData %>% dplyr::filter(depth %in% c("45-60", "50-70")) %>% dplyr::pull(fastq)
  #fastq_select = colData %>% dplyr::filter(depth %in% c("60-80", "70-90")) %>% dplyr::pull(fastq)

    dds_full = DESeqDataSetFromMatrix(countData = readcounts[, fastq_select],
                                      colData = colData %>% dplyr::filter(fastq %in% fastq_select),
                                      design = ~  treatment)
    geoMeans = apply(readcounts[, fastq_select], 1, function(row) if (all(row == 0)) 0 else exp(mean(log(row[row != 0]))))
    dds_full <- estimateSizeFactors(dds_full, geoMeans = geoMeans)
    dds_full <- estimateDispersions(dds_full)
    dds_treatment <- DESeq(dds_full, test = "Wald")

    dds_treatment_df = results(dds_treatment, format = "DataFrame", pAdjustMethod = "BH", independentFiltering = T, alpha = 0.1)
    dds_treatment_df = data.frame(marker = rownames(dds_treatment_df), dds_treatment_df) %>% tibble::as_tibble() %>% 
      dplyr::select(-c(baseMean, lfcSE, stat)) %>%
      dplyr::filter(padj <= FDR) %>%
      dplyr::mutate(depth_bin = names(levels)[i])
    results_treatment.list[[i]] = dds_treatment_df
  }
  results_treatment = do.call(bind_rows, results_treatment.list) %>%
    dplyr::select(marker, padj, depth_bin) %>%
    dplyr::mutate(depth_bin = paste0("padj_treatment", "_", depth_bin)) %>%
    dplyr::mutate(padj = "S") %>%
    tidyr::pivot_wider(names_from = depth_bin,
                       values_from = padj,
                       values_fill = "NS")
  results_treatment = marker_ids_all %>% 
    dplyr::left_join(results_treatment, by = c("marker-id" = "marker")) %>%
    dplyr::mutate(padj_treatment_0_10 = replace_na(padj_treatment_0_10, "NS"),
                  padj_treatment_10_30 = replace_na(padj_treatment_10_30, "NS"),
                  padj_treatment_30_50 = replace_na(padj_treatment_30_50, "NS"),
                  padj_treatment_45_70 = replace_na(padj_treatment_45_70, "NS"),
                  padj_treatment_60_90 = replace_na(padj_treatment_60_90, "NS"))

  results_significance = results_depth %>%
    dplyr::left_join(results_treatment, by = c("marker-id" = "marker-id"))
  #modelMatrix = model.matrix(~ plot  + treatment + depth, colData)
  #if (qr(modelMatrix)$rank < ncol(modelMatrix)) {
  #  if (any(apply(modelMatrix, 2, function(col) all(col == 0)))) {
  #

  #m1 <- model.matrix(~ plot + treatment_length + treatment + depth, colData)
  #design = ~Plot + Time_Point + Treat_Control + Depth
  #
  ##dds_lrt <- DESeq(dds, test = "LRT", sfType = "iterate",
  #                                    reduced = ~ treatment)
  results = list(readcounts_means_depths = readcounts_means_depths,
                 results_significance = results_significance)
  results
}

bins_categorizebyquality <- function(genome_clusterinfo.file) {
  # read genome cluster information
  genome_clusterinfo = readRDS(genome_clusterinfo.file) %>%
    dplyr::select(bin, classification, Completeness, Contamination) %>%
    dplyr::mutate(`mag_quality` = 
                      case_when(`Completeness` >= 90 & `Contamination` <= 5 ~ "high",
                                `Completeness` >= 50 & `Contamination` <= 10 ~ "medium",
                                `Completeness` < 50 & `Contamination` < 10 ~ "low",
                                is.na(Completeness) & is.na(Contamination) ~ "NA",
                                .default = "other")
                  ) %>%
    dplyr::mutate(`mag_quality_refined1` = 
                      case_when(`Completeness` >= 90 & `Contamination` <= 5 ~ "gt90__lt5",
                                `Completeness` >= 90 & between(`Contamination`, 5, 10) ~ "gt90__5_10",
                                `Completeness` >= 90 & between(`Contamination`, 10, 100) ~ "gt90__gt10",
                                between(`Completeness`, 50, 90) & `Contamination` <= 5 ~ "50_90__lt5",
                                between(`Completeness`, 50, 90) & between(`Contamination`, 5, 10) ~ "50_90__5_10",
                                between(`Completeness`, 50, 90) & between(`Contamination`, 10, 100) ~ "50_90__gt10",
                                `Completeness` < 50 & `Contamination` < 10 ~ "lt50__lt10",
                                `Completeness` < 50 & `Contamination` > 10 ~ "lt50__gt10",
                                is.na(Completeness) & is.na(Contamination) ~ "NA",
                                .default = "other")
                  ) %>%
    dplyr::mutate(`mag_quality_refined2` = 
                      case_when(`Completeness` >= 90 & `Contamination` <= 5 ~ "gt90__lt5",
                                `Completeness` >= 90 & between(`Contamination`, 5, 10) ~ "gt90__5_10",
                                `Completeness` >= 90 & between(`Contamination`, 10, 20) ~ "gt90__10_20",
                                `Completeness` >= 90 & between(`Contamination`, 20, 100) ~ "gt90__gt20",
                                between(`Completeness`, 80, 90) & `Contamination` <= 5 ~ "80_90__lt5",
                                between(`Completeness`, 80, 90) & between(`Contamination`, 5, 10) ~ "80_90__5_10",
                                between(`Completeness`, 80, 90) & between(`Contamination`, 10, 20) ~ "80_90__10_20",
                                between(`Completeness`, 80, 90) & between(`Contamination`, 20, 100) ~ "80_90__gt20",
                                between(`Completeness`, 50, 80) & `Contamination` <= 5 ~ "50_80__lt5",
                                between(`Completeness`, 50, 80) & between(`Contamination`, 5, 10) ~ "50_80__5_10",
                                between(`Completeness`, 50, 80) & between(`Contamination`, 10, 20) ~ "50_80__10_20",
                                between(`Completeness`, 50, 80) & between(`Contamination`, 20, 100) ~ "50_80__gt20",
                                `Completeness` < 50 & `Contamination` < 10 ~ "lt50__lt10",
                                `Completeness` < 50 & `Contamination` > 10 ~ "lt50__gt10",
                                is.na(Completeness) & is.na(Contamination) ~ "NA",
                                .default = "other")
                  )
}

read_tree <- function(file, cluster2longestscaffold, tiplabel2scaffold = F) {
  require(ape)
  # file = "/Users/ukaraoz/Work/soil-column-warming/mg/marker/rpsC_lf_centroids_wHugetal.mafft.trimal.faa.fastree"
  tree = read.tree(file)
  # restrict to tips from the dataset
  tips2select = grep("^Ga|^soilwarming", tree$tip.label, value = T)
  tree = keep.tip(tree, tips2select)

  if(tiplabel2scaffold == T) {
  # tree tips are ORF ids for the centroids, change them to the longest scaffold id
    tree$tip.label = tree$tip.label %>% tibble::as_tibble() %>%
      dplyr::rename(tip = value) %>%
      dplyr::left_join(cluster2longestscaffold, by = c("tip" = "centroid-id")) %>%
      dplyr::pull(`cluster-longestscaffold`)
  }
  tree
  #tree.tip2newname1 = tree$tip.label %>% tibble::as_tibble() %>%
  #  dplyr::rename(tip = value) %>%
  #  dplyr::anti_join(scaffold2phylo, by = c("tip" = "scaffold")) %>%
  #  dplyr::mutate(tip2 = tip) %>%
  #  dplyr::select(c("tip", "tip2"))
  #tree.tip2newname2 = tree$tip.label %>% tibble::as_tibble() %>%
  #  dplyr::rename(tip = value) %>%
  #  dplyr::inner_join(scaffold2phylo, by = c("tip" = "scaffold")) %>%
  #  dplyr::mutate(tip2 = paste0(`tip`, "_", `lineage`)) %>%
  #  dplyr::select(c("tip", "tip2"))
  #tree.tip2newname = bind_rows(tree.tip2newname1, tree.tip2newname2)
  #tree$tip.label = tree$tip.label %>% tibble::as_tibble() %>%
  #  dplyr::rename(tip = value) %>%
  #  dplyr::inner_join(tree.tip2newname, by = c("tip" = "tip")) %>% pull
}

marker_assigncolor2phyla <- function(rpsC_lf.centroids2lineage) {
  library(paletteer)
  colors = c(as.vector(paletteer::paletteer_d("ggsci::category10_d3")),
             as.vector(paletteer::paletteer_d("ggsci::default_ucscgb")))
  phyla_byfrequency_data = rpsC_lf.centroids2lineage %>% dplyr::count(phylum) %>% dplyr::arrange(desc(n))
  phyla_byfrequency = phyla_byfrequency_data %>% dplyr::pull(phylum)
  phyla2color = colors[1:length(phyla_byfrequency)]
  names(phyla2color) = phyla_byfrequency

  #family_byfrequency_data = rpsC_lf.centroids2lineage %>% dplyr::count(family) %>% dplyr::arrange(desc(n))
  #class_byfrequency_data = rpsC_lf.centroids2lineage %>% dplyr::count(class) %>% dplyr::arrange(desc(n))

  result = list(phyla_byfrequency = phyla_byfrequency_data, 
                phyla2color = phyla2color)
  result
}

marker_writetree_wphylum <- function(tree, rpsC_lf.centroids2lineage, outfile) {
  #outfile = "/Users/ukaraoz/Work/soil-column-warming/mg/marker/rpsC_lf_centroids_wHugetal.mafft.trimal.faa.wphylum.fastree"
  outfile = "/Users/ukaraoz/Work/soil-column-warming/mg/marker/rpsC_lf_centroids_wHugetal.mafft.trimal.faa.wfamily.fastree"
  newtiplabels = tree$tip.label %>% tibble::as_tibble() %>%
    dplyr::left_join(rpsC_lf.centroids2lineage, by = c("value" = "marker-id")) %>%
    dplyr::mutate(newtip = paste0(family, ":", value)) %>%
    dplyr::pull(newtip)
  newtree = tree
  newtree$tip.label = newtiplabels
  #write.tree(newtree, outfile)
  
}

marker_plottree <- function(tree, phyla2color) {
  #treebackup = tree
  #tips2select = tree$tip.label[1:2000]
  #tree = keep.tip(tree, tips2select)

  #phyla2color = marker_assigncolor2phyla(rpsC_lf.centroids2lineage)$phyla2color
  # remove plant and fungal (n=3e)
  rpsC_lf.centroids2lineage = rpsC_lf.centroids2lineage %>% dplyr::filter(!(phylum %in% c("d__Fungi", "d__Plant")))
  #treemetadata[tree_Actinomycetota$tip.label,]
  treemetadata = rpsC_lf.centroids2lineage %>% dplyr::select(`marker-id`, phylum, class, order, family) %>% as.data.frame()
  rownames(treemetadata) = treemetadata[, "marker-id"]
  
  tree = keep.tip(tree, rownames(treemetadata))
  
  ## useful for debugging
  #treeplot = ggtree(tree, layout="rectangular", size=0.05, open.angle=2) %<+% treemetadata +
  #  geom_tiplab(aes(label = paste0(family)), size = 0.4, offset = 0, linetype = "dotted", linesize = 1) +
  #  geom_text2(aes(subset=!isTip, label=paste0(node, ":", label)), size = 0.1, hjust=-.1)
  treemetadata_phylum = treemetadata[, c("phylum", "phylum")]
  treeplot = ggtree(tree, layout="fan", size=0.05, open.angle=20)
  treeplot1 = gheatmap(treeplot, treemetadata_phylum, offset=0.1, width=1/200, colnames = F, color = "white") +
    scale_fill_viridis_d(option="D", name="discrete\nvalue") +
    theme(legend.position = "none")
  ggsave(treeplot1, file = file.path(base, "temp_marker_treeplot.pdf"), width = 30, height = 30)


  
  treeplot1 = gheatmap(treeplot, treemetadata[, "phylum"], offset=0.1, width=1/200, colnames = F, color = "white") +
    scale_fill_manual(breaks = names(phyla2color), 
                      values = phyla2color) +
    theme(legend.position = "none")
   
  p1 <- gheatmap(circ, df, offset=.8, width=.2,
               colnames_angle=95, colnames_offset_y = .25) +
    scale_fill_viridis_d(option="D", name="discrete\nvalue")

    geom_tippoint(aes(color=phylum), size = 1) +
    scale_color_manual(values = phyla2color)
 
  treeplot1 = gheatmap(treeplot, treemetadata[, c("phylum", "phylum")], offset=0.1, width=1/200, colnames = F, color = "white") +
    scale_fill_manual(breaks = names(phyla2color), 
                      values = phyla2color) +
    theme(legend.position = "none")
  ggsave(treeplot, file = file.path(base, "marker_treeplot.pdf"), width = 10, height = 49)



  ### treeplot = ggtree(tree, layout="fan", size=0.5, open.angle=20)
  ### #treeplot = open_tree(treeplot, angle=10)
  ### hilight_extend = 0.2
  ### p <- treeplot %<+% mag2phylum + 
  ###   #geom_tippoint(aes(color=phylum), size = 1) + 
  ###   #geom_tiplab(aes(label = paste0(phylum, "/", label)), size = 2, offset = 0, linetype = "dotted", linesize = 3) + 
  ###   #geom_rootpoint(color="black", size=3) +
  ###   #geom_text2(aes(subset=!isTip, label=node), size = 2, hjust=-.3) +
  ###   geom_hilight(node = 493, fill = "#BBFFBBFF", extend = hilight_extend, align = "both") + # Acidobacteria
  ###   geom_hilight(node = 668, fill = "#999999FF", extend = hilight_extend, align = "both") + # Actinobacteria
  ###   geom_hilight(node = 395, fill = "#FFBBFFFF", extend = hilight_extend, align = "both") + # Alphaproteobacteria
  ###   geom_hilight(node = 390, fill = "#FFB6DBFF", extend = hilight_extend, align = "both") + # Betaprotecobacteria
  ###   geom_hilight(node = 355, fill = "#B66DFFFF", extend = hilight_extend, align = "both") + # Chloroflexi
  ###   geom_hilight(node = 650, fill = "#6DB6FFFF", extend = hilight_extend, align = "both") + # Deltaepsilon
  ###   geom_hilight(node = 490, fill = "#B6DBFFFF", extend = hilight_extend, align = "both") + # Gemmatiomonas
  ###   geom_hilight(node = 644, fill = "#920000FF", extend = hilight_extend, align = "both") + # Nitrospinae
  ###   geom_hilight(node = 626, fill = "#DB6D00FF", extend = hilight_extend, align = "both") + # Rokubacteria
  ###   geom_hilight(node = 659, fill = "#24FF24FF", extend = hilight_extend, align = "both") + # Thermodesulfobacteria
  ###   geom_hilight(node = 477, fill = "#FFFF6DFF", extend = hilight_extend, align = "both") + # Verrucomicrobia
  ###   #scale_color_manual(values = phylumcolorvector) +
  ###   theme(legend.position = "none")
  ### p1 = gheatmap(p, results_lrt_treatment_summary_df[, c("0to10cmGIG", "0to10cmP13", "0to10cmP12", "0to10cmSC")], 
  ###               offset=0.1, width=0.1, colnames = F, color = "black") +
  ###   scale_fill_manual(breaks=c("NS", "+", "-"), 
  ###                     values=c("gray100", "red", "blue"), name="treatment change") +
  ###   theme(legend.position = "none")
  ### p2 = p1 + new_scale_fill()
  ### p3 = gheatmap(p2, meancoverage_bysite_df[, c("GIG_0to10cm_Control", "P13_0to10cm_Control", "P12_0to10cm_Control", "SC_0to10cm_Control")], 
  ###               low = "white", high = "red", offset=0.8, width=0.1, colnames = F) +
  ###   theme(legend.position = "none", plot.margin=grid::unit(c(0,0,0,0), "null"))
  ### 
  ### ggsave(p3, file = tree_plot, width = 12, height = 12)



  treeplot1 = ggtree(tree, layout="rectangular", size=0.05, open.angle=2) +
    geom_hilight(node = 6485, fill = "#BBFFBBFF", extend = 0.2, align = "both") +
    geom_hilight(node = 5393, fill = "#999999FF", extend = 0.2, align = "both") +
    geom_hilight(node = 4691, fill = "#FFBBFFFF", extend = 0.2, align = "both") +
    geom_hilight(node = 6485, fill = "#FFB6DBFF", extend = 0.2, align = "both") +
    geom_hilight(node = 5370, fill = "#B66DFFFF", extend = 0.2, align = "both") +
    geom_hilight(node = 4514, fill = "#B66DFF66", extend = 0.2, align = "both") +
    geom_hilight(node = 4453, fill = "#566DFF66", extend = 0.2, align = "both") +
    geom_hilight(node = 4602, fill = "#B66FFF66", extend = 0.2, align = "both") +
    geom_hilight(node = 3823, fill = "#920000FF", extend = 0.2, align = "both") +
    geom_hilight(node = 6615, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3661, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 6976, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3642, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 6964, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3758, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3657, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3628, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3624, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 6996, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 7002, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3602, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 7039, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3595, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3542, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3538, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3563, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 7057, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3558, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 7067, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 7047, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3552, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 3584, fill = "#DB6D00FF", extend = 0.2, align = "both") +
    geom_hilight(node = 4339, fill = "#24FF24FF", extend = 0.2, align = "both") +
    geom_hilight(node = 6385, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 4641, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 4305, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 3792, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 6451, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 4678, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 6474, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 4440, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 4297, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 5367, fill = "#FFFF6DFF", extend = 0.2, align = "both") +
    geom_hilight(node = 5369, fill = "#FFFF6DFF", extend = 0.2, align = "both")
  treeplot1 = treeplot1  %<+% treemetadata +
    geom_tiplab(aes(label = paste0(family)), size = 0.4, offset = 0, linetype = "dotted", linesize = 1) +
    geom_text2(aes(subset=!isTip, label=paste0(node, ":", label)), size = 0.2, hjust=-.1)
  ggsave(treeplot1, file = file.path(base, "marker_treeplot1.pdf"), width = 10, height = 49)

      ## ---d__Bacteria;p__Actinomycetota 994   Node 5393: 974 actinos
      ## ---d__Bacteria;p__Pseudomonadota 706
      ##    d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria 357  Node 6615, 
      ##    d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria 97  Node 3661
      ##    d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Sphingomonadales 13 Node 6964
      ##    d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Caulobacterales  22 Node 3758
      ##    d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Rhizobiales 
      ##       Node 6976, 3657, 3642, 3628, 3624, 6996, 7002, 3602, 7039, 3595, 3542, 3538, 3563, 7057, 3558, 7067, 7047, 3552, 3584
      ##       3575, 3582, 7045, 3549
      ## ---d__Bacteria;p__Chloroflexota 669    Node 4691: 652 Chloro/Dormibacterota
      ## ---d__Bacteria;p__Acidobacteriota 477   Node 3823
      ## ---d__Bacteria;p__Verrucomicrobiota 130  Node 6485: 128 
      ## ---d__Archaea;p__Thermoproteota  89  Node 4514
      ## ---d__Bacteria;p__Myxococcota  88    Node 4339
      ## ---d__Bacteria;p__Gemmatimonadota  66  Node 6385
      ## ---d__Bacteria;p__Planctomycetota  59  Node 4453
      ## ---d__Archaea;p__Thermoplasmatota  39  Node 4602
      ## ---d__Bacteria;p__Patescibacteria  34   Node 4641
      ## ---d__Bacteria;p__Desulfobacterota_B  32   Node 4305
      ## ---d__Bacteria;p__Methylomirabilota  26   Node 3792
      ## ---d__Bacteria;p__Bacillota  24  Node 5370: 24 p__Bacillota
      ## ---d__Bacteria;p__Bacteroidota  24  Node 6451
      ## ---d__Bacteria;p__Eremiobacterota  13   Node 4678
      ## ---d__Bacteria;p__Eisenbacteria  11    Node 6474
      ## ---d__Bacteria;p__CSP1-3   9    Node 4440
      ## d__Bacteria;p__Dormibacterota   9
      ## ---d__Bacteria;p__Cyanobacteriota   6   Node 4676
      ## ---d__Bacteria;p__Nitrospirota   6   Node 4297
      ## ---d__Bacteria;p__Elusimicrobiota   4   Node 4673
      ## ---d__Bacteria;p__Armatimonadota   3   Node 5367
      ## ---d__Bacteria;p__Bacillota_E   2   Node 5369
      ## ---d__Bacteria;p__Dependentiae   2    Node 6383
      ## d__Fungi;p__unclassified   2
      ## d__Bacteria;p__Bdellovibrionota   1
      ## d__Bacteria;p__Chlamydiota   1
      ## d__Bacteria;p__Nitrospinota_B   1
      ## d__Plant;p__unclassified   1

  # treeplot %<+% treemetadata + 
  #   geom_tippoint(aes(color=phylum), size = 3) + 
  #   geom_tiplab(aes(label = paste0(phylum, "/", label)), size = 2, offset = 0, linetype = "dotted", linesize = 3) + 
 # 
  # p1 = gheatmap(p, results_lrt_treatment_summary_df[, c("0to10cmGIG", "0to10cmP13", "0to10cmP12", "0to10cmSC")], 
  #             offset=0.1, width=0.1, colnames = F, color = "black") +
  # scale_fill_manual(breaks=c("NS", "+", "-"), 
  #                   values=c("gray100", "red", "blue"), name="treatment change") +
  # theme(legend.position = "none")
}

read_drep_output <- function(drep_dir) {
  #drep_dir = "/Users/ukaraoz/Work/nick/binning/metaspades_repcoassembly/dastool_bins_dRep_comp50cont25/data_tables"
  files = c("Bdb.csv", "Cdb.csv", "CdbF.csv", "Chdb.csv", 
            "Ndb.csv", "Sdb.csv", "Wdb.csv", "Widb.csv", "genomeInfo.csv", "genomeInformation.csv")
  # Bdb: Genome input locations, filenames, and lengths
  # Cdb: Primary cluster, Secondary cluster, and information on clustering method for each genome
  # Chdb: CheckM results for all genomes
  # Mdb: Pair-wise Mash comparison results
  # Ndb: Secondary comparison results
  # Tdb: Taxonomy (as determined by centrifuge)
  # Sdb: The score of each genome
  # Wdb: The cluster and score of de-replicated genomes
  # Widb: Useful checkM information on de-replicated genomes
  # genomeInfo: all genomes to filter

  for(f in 1:length(files)) {
    temp = read.table(file.path(drep_dir, files[f]), sep = ",", header = T, check.names = F, comment.char = "") %>% as_tibble()
    #rm(get(sub(".csv", "", files[f])))
    assign(sub(".csv", "", files[f]), temp)
  }
  
  # Chdb has all the genomes, unfiltered
  genome_clusterinfo = Chdb %>%
    dplyr::select(c("Bin Id", "Completeness", "Contamination", "Strain heterogeneity", 
                    "# scaffolds", "# contigs", "N50 (scaffolds)", "N50 (contigs)",
                    "Mean scaffold length (bp)", "Mean contig length (bp)", "Longest scaffold (bp)", "Longest contig (bp)")) %>%
    
    dplyr::rename("bin" = "Bin Id")
  
  # Cdb has the filtered genomes
  Cdb = Cdb %>%
    dplyr::select(c("genome", "primary_cluster", "secondary_cluster"))

  # Widb has the cluster representative
  Widb = Widb %>%
    dplyr::select(c("genome", "cluster_members", "closest_cluster_member", "furthest_cluster_member", "completeness_metric", "contamination_metric"))
  
  Cdb = Cdb %>%
    dplyr::left_join(Widb, keep = T, by = c("genome" = "genome")) %>%
    dplyr::mutate_all(list(~replace(., which(is.na(.)), "-"))) %>%
    dplyr::mutate(`bin-type` = case_when(`genome.y` != "-" ~ "cluster-representative",
                                         `genome.y` == "-" ~ "cluster-member")) %>%
    dplyr::select(c("genome.x", "bin-type", "primary_cluster", "secondary_cluster", "cluster_members", "closest_cluster_member", "furthest_cluster_member", "completeness_metric", "contamination_metric")) %>%
    dplyr::rename(genome = `genome.x`)

  genome_clusterinfo = genome_clusterinfo %>%
    dplyr::left_join(Cdb, keep = T, by = c("bin" = "genome")) %>%
    dplyr::mutate_if(is.character, list(~replace(., which(is.na(.)), "-"))) %>%
    dplyr::mutate(`bin-type` = case_when(`genome` != "-" ~ `bin-type`,
                                         `genome` == "-" ~ "failed-filters")) %>%
    dplyr::mutate(bin = sub(".fa", "", bin)) %>%
    dplyr::select(c("bin", "genome", `bin-type`, "primary_cluster", "secondary_cluster", "cluster_members", everything()))
  genome_clusterinfo
}

count_binsbymethod <- function(dir, method) {
  if(method == "maxbin") {
    bins.dir = file.path(dir, "maxbin/bins")
    nbins = length(grep(".fasta$", dir(bins.dir)))
  }
  if(method == "metabat") {
    bins.dir = file.path(dir, "metabat")
    nbins = length(grep(".fa$", dir(bins.dir)))
  }
  if(method == "cocacola") {
    bins.dir = file.path(dir, "cocacola/bins")
    nbins = length(grep(".fa$", dir(bins.dir)))
  }
  if(method == "dastool") {
    bins.dir = file.path(dir, "dastool")
    bins.dir.inner = grep("bins$", dir(bins.dir), value = T)
    bins.dir = file.path(bins.dir, bins.dir.inner)
    nbins = length(grep(".fa$", dir(bins.dir)))
  }
  nbins
}

cv <- function(x, na.rm = FALSE)  {
  sd(x, na.rm = na.rm)/mean(x, na.rm = na.rm)
}

binarize=function(x,threshold=NA) {
  matd=x
  if(is.na(threshold))
    {
    threshold=min(x)+(max(x)-min(x))/2
    print(paste("Threshold: ",threshold))
    }

  matd[matd<=threshold]=0
  matd[matd>threshold]=1
  matd
}

read_assembly_stats <- function(file) {
  #assembly_stats.file = "/Users/ukaraoz/Work/soil-column-warming/mg/results/soilwarming-mg-assembly-stats.txt"
  assembly_stats = read.table(assembly_stats.file, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    dplyr::filter(Genome != "unmapped")
  mapping_unmapped = read.table(mapping.file, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    select(Genome, ends_with(".fastq Relative Abundance (%)")) %>% 
    dplyr::filter(Genome == "unmapped")

}

read_coverm_genome <- function(coverm_outfile) {
  #mapping.file = "/Users/ukaraoz/Work/soil-column-warming/mg/binning/pooledderep_bins.vs.allreads.covermout.txt"
  mapping = read.table(coverm_outfile, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    dplyr::filter(Genome != "unmapped")
  mapping_unmapped = read.table(coverm_outfile, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    dplyr::select(Genome, ends_with(" Relative Abundance (%)")) %>% 
    dplyr::filter(Genome == "unmapped") %>% 
    dplyr::rename_with(stringr::str_replace, 
                       pattern = ".anqdpht.fastq.gz Relative Abundance \\(%\\)|.filter-METAGENOME.fastq.gz Relative Abundance \\(%\\)",
                       replacement = "") %>%
    dplyr::select(-Genome)
  percentreads_mapped_temp = 100 - mapping_unmapped
  percentreads_mapped = data.frame(fastq = colnames(percentreads_mapped_temp), 
                                   percentreads_mapped = as.numeric(percentreads_mapped_temp[1,]))
  #colnames(mapping) = gsub("scaffoldswrploci.fa-vs-", "", colnames(mapping))

  relabundance = mapping %>% select(Genome, ends_with(" Relative Abundance (%)")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Relative Abundance \\(%\\)|.filter-METAGENOME.fastq.gz Relative Abundance \\(%\\)",
                replacement = "") %>%
    column_to_rownames(var = "Genome")

  relabundance_withinmapped = relabundance %>%
    mutate(across(, ~ ./sum(.)*100))

  readcounts = mapping %>% select(Genome, ends_with(" Read Count")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Read Count|.filter-METAGENOME.fastq.gz Read Count",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  readsperbase = mapping %>% select(Genome, ends_with(" Reads per base")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Reads per base|.filter-METAGENOME.fastq.gz Reads per base",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  meancoverage = mapping %>% select(Genome, ends_with(" Trimmed Mean")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Trimmed Mean|.filter-METAGENOME.fastq.gz Trimmed Mean",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  rpkm = mapping %>% select(Genome, ends_with(" RPKM")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz RPKM|.filter-METAGENOME.fastq.gz RPKM",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  coverm_results = list()
  coverm_results[["relabundance"]] = relabundance
  coverm_results[["relabundance_unmapped"]] = mapping_unmapped
  coverm_results[["relabundance_withinmapped"]] = relabundance_withinmapped
  coverm_results[["readcounts"]] = readcounts
  coverm_results[["readsperbase"]] = readsperbase
  coverm_results[["meancoverage"]] = meancoverage
  coverm_results[["rpkm"]] = rpkm
  coverm_results[["percentreads_mapped"]] = percentreads_mapped
  return(coverm_results)
}


#######
# normalize coverm MAG mean coverage and read counts for sequencing depth
# average over for samples with multiple fastqs
#######
normalize_coverm_genome <- function(metadata_file, fastq2bp_file, coverm_outfile) {
  # fastq2bp
  fastq2bp = read.table(fastq2bp_file, sep = "\t", header = T, check.names = F, comment.char = "") %>% tibble::as_tibble() %>%
    dplyr::mutate(across('fastq', str_replace, '.filter-METAGENOME.fastq.gz|.anqdpht.fastq.gz', ''))
  
  metadata = read_metadata(metadata_file)
  # separate samples with multiple fastqs into separate rows
  samples = metadata %>% pull(sample) %>% unique()
  metadata = metadata %>% 
    dplyr::select(sample, fastq, plot, replicate, treatment, depth, depth_consolidated, date, `treatment-length`, date_depth, pch, color) %>% 
    tidyr::separate_rows(fastq, sep = ',') %>%
    dplyr::left_join(fastq2bp, by = c("fastq" = "fastq"))# %>%
  all_fastqs = metadata %>% pull(fastq) %>% unique()
  
  # MAG coverage
  coverm_outfile = file.path(base, "binning/pooledderep_bins.vs.allreads.covermout.txt")
  coverm_results = read_coverm_genome(coverm_outfile)
  readcounts = coverm_results[["readcounts"]]
  colnames(readcounts) = sub(".filter-METAGENOME.fastq.gz|.anqdpht.fastq.gz", "", colnames(readcounts))
  readcounts_norm = readcounts

  meancoverage = coverm_results[["meancoverage"]]
  colnames(meancoverage) = sub(".filter-METAGENOME.fastq.gz|.anqdpht.fastq.gz", "", colnames(meancoverage))
  meancoverage_norm = meancoverage

  relabundance_withinmapped = coverm_results[["relabundance_withinmapped"]]
  colnames(relabundance_withinmapped) = sub(".filter-METAGENOME.fastq.gz|.anqdpht.fastq.gz", "", colnames(relabundance_withinmapped))

  relabundance = coverm_results[["relabundance"]]
  colnames(relabundance) = sub(".filter-METAGENOME.fastq.gz|.anqdpht.fastq.gz", "", colnames(relabundance))

  for(i in 1:length(all_fastqs)) {
    nbp = fastq2bp %>% filter(fastq == all_fastqs[i]) %>% select(bp) %>% as.numeric
    meancoverage_norm[, all_fastqs[i]] = (meancoverage[, all_fastqs[i]]/nbp)*100000000
    readcounts_norm[, all_fastqs[i]] = (readcounts[, all_fastqs[i]]/nbp)*100000000
  }
  
  # average over fastqs for samples with multiple fastqs
  temp = metadata %>% 
    group_by(sample) %>% filter(n()>1)
  samples_duplicated = temp %>% pull(sample) %>% unique
  for(i in 1:length(samples_duplicated)) {
    this.fastqs = temp %>% filter(sample == samples_duplicated[i]) %>% pull(fastq)
    meancoverage[, this.fastqs[1]] = (meancoverage[, this.fastqs[1]] + meancoverage[, this.fastqs[2]])/2
    meancoverage = meancoverage[, !(colnames(meancoverage) %in% this.fastqs[2])]
  
    meancoverage_norm[, this.fastqs[1]] = (meancoverage_norm[, this.fastqs[1]] + meancoverage_norm[, this.fastqs[2]])/2
    meancoverage_norm = meancoverage_norm[, !(colnames(meancoverage_norm) %in% this.fastqs[2])]
  
    readcounts[, this.fastqs[1]] = round((readcounts[, this.fastqs[1]] + readcounts[, this.fastqs[2]])/2)
    readcounts = readcounts[, !(colnames(readcounts) %in% this.fastqs[2])]
  
    readcounts_norm[, this.fastqs[1]] = (readcounts_norm[, this.fastqs[1]] + readcounts_norm[, this.fastqs[2]])/2
    readcounts_norm = readcounts_norm[, !(colnames(readcounts_norm) %in% this.fastqs[2])]
  
    relabundance_withinmapped[, this.fastqs[1]] = (relabundance_withinmapped[, this.fastqs[1]] + relabundance_withinmapped[, this.fastqs[2]])/2
    relabundance_withinmapped = relabundance_withinmapped[, !(colnames(relabundance_withinmapped) %in% this.fastqs[2])]
  
    relabundance[, this.fastqs[1]] = (relabundance[, this.fastqs[1]] + relabundance[, this.fastqs[2]])/2
    relabundance = relabundance[, !(colnames(relabundance) %in% this.fastqs[2])]
  }

  fastq2rename <- setNames(metadata$fastq, metadata$sample)
  meancoverage_norm = meancoverage_norm %>% 
    dplyr::rename(any_of(fastq2rename))

  readcounts_norm = readcounts_norm %>% 
    dplyr::rename(any_of(fastq2rename))

  relabundance_withinmapped = relabundance_withinmapped %>%
    dplyr::rename(any_of(fastq2rename))

  relabundance = relabundance %>%
    dplyr::rename(any_of(fastq2rename))

  coverm_results_norm = list()
  coverm_results_norm[["meancoverage_norm"]] = meancoverage_norm
  coverm_results_norm[["readcounts_norm"]] = readcounts_norm
  coverm_results_norm[["relabundance_withinmapped"]] = relabundance_withinmapped
  coverm_results_norm[["relabundance"]] = relabundance
  return(coverm_results_norm)
}

read_coverm_marker <- function(coverm_file) {
  #coverm_file = file.path(base, "results/rpsC.scaffoldswrploci.fa-vs-101samples.coverm.txt")

  mapping = read.table(coverm_file, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble()
  colnames(mapping) = gsub("rpsC.scaffoldswrploci.fa-vs-|rpsC_lf.centroids.faa.longestscaffold.fa-vs-", "", colnames(mapping))

  meancoverage = mapping %>% select(starts_with("Contig") | ends_with("-sorted Mean")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted Mean", replacement = "") %>%
    column_to_rownames(var = "Contig")

  trimmedmeancoverage = mapping %>% select(starts_with("Contig") | ends_with("-sorted Trimmed Mean")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted Trimmed Mean", replacement = "") %>%
    column_to_rownames(var = "Contig")

  coveredbases = mapping %>% select(starts_with("Contig") | ends_with("-sorted Covered Bases")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted Covered Bases", replacement = "") %>%
    column_to_rownames(var = "Contig")

  variance = mapping %>% select(starts_with("Contig") | ends_with("-sorted Variance")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted Variance", replacement = "") %>%
    column_to_rownames(var = "Contig")

  length = mapping %>% select(starts_with("Contig") | ends_with("-sorted Length")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted Length", replacement = "") %>%
    column_to_rownames(var = "Contig")

  readcounts = mapping %>% select(starts_with("Contig") | ends_with("-sorted Read Count")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted Read Count", replacement = "") %>%
    column_to_rownames(var = "Contig")

  readsperbase = mapping %>% select(starts_with("Contig") | ends_with("-sorted Reads per base")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted Reads per base", replacement = "") %>%
    column_to_rownames(var = "Contig")

  rpkm = mapping %>% select(starts_with("Contig") | ends_with("-sorted RPKM")) %>% 
    rename_with(stringr::str_replace, pattern = "-sorted RPKM", replacement = "") %>%
    column_to_rownames(var = "Contig")

  coverm_results = list()
  coverm_results[["meancoverage"]] = meancoverage
  coverm_results[["trimmedmeancoverage"]] = trimmedmeancoverage
  coverm_results[["coveredbases"]] = coveredbases
  coverm_results[["variance"]] = variance
  coverm_results[["length"]] = length
  coverm_results[["readcounts"]] = readcounts
  coverm_results[["readsperbase"]] = readsperbase
  coverm_results[["rpkm"]] = rpkm
  return(coverm_results)
}

read_coverm_readcounts <- function(file) {
  #file = "/Users/ukaraoz/Work/russellranch/results/annot/rps3/meancoverage_99pid.readcounts.txt"
  readcounts = read.table(file, sep = "\t", header = T)
  colnames(readcounts) = gsub("RussellRanch_ALL.rps3_centroidslongestscaffold.vs.|.sorted.Read.Count", "", colnames(readcounts))
  readcounts = readcounts %>% tbl_df %>%
    dplyr::rename(cluster.longestscaffold = Contig) %>%
    dplyr::inner_join(rps3centroid, by = c("cluster.longestscaffold" = "cluster.longestscaffold")) %>%
    dplyr::select(-cluster, -cluster.size, -cluster.longestscaffoldlength) %>%
    dplyr::select(c("cluster.longestscaffold", "centroid.orf", everything()))
  return(readcounts)
}

# setup and run treatment (control/heated) effect tests with linear mixed effect model
genomeabundance_treatment_lme <- function(i, genomes_date_depth2test) {
  genome_select = genomes_date_depth2test %>% dplyr::slice(i) %>% pull(genome)
  date_select = genomes_date_depth2test %>% dplyr::slice(i) %>% pull(date)
  depth_select = genomes_date_depth2test %>% dplyr::slice(i) %>% pull(depth)
  temp = meancoverage_norm_long %>%
    dplyr::filter(genome == genome_select) %>%
    dplyr::filter((date == date_select) & 
                  (depth == depth_select))

  treatment_means = temp %>% dplyr::group_by(treatment) %>%
    summarize(Mean = mean(norm_coverage, na.rm=TRUE))
  control_mean = treatment_means %>% dplyr::filter(treatment == "control") %>% dplyr::pull(Mean)
  heated_mean = treatment_means %>% dplyr::filter(treatment == "heated") %>% dplyr::pull(Mean)

  coverage_means = c("control_mean" = control_mean, "heated_mean" = heated_mean)
  coverage_sum = temp %>% pull(norm_coverage) %>% sum()

  if(coverage_sum != 0) {
    lme_result = nlme::lme(norm_coverage ~ treatment, random = ~1|replicate, method="REML", data = temp)
    lme_result_p = data.frame(genome = genome_select,
                              date = paste0(date_select, collapse = "_"),
                              depth = paste0(depth_select, collapse = "_"), 
                              p = as.numeric(summary(lme_result)$tTable["treatmentheated","p-value"]))
    lme_result_anova = anova(lme_result)
    lme_result_anovap = data.frame(genome = genome_select,
                                   date = paste0(date_select, collapse = "_"), 
                                   depth = paste0(depth_select, collapse = "_"),
                                   factor = rownames(lme_result_anova), 
                                   p = as.numeric(lme_result_anova[, "p-value"]))
  } else {
    lme_result_p = data.frame(genome = genome_select, 
                              date = paste0(date_select, collapse = "_"),
                              depth = paste0(depth_select, collapse = "_"), 
                              p = NA)
    lme_result_anovap = data.frame(genome = genome_select, 
                                   date = paste0(date_select, collapse = "_"),
                                   depth = paste0(depth_select, collapse = "_"), 
                                   factor = c("(Intercept)", "treatmentheated"),
                                   p = c(NA,NA))
  }
  results = data.frame(lme_result_p, 
                       control_mean = control_mean,
                       heated_mean = heated_mean)
  results

  #temp_nlme = nlme::lme(nsaf ~ depth*treatment, random = ~1|plot, method="REML", data = temp)
  #pvalues1 = c(trait, summary(temp_nlme)$tTable[, 5])
  #pvalues1
  #anova(temp_nlme)
  ##check assumptions graphically
  #hist(temp_nlme$residuals, freq=FALSE) 
  #F=fitted(M1b_b)
  #R=residuals(M1b_b)
  # The p values reported are those from the t tests of the summary.lme function of best-fit model. 
  # We report conditional R2 values calculated using the rsquared command 
  # in the piecewiseSEM package.

  ### cs1 <- corARMA(form = ~ Datect |UID, p = 1, q = 0) #what I could get to converge
  ### cs2 <- corARMA(form = ~ Datect |UID, p = 0, q = 2) #what I could get to converge
  ### M1a=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit,
  ###         random=~1|UID, method="REML") #start here because repeated measures on the same wells
  ### M1b=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit,
  ###         random=~1|UID, method="REML", correlation = corCAR1(form = ~Datect | UID))
  ### M1c=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit, 
  ###          random=~1|UID, method="REML", correlation = cs1)
  ### M1d=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit, 
  ###         random=~1|UID, method="REML", correlation = cs2)
  ### anova(M1a, M1b, M1c, M1d)  #M1a best, no correlation structure needed

  #graphical checks
  ## F=fitted(fitAT2)
  ## R=residuals(fitAT2, type="normalized")
  ## 
  ## N=!is.na(dataARQ_sum$Temp.m)
  ## Rfull=vector(length=length(dataARQ_sum$Temp.m))
  ## Rfull=NA
  ## Rfull[N]=R
  ## 
  ## op=par(mfrow=c(2,3), mar=c(5,4,1,1))
  ## plot(F, R)
  ## boxplot(Rfull~dataARQ_sum$YMo)
  ## plot(Rfull~dataARQ_sum$VWC.m)
  ## boxplot(Rfull~dataARQ_sum$Plot)
  ## boxplot(Rfull~dataARQ_sum$Depth) 
  ## boxplot(Rfull~dataARQ_sum$UID)
  ## par(op)

  ## piecewiseSEM::rsquared(fitAT2)
  ###
}

genomeabundance_depth_lme <- function(i, genomes_date_treatment2test) {
  genome_select = genomes_date_treatment2test %>% dplyr::slice(i) %>% pull(genome)
  date_select = genomes_date_treatment2test %>% dplyr::slice(i) %>% pull(date)
  treatment_select = genomes_date_treatment2test %>% dplyr::slice(i) %>% pull(treatment)
  temp = meancoverage_norm_long %>%
    dplyr::filter(genome == genome_select) %>%
    dplyr::filter((date == date_select) & 
                  (treatment == treatment_select))

  depth_means = temp %>% dplyr::group_by(depth) %>%
    summarize(Mean = mean(norm_coverage, na.rm=TRUE))
  if(date_select == "052016") {
    depth_1020_052016_mean = depth_means %>% dplyr::filter(depth == "10-20") %>% dplyr::pull(Mean)
    depth_5060_052016_mean = depth_means %>% dplyr::filter(depth == "50-60") %>% dplyr::pull(Mean)
    depth_8090_052016_mean = depth_means %>% dplyr::filter(depth == "80-90") %>% dplyr::pull(Mean)
    depth_010_062018_mean = NA
    depth_1030_062018_mean = NA
    depth_3045_062018_mean = NA
    depth_4560_062018_mean = NA
    depth_6080_062018_mean = NA
    depth_010_052021_mean = NA
    depth_1030_052021_mean = NA
    depth_3050_052021_mean = NA
    depth_5070_052021_mean = NA
    depth_7090_052021_mean = NA
  }
  if(date_select == "062018") {
    depth_1020_052016_mean = NA
    depth_5060_052016_mean = NA
    depth_8090_052016_mean = NA
    depth_010_062018_mean = depth_means %>% dplyr::filter(depth == "0-10") %>% dplyr::pull(Mean)
    depth_1030_062018_mean = depth_means %>% dplyr::filter(depth == "10-30") %>% dplyr::pull(Mean)
    depth_3045_062018_mean = depth_means %>% dplyr::filter(depth == "30-45") %>% dplyr::pull(Mean)
    depth_4560_062018_mean = depth_means %>% dplyr::filter(depth == "45-60") %>% dplyr::pull(Mean)
    depth_6080_062018_mean = depth_means %>% dplyr::filter(depth == "60-80") %>% dplyr::pull(Mean)
    depth_010_052021_mean = NA
    depth_1030_052021_mean = NA
    depth_3050_052021_mean = NA
    depth_5070_052021_mean = NA
    depth_7090_052021_mean = NA
  }
  if(date_select == "052021") {
    depth_1020_052016_mean = NA
    depth_5060_052016_mean = NA
    depth_8090_052016_mean = NA
    depth_010_062018_mean = NA
    depth_1030_062018_mean = NA
    depth_3045_062018_mean = NA
    depth_4560_062018_mean = NA
    depth_6080_062018_mean = NA
    depth_010_052021_mean = depth_means %>% dplyr::filter(depth == "0-10") %>% dplyr::pull(Mean)
    depth_1030_052021_mean = depth_means %>% dplyr::filter(depth == "10-30") %>% dplyr::pull(Mean)
    depth_3050_052021_mean = depth_means %>% dplyr::filter(depth == "30-50") %>% dplyr::pull(Mean)
    depth_5070_052021_mean = depth_means %>% dplyr::filter(depth == "50-70") %>% dplyr::pull(Mean)
    depth_7090_052021_mean = depth_means %>% dplyr::filter(depth == "70-90") %>% dplyr::pull(Mean)
  }
  depth_means = data.frame("depth_1020_052016_mean" = depth_1020_052016_mean, 
                           "depth_5060_052016_mean" = depth_5060_052016_mean, 
                           "depth_8090_052016_mean" = depth_8090_052016_mean, 
                           "depth_010_062018_mean" = depth_010_062018_mean, 
                           "depth_1030_062018_mean" = depth_1030_062018_mean, 
                           "depth_3045_062018_mean" = depth_3045_062018_mean, 
                           "depth_4560_062018_mean" = depth_4560_062018_mean, 
                           "depth_6080_062018_mean" = depth_6080_062018_mean, 
                           "depth_010_052021_mean" = depth_010_052021_mean, 
                           "depth_1030_052021_mean" = depth_1030_052021_mean, 
                           "depth_3050_052021_mean" = depth_3050_052021_mean, 
                           "depth_5070_052021_mean" = depth_5070_052021_mean, 
                           "depth_7090_052021_mean" = depth_7090_052021_mean)
  coverage_sum = temp %>% pull(norm_coverage) %>% sum()

  if(coverage_sum != 0) {
    lme_result = nlme::lme(norm_coverage ~ depth, random = ~1|replicate, method="REML", data = temp)
    lme_result_p = data.frame(genome = genome_select,
                              date = paste0(date_select, collapse = "_"),
                              treatment = paste0(treatment_select, collapse = "_"), 
                              p = as.numeric(anova(lme_result)[["p-value"]][2]),
                              depth_means)
  } else {
    lme_result_p = data.frame(genome = genome_select,
                              date = paste0(date_select, collapse = "_"),
                              treatment = paste0(treatment_select, collapse = "_"), 
                              p = NA,
                              depth_means)
  }
  results = lme_result_p
  results
}

# setup and run treatment (control/heated) effect tests with linear mixed effect model
weightedtrait_treatment_lme <- function(i, traits_date_depth2test) {
  trait_select = traits_date_depth2test %>% dplyr::slice(i) %>% pull(trait)
  date_select = traits_date_depth2test %>% dplyr::slice(i) %>% pull(date)
  depth_select = traits_date_depth2test %>% dplyr::slice(i) %>% pull(depth)
  temp = samples_by_traits_long %>%
    dplyr::filter(trait == trait_select) %>%
    dplyr::filter((date == date_select) & 
                  (depth == depth_select))

  treatment_means = temp %>% dplyr::group_by(treatment) %>%
    summarize(Mean = mean(coverage_weighted_value, na.rm=TRUE))
  control_mean = treatment_means %>% dplyr::filter(treatment == "control") %>% dplyr::pull(Mean)
  heated_mean = treatment_means %>% dplyr::filter(treatment == "heated") %>% dplyr::pull(Mean)

  weighted_value_means = c("control_mean" = control_mean, "heated_mean" = heated_mean)
  weighted_value_sum = temp %>% pull(coverage_weighted_value) %>% sum()

  if(weighted_value_sum != 0) {
    lme_result = nlme::lme(coverage_weighted_value ~ treatment, random = ~1|replicate, method="REML", data = temp,
                            control = nlme::lmeControl(sing.tol=1e-20))
    lme_result_p = data.frame(trait = trait_select,
                              date = paste0(date_select, collapse = "_"),
                              depth = paste0(depth_select, collapse = "_"), 
                              p = as.numeric(summary(lme_result)$tTable["treatmentheated","p-value"]))
    lme_result_anova = anova(lme_result)
    lme_result_anovap = data.frame(trait = trait_select,
                                   date = paste0(date_select, collapse = "_"), 
                                   depth = paste0(depth_select, collapse = "_"),
                                   factor = rownames(lme_result_anova), 
                                   p = as.numeric(lme_result_anova[, "p-value"]))
  } else {
    lme_result_p = data.frame(trait = trait_select, 
                              date = paste0(date_select, collapse = "_"),
                              depth = paste0(depth_select, collapse = "_"), 
                              p = NA)
    lme_result_anovap = data.frame(trait = trait_select, 
                                   date = paste0(date_select, collapse = "_"),
                                   depth = paste0(depth_select, collapse = "_"), 
                                   factor = c("(Intercept)", "treatmentheated"),
                                   p = c(NA,NA))
  }
  results = data.frame(lme_result_p, 
                       control_mean = control_mean,
                       heated_mean = heated_mean)
  results
}

weightedtrait_depth_lme <- function(i, traits_date_treatment2test) {
  trait_select = traits_date_treatment2test %>% dplyr::slice(i) %>% pull(trait)
  date_select = traits_date_treatment2test %>% dplyr::slice(i) %>% pull(date)
  treatment_select = traits_date_treatment2test %>% dplyr::slice(i) %>% pull(treatment)
  temp = samples_by_traits_long %>%
    dplyr::filter(trait == trait_select) %>%
    dplyr::filter((date == date_select) & 
                  (treatment == treatment_select))

  depth_means = temp %>% dplyr::group_by(depth) %>%
    summarize(Mean = mean(coverage_weighted_value, na.rm=TRUE))
  if(date_select == "052016") {
    depth_1020_052016_mean = depth_means %>% dplyr::filter(depth == "10-20") %>% dplyr::pull(Mean)
    depth_5060_052016_mean = depth_means %>% dplyr::filter(depth == "50-60") %>% dplyr::pull(Mean)
    depth_8090_052016_mean = depth_means %>% dplyr::filter(depth == "80-90") %>% dplyr::pull(Mean)
    depth_010_062018_mean = NA
    depth_1030_062018_mean = NA
    depth_3045_062018_mean = NA
    depth_4560_062018_mean = NA
    depth_6080_062018_mean = NA
    depth_010_052021_mean = NA
    depth_1030_052021_mean = NA
    depth_3050_052021_mean = NA
    depth_5070_052021_mean = NA
    depth_7090_052021_mean = NA
  }
  if(date_select == "062018") {
    depth_1020_052016_mean = NA
    depth_5060_052016_mean = NA
    depth_8090_052016_mean = NA
    depth_010_062018_mean = depth_means %>% dplyr::filter(depth == "0-10") %>% dplyr::pull(Mean)
    depth_1030_062018_mean = depth_means %>% dplyr::filter(depth == "10-30") %>% dplyr::pull(Mean)
    depth_3045_062018_mean = depth_means %>% dplyr::filter(depth == "30-45") %>% dplyr::pull(Mean)
    depth_4560_062018_mean = depth_means %>% dplyr::filter(depth == "45-60") %>% dplyr::pull(Mean)
    depth_6080_062018_mean = depth_means %>% dplyr::filter(depth == "60-80") %>% dplyr::pull(Mean)
    depth_010_052021_mean = NA
    depth_1030_052021_mean = NA
    depth_3050_052021_mean = NA
    depth_5070_052021_mean = NA
    depth_7090_052021_mean = NA
  }
  if(date_select == "052021") {
    depth_1020_052016_mean = NA
    depth_5060_052016_mean = NA
    depth_8090_052016_mean = NA
    depth_010_062018_mean = NA
    depth_1030_062018_mean = NA
    depth_3045_062018_mean = NA
    depth_4560_062018_mean = NA
    depth_6080_062018_mean = NA
    depth_010_052021_mean = depth_means %>% dplyr::filter(depth == "0-10") %>% dplyr::pull(Mean)
    depth_1030_052021_mean = depth_means %>% dplyr::filter(depth == "10-30") %>% dplyr::pull(Mean)
    depth_3050_052021_mean = depth_means %>% dplyr::filter(depth == "30-50") %>% dplyr::pull(Mean)
    depth_5070_052021_mean = depth_means %>% dplyr::filter(depth == "50-70") %>% dplyr::pull(Mean)
    depth_7090_052021_mean = depth_means %>% dplyr::filter(depth == "70-90") %>% dplyr::pull(Mean)
  }
  depth_means = data.frame("depth_1020_052016_mean" = depth_1020_052016_mean, 
                           "depth_5060_052016_mean" = depth_5060_052016_mean, 
                           "depth_8090_052016_mean" = depth_8090_052016_mean, 
                           "depth_010_062018_mean" = depth_010_062018_mean, 
                           "depth_1030_062018_mean" = depth_1030_062018_mean, 
                           "depth_3045_062018_mean" = depth_3045_062018_mean, 
                           "depth_4560_062018_mean" = depth_4560_062018_mean, 
                           "depth_6080_062018_mean" = depth_6080_062018_mean, 
                           "depth_010_052021_mean" = depth_010_052021_mean, 
                           "depth_1030_052021_mean" = depth_1030_052021_mean, 
                           "depth_3050_052021_mean" = depth_3050_052021_mean, 
                           "depth_5070_052021_mean" = depth_5070_052021_mean, 
                           "depth_7090_052021_mean" = depth_7090_052021_mean)
  weighted_value_sum = temp %>% pull(coverage_weighted_value) %>% sum()

  if(weighted_value_sum != 0) {
    lme_result = nlme::lme(coverage_weighted_value ~ depth, random = ~1|replicate, method="REML", data = temp)
    lme_result_p = data.frame(trait = trait_select,
                              date = paste0(date_select, collapse = "_"),
                              treatment = paste0(treatment_select, collapse = "_"), 
                              p = as.numeric(anova(lme_result)[["p-value"]][2]),
                              depth_means)
  } else {
    lme_result_p = data.frame(trait = trait_select,
                              date = paste0(date_select, collapse = "_"),
                              treatment = paste0(treatment_select, collapse = "_"), 
                              p = NA,
                              depth_means)
  }
  results = lme_result_p
  results
}

metaprottrait_treatment_lme <- function(i, trait_depth2test, metaprot_long) {
  # each test coming rows of trait_depth2test
  trait_select = trait_depth2test %>% dplyr::slice(i) %>% pull(trait)
  depth_select = trait_depth2test %>% dplyr::slice(i) %>% pull(depth)
  cat("Testing for metaproteomics NSAF for trait: ", trait_select, "\t", " at depth ", as.character(depth_select), "\n")
  temp = metaprot_long %>%
    dplyr::filter(`hmm_consolidated` == trait_select) %>%
    dplyr::filter(depth == depth_select) %>%
    dplyr::mutate(treatment = factor(treatment, ordered = F))

  treatment_means = temp %>% dplyr::group_by(treatment) %>%
    summarize(Mean = mean(nsaf, na.rm=TRUE))
  control_mean = treatment_means %>% dplyr::filter(treatment == "control") %>% dplyr::pull(Mean)
  heated_mean = treatment_means %>% dplyr::filter(treatment == "heated") %>% dplyr::pull(Mean)

  nsaf_means = c("control_mean" = control_mean, "heated_mean" = heated_mean)
  nsaf_sum = temp %>% pull(nsaf) %>% sum()

  if(nsaf_sum != 0) {
    lme_result = nlme::lme(nsaf ~ treatment, random = ~1|replicate, method="REML", data = temp)
    lme_result_p = data.frame(trait = trait_select,
                              depth = depth_select, 
                              p = as.numeric(summary(lme_result)$tTable["treatmentheated","p-value"]),
                              value = as.numeric(summary(lme_result)$tTable["treatmentheated","Value"]))
  } else {
    lme_result_p = data.frame(trait = trait_select,
                              depth = depth_select,  
                              p = NA,
                              value = NA)
  }
  results = data.frame(lme_result_p, 
                       control_mean = control_mean,
                       heated_mean = heated_mean)
  results
}

metaprottrait_depth_lme <- function(i, trait_treatment2test, metaprot_long) {
  # each test coming rows of trait_depth2test
  trait_select = trait_treatment2test %>% dplyr::slice(i) %>% pull(trait)
  treatment_select = trait_treatment2test %>% dplyr::slice(i) %>% pull(treatment)
  cat("Testing for metaproteomics NSAF for trait: ", trait_select, "\t", " for treatment ", as.character(treatment_select), "\n")
  temp = metaprot_long %>%
    dplyr::filter(`hmm_consolidated` == trait_select) %>%
    dplyr::filter(treatment == treatment_select) %>%
    dplyr::mutate(depth = factor(depth, ordered = F))

  depth_means = temp %>% dplyr::group_by(depth) %>%
    summarize(Mean = mean(nsaf, na.rm=TRUE))
  
  depth_010_062018_mean = depth_means %>% dplyr::filter(depth == "0-10") %>% dplyr::pull(Mean)
  depth_1030_062018_mean = depth_means %>% dplyr::filter(depth == "10-30") %>% dplyr::pull(Mean)
  depth_3045_062018_mean = depth_means %>% dplyr::filter(depth == "30-45") %>% dplyr::pull(Mean)
  depth_4560_062018_mean = depth_means %>% dplyr::filter(depth == "45-60") %>% dplyr::pull(Mean)
  depth_6080_062018_mean = depth_means %>% dplyr::filter(depth == "60-80") %>% dplyr::pull(Mean)
    
  depth_means = data.frame("depth_0-10_mean" = depth_010_062018_mean, 
                           "depth_10-30_mean" = depth_1030_062018_mean, 
                           "depth_30-45_mean" = depth_3045_062018_mean, 
                           "depth_45-60_mean" = depth_4560_062018_mean, 
                           "depth_60-80_mean" = depth_6080_062018_mean,
                           check.names = F)
  nsaf_sum = temp %>% pull(nsaf) %>% sum()

 
  if(nsaf_sum != 0) {
    lme_result = nlme::lme(nsaf ~ depth, random = ~1|replicate, method="REML", data = temp)
    lme_result_p = data.frame(trait = trait_select,
                              treatment = treatment_select, 
                              p = as.numeric(anova(lme_result)[["p-value"]][2]),
                              depth_means,
                              check.names = F)
  } else {
    lme_result_p = data.frame(trait = trait_select,
                              treatment = treatment_select, 
                              p = NA,
                              depth_means,
                              check.names = F)
  }
  results = lme_result_p
  results
}

metaprottrait_depthtreatment_lme <- function(i, traits, metaprot_sp_by_traits_microtrait_long) {
  # setup a bit different than for genome abundance and weighted traits
  # single year, test depth*treatment
  temp = metaprot_sp_by_traits_microtrait_long %>%
      dplyr::filter(`hmm_consolidated` == traits[i]) %>%
      dplyr::mutate(plot = factor(plot, ordered = F), 
                    depth = factor(depth, ordered = F),
                    treatment = factor(treatment, ordered = F))
  lme_result = nlme::lme(nsaf ~ depth*treatment, random = ~1|plot, method="REML", data = temp)
  lme_result_table = summary(lme_result)$tTable
  lme_result_p= data.frame(trait = traits[i],
                           factor = rownames(lme_result_table),
                           Value =  as.numeric(lme_result_table[, "Value"]),
                           SE =  as.numeric(lme_result_table[, "Std.Error"]),
                           p = as.numeric(lme_result_table[, "p-value"]))
  #lme_result_anova = anova(lme_result)
  #lme_result_anovap = data.frame(trait = traits[i],
  #                               factor = rownames(lme_result_anova), 
  #                               p = as.numeric(lme_result_anova[, "p-value"]))
  #results = list(lme_result_p = lme_result_p, 
  #               lme_result_anovap = lme_result_anovap)
  #results[[1]] = lme_result_p
  results = lme_result_p
  #temp_nlme = nlme::lme(nsaf ~ depth*treatment, random = ~1|plot, method="REML", data = temp)
  #pvalues1 = c(trait, summary(temp_nlme)$tTable[, 5])
  #pvalues1
  #anova(temp_nlme)
  ##check assumptions graphically
  #hist(temp_nlme$residuals, freq=FALSE) 
  #F=fitted(M1b_b)
  #R=residuals(M1b_b)
  # The p values reported are those from the t tests of the summary.lme function of best-fit model. 
  # We report conditional R2 values calculated using the rsquared command in the piecewiseSEM package.

  ### cs1 <- corARMA(form = ~ Datect |UID, p = 1, q = 0) #what I could get to converge
  ### cs2 <- corARMA(form = ~ Datect |UID, p = 0, q = 2) #what I could get to converge
  ### M1a=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit,
  ###         random=~1|UID, method="REML") #start here because repeated measures on the same wells
  ### M1b=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit,
  ###         random=~1|UID, method="REML", correlation = corCAR1(form = ~Datect | UID))
  ### M1c=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit, 
  ###          random=~1|UID, method="REML", correlation = cs1)
  ### M1d=lme(ARQ.m~YMo*Treatment*Depthf, data=data_alldepths, na.action=na.omit, 
  ###         random=~1|UID, method="REML", correlation = cs2)
  ### anova(M1a, M1b, M1c, M1d)  #M1a best, no correlation structure needed

  ###
  results
}

metaprottrait_depthtreatment_negbinomial <- function(i, traits, metaprot_sp_by_traits_microtrait_long) {
  temp = metaprot_wannotations_orf2manytraits_reorg %>%
    #dplyr::filter(`microtrait_or_img` == all_traits[i]) %>%
    dplyr::filter(depth == all_depths[d]) %>%
    dplyr::select(-depth) %>%
    tidyr::pivot_wider(names_from = c(treatment, plot), values_from = count)
  temp_rownames = temp %>% dplyr::pull(microtrait_or_img)
  countData = temp %>% dplyr::select(-microtrait_or_img) %>% as.data.frame()
  rownames(countData) = temp_rownames

  metadata = data.frame(treatment = factor(paste0(lapply(strsplit(colnames(countData), split = "_"), "[[",1))),
                        plot = factor(paste0("plot_", lapply(strsplit(colnames(countData), split = "_"), "[[",2))))
  rownames(metadata) = colnames(countData)

  dds = DESeqDataSetFromMatrix(countData = countData,
                               design =~ treatment,
                               colData = metadata)
  deseq_results_temp = DESeq(dds, 
                             test = "Wald",
                             fitType = "local")
  deseq_results = results(deseq_results_temp) %>% 
    tibble::as_tibble(rownames = "trait") %>%
    dplyr::arrange(pvalue) %>%
    dplyr::mutate(depth = all_depths[d]) %>%
    dplyr::select(depth, trait, everything())

  deseq_results

}

threshold_vector <- function(p,threshold) {
  return(ifelse(is.na(p), 0, ifelse(p <= threshold, 1, 0)))
}

binarize_vector <- function(x) {
  return(ifelse(x >= 1, 1, 0))
}

map_sign_character2digit <- function(i) {
  return(ifelse(i == "NS", 0, ifelse(i == "+", 1, 2)))
}

p2signiflevels <- function(p) {
  map_signif_level <- c("***"=0.001, "**"=0.01,  "*"=0.05, "NS"=1)
  if(is.na(p)) {
    signif_level = "NS"
  } else {
    signif_level <- names(which.min(map_signif_level[which(map_signif_level >= p)]))
  }
  signif_level
}

estimate2sign <- function(a) {
  if(is.na(a)) { 
    sign = "0" 
  } else {
    if(a > 0) { sign = "+" }
    if(a < 0) { sign = "-" }
    if(a == 0) { sign = "0" }
  }
  sign
}

stars.pval = function(p.value) {
  unclass(symnum(p.value, corr = FALSE, na = TRUE, 
                 cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1), 
                 symbols = c("***", "**", "*", ".", "NS")))
}

run.pullseq <- function(fasta_file,
                        names,
                        out_file,
                        regex = F, 
                        pullseq = "/opt/pullseq/src/pullseq") {
  message(paste0("Writing to ", out_file))
  if(regex == F) { system2(pullseq,
          args = c("--input", fasta_file,
                   "--names", names
          ),
          stdout = out_file,
          stderr = "/dev/null"
         )
    n_requestedseqs = as.numeric(R.utils::countLines(names))
    n_writtenseqs = length(read.fasta(out_file))
  } else if(regex == T) {
    system2(pullseq,
          args = c("--input", fasta_file,
                   "--regex", names
          ),
          stdout = out_file,
          stderr = "/dev/null"
         )
    n_requestedseqs = NA
    n_writtenseqs = length(read.fasta(out_file))
  }
  return(c(n_requestedseqs, n_writtenseqs))
}
