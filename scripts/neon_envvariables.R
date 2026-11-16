library(easypackages)
packages <- c("dplyr", "tibble", "magrittr", "tidyr", "labdsv", "ggplot2", "phyloseq", "ape",
              "ecodist", "doParallel", "vegan", "DESeq2", "pheatmap", "Hmisc", "GGally", "stringr",
              "caret", "ggfortify", "ggforce", "Hmisc", "corrplot")
libraries(packages)

base = "/Users/ukaraoz/Work/EastRiver/synthesis"
outdir = file.path(base, "scripts/neon_manuscript/results")
source(file.path(base, "scripts/misc.R"))

biogeoremote_temp = read_biogeoremote(biogeodata_file = file.path(base, "data/biogeo_remote/NEON_soil_bgc_master_11.28.2023.csv"),
                                      remotesensingdata_file = file.path(base, "data/biogeo_remote/NEON_RS_master_updated_11.28.2023.csv"),
                                      leaftraitsdata_file = file.path(base, "data/biogeo_remote/NEON_LeafTraits_master_11.28.2023.csv"),
                                      biogeoremotedata_obsfile1 = file.path(base, "data/biogeo_remote/NEON_master.bgc_RS_11.18.2022.csv"),
                                      biogeoremotedata_obsfile2 = file.path(base, "data/biogeo_remote/obs/2018 NEON Soil Nutrients and Microbial Biomass Master Data 04.28.2021.xlsx"),
                                      variables_file = file.path(base, "data/biogeo_remote/biogeo-remote-variables.xlsx"),
                                      plants_file = file.path(base, "data/biogeo_remote/plant-metadata.txt"))
biogeoremote = biogeoremote_temp$data
variables = biogeoremote_temp$variables

write.table(biogeoremote, 
            file = file.path(outdir, "biogeoremote.xls"), 
            row.names = F, col.names = T, sep = "\t")

#biogeoremote = biogeoremote %>%
#  dplyr::mutate(`Plant GenusSpecies` = paste0(`Vegetation Type`, ":", `Plant Genus`, " ", `Plant Species`, sep = ""))

#############
### 1. correlation matrices for measurement modalities
#############
modalities = c("biogeochemical", "hyperspectral_leaf", "LiDAR")
for(i in 1:length(modalities)) {
  regex = case_when(
    modalities[i] == "biogeochemical" ~ "biogeochemical",
    modalities[i] == "hyperspectral_leaf" ~ "hyperspectral|leaf",
    modalities[i] == "LiDAR" ~ "LiDAR",
    TRUE ~ "default_result"
  )
  
  pcorr = biogeoremote %>%
    dplyr::select(variables %>% filter(stringr::str_detect(`variable-source`, regex)) %>% pull(`variable-new`)) %>%
    GGally::ggpairs(upper = list(continuous = wrap("cor", method = "spearman", size = 5, color = "red"))) +
    theme(strip.text.x = element_text(size = 12),
          strip.text.y = element_text(size = 12))
  ggsave(filename = file.path(outdir, paste0(modalities[i], ".pairwisecorrelations.pdf")), pcorr, width = 30, height = 30)
  
  pdf(file = file.path(outdir, paste0(modalities[i], ".correlogram.pdf")), width = 12, height = 12)
  cor_matrix = biogeoremote %>%
    dplyr::select(variables %>% filter(stringr::str_detect(`variable-source`, regex)) %>% pull(`variable-new`)) %>%
    as.matrix() %>%
    rcorr(type = "spearman") %>% .$r
  cor_matrix %>%
    corrplot(type = "upper", method = "number", order = "hclust", diag = F, number.cex = 0.8, col = rev(COL2('RdBu', 200)), tl.col = "black", tl.srt = 45)
  dev.off()
  
  highly_correlated_vars = caret::findCorrelation(cor_matrix, cutoff = 0.95, names = TRUE, exact = TRUE)
}

highly_correlated_vars = c("Soil TC", "Soil TOC", "Leaf C:N", "Leaf N", "LiDAR Flow Accumulation x5", "LiDAR Flow Accumulation x9", "LiDAR Slope x5")

# ignore variables for PCA
variables2ignore = c("Latitude", "Longitude", "Elevation",  
"LiDAR Aspect x5", "LiDAR Aspect x9", "LiDAR Curvature x5", "LiDAR Curvature x9", 
"LiDAR Flow Accumulation x5", "LiDAR Flow Accumulation x9", "LiDAR Slope x5", "LiDAR Slope x9", 
"LiDAR UPslope x5", "LiDAR Upslope x9", "LiDAR TPI x5", "LiDAR TWI x5", 
"Vegetation Type", "Plant Genus", "Plant Species", "Plant Fractional Cover",
"Spectral C:N", "Leaf C:N", "Leaf Mass Area", "Spectral NDWI",
"Soil TC", "Soil TOC400", "Soil Dissolved Organic N")
# https://basemap.nationalmap.gov/arcgis/services/USGSHydroCached/MapServer/WMSServer?request=GetCapabilities&service=WMS
# https://basemap.nationalmap.gov/arcgis/services/USGSImageryTopo/MapServer/WMSServer?request=GetCapabilities&service=WMS
# https://basemap.nationalmap.gov/arcgis/services/USGSImageryOnly/MapServer/WMSServer?request=GetCapabilities&service=WMS

biogeoremote_long = biogeoremote %>% 
  dplyr::mutate(`plant-genusspecies` = factor(`plant-genusspecies`, 
                                              levels = biogeoremote %>% dplyr::distinct(`plant-genusspecies`) %>% pull %>% sort)) %>%
  dplyr::select(-variables2ignore) %>% 
  tidyr::pivot_longer(cols = -c(`SampleSiteCode`, `Site Name`, `plant-genusspecies`), 
                      names_to = "variable", 
                      values_to = "value", 
                      values_transform = list(value = as.numeric))
levels = biogeoremote_long %>% distinct(variable) %>% pull()
biogeoremote_long$variable = factor(biogeoremote_long$variable,
                                    levels = levels,
                                    ordered = T)
p = ggplot(data = biogeoremote_long, aes(x = `Site Name`, y = value)) + 
    geom_boxplot() +
    #geom_point(aes(color=`Vegetation Type`), position=position_dodge(width=0.5)) + 
    geom_jitter(width=0.2) + 
    facet_wrap(~variable, nrow = 8, ncol = 7, scales = "free") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = file.path(base, "results/biogeoremote.scatterplot.bysite.pdf"), p, width = 20, height = 20)

#p = ggplot(data = biogeoremote_long, aes(x = `Plant GenusSpecies`, y = value)) + 
#    geom_boxplot() +
#    #geom_point(aes(color=`Vegetation Type`), position=position_dodge(width=0.5)) + 
#    geom_jitter(width=0.2) + 
#    facet_wrap_paginate(~variable, nrow = 2, ncol = 2, page = 1, scales = "free") +
#    #facet_wrap(~variable, nrow = 7, ncol = 6, scales = "free") +
#    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
#ggsave(filename = file.path(base, "results/biogeoremote.scatterplot.byplanttype.pdf"), p, width = 20, height = 20)

pdf(file.path(base, "results/biogeoremote.scatterplot.byplanttype.pdf"), width = 8, height = 5)
for(i in 1:length(levels)){
  cat(i, "\n")
  p = ggplot(data = biogeoremote_long %>% dplyr::filter(variable == levels[i]), aes(x = `plant-genusspecies`, y = value)) + 
    geom_boxplot() +
    #geom_point(aes(color=`Vegetation Type`), position=position_dodge(width=0.5)) + 
    geom_jitter(width=0.2) + 
    #facet_wrap_paginate(~variable, nrow = 1, ncol = 1, page = i, scales = "free") +
    #facet_wrap(~variable, nrow = 7, ncol = 6, scales = "free") +
    ylab(levels[i]) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
  print(p)
}
dev.off()


# if using TWI-x5, remove infinite value
biogeoremote_topca_df = biogeoremote %>%
    dplyr::select(c(levels, "Vegetation Type")) %>%
    na.omit() %>%
    as.data.frame()
#neon_envmetadata_topca_df[, "Vegetation_Type"] = as.factor(neon_envmetadata_topca_df[, "Vegetation_Type"])
#neon_envmetadata_topca_df[, "Soil_Cluster"] = as.factor(neon_envmetadata_topca_df[, "Soil_Cluster"])
#neon_envmetadata_topca_df[is.na(neon_envmetadata_topca_df[, "Watershed_FunZone"]), "Watershed_FunZone"] = "none"
#neon_envmetadata_topca_df[, "Watershed_FunZone"] = factor(neon_envmetadata_topca_df[, "Watershed_FunZone"])

pca <- prcomp(biogeoremote_topca_df[, levels], scale = TRUE)
# set loading colors by type
require(paletteer)
#colors = as.vector(paletteer_d("ggthemes::colorblind")[c(2, 4, 6, 7, 8)])
colors = c("brown", "orange", "blue", "red", "darkgreen", "green")
loadings_classes = rownames(pca$rotation) %>% as_tibble() %>% 
  dplyr::left_join(biogeoremote_vars, by = c("value" = "variable-new"))  %>%
  dplyr::select(`variable-class`)
levels_loadings_classes = loadings_classes %>% dplyr::distinct() %>% dplyr::pull()
names(colors) = levels_loadings_classes
loadings_colors = colors[loadings_classes %>% pull()]


colnames(biogeoremote_topca_df)[colnames(biogeoremote_topca_df) == "Vegetation Type"] = "Vegetation_Type"
p = autoplot(pca, 
             size = 4, 
             colour = "Vegetation_Type",
             data = biogeoremote_topca_df) +
    xlim(-0.2, 0.15) + ylim(-0.15, 0.3) +
    scale_color_manual(values = c(adjustcolor("red", alpha.f = 0.9), 
                                  adjustcolor("blue", alpha.f = 0.9),
                                  adjustcolor("darkgreen", alpha.f = 0.9))) +
    scale_fill_manual(values = c(adjustcolor("red", alpha.f = 0.9), 
                                  adjustcolor("blue", alpha.f = 0.9),
                                  adjustcolor("darkgreen", alpha.f = 0.9))) +
    geom_vline(xintercept = 0, size = 0.3) + geom_hline(yintercept = 0, size = 0.3) +
    theme(plot.margin = margin(2,12,2,2),
          legend.text=element_text(hjust=1, size = 12),
          legend.key=element_blank(),
          legend.position = c(0.1, 0.98),
          legend.justification = c("right", "top"),
          legend.box.just = "right",
          legend.margin = margin(6, 6, 6, 6))
ggsave(filename = file.path(base, "results/biogeoremote.PCA.withoutloadings.pdf"), p, width = 12, height = 8)


p = autoplot(pca, 
             size = 0, label = FALSE,
             colour = "Vegetation_Type",
             loadings = TRUE, 
             loadings.colour = loadings_colors,
             loadings.label = TRUE, loadings.label.size=3, loadings.label.vjust = 2.5,
             data = biogeoremote_topca_df) +
    xlim(-0.2, 0.15) + ylim(-0.15, 0.3) +
    scale_color_manual(values = c(adjustcolor("red", alpha.f = 0), 
                                  adjustcolor("blue", alpha.f = 0),
                                  adjustcolor("darkgreen", alpha.f = 0))) +
    scale_fill_manual(values = c(adjustcolor("red", alpha.f = 0), 
                                  adjustcolor("blue", alpha.f = 0),
                                  adjustcolor("darkgreen", alpha.f = 0))) +
    geom_vline(xintercept = 0, size = 0.3) + geom_hline(yintercept = 0, size = 0.3) +
    theme(plot.margin = margin(2,12,2,2),
          axis.text=element_text(size=14),
          axis.title=element_text(size=16,face="bold"),
          legend.position = "none")
ggsave(filename = file.path(base, "results/biogeoremote.PCA.wloadings.pdf"), p, width = 12, height = 8)
write.table(pca$rotation[,1:2], 
            file = file.path("/Users/ukaraoz/Desktop/pca_loadings.xls"), 
            row.names = T, col.names = T, sep = "\t")

p = autoplot(pca, 
             size = 2, 
             colour = "Vegetation_Type",
             loadings = TRUE, 
             loadings.colour = loadings_colors,
             loadings.label = FALSE, loadings.label.size=3, loadings.label.vjust = 2.5, 
             data = biogeoremote_topca_df) +
    xlim(-0.2, 0.15) + ylim(-0.15, 0.3) +
    scale_color_manual(values = c(adjustcolor("red", alpha.f = 0), 
                                  adjustcolor("blue", alpha.f = 0),
                                  adjustcolor("darkgreen", alpha.f = 0))) +
    scale_fill_manual(values = c(adjustcolor("red", alpha.f = 0), 
                                  adjustcolor("blue", alpha.f = 0),
                                  adjustcolor("darkgreen", alpha.f = 0))) +
    geom_vline(xintercept = 0, size = 0.3) + geom_hline(yintercept = 0, size = 0.3) +
    theme(plot.margin = margin(2,12,2,2),
          axis.text=element_text(size=14),
          axis.title=element_text(size=16,face="bold"),
          legend.position = "none")
ggsave(filename = file.path(base, "results/biogeoremote.PCA.wloadings_nolabels.pdf"), p, width = 12, height = 8)


#################
arrow_ends <- layer_data(g, 2)[,c(2,4)]

autoplot(prcomp(df[,-11], scale=TRUE), data=df,
         loadings.label=TRUE, loadings=TRUE, 
         loadings.label.size=8, loadings.colour='blue',
         label.size=5, loadings.label.vjust = 1.2) +     # change loadings.label position
     geom_point(data = arrow_ends, aes(xend, yend), size = 3) +  # the coordinates from layer_data(...)
     geom_text(vjust=-1, label=rownames(df)) +
     theme(plot.background=element_blank(),
           panel.background=element_rect(fill='transparent',color='black',size=1),
           legend.text=element_text(hjust=1),
           legend.key=element_blank())
