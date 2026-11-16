library(easypackages)
packages <- c("dplyr", "tibble", "magrittr", "tidyr", "labdsv", "ggplot2", "phyloseq", "ape",
              "ecodist", "doParallel", "vegan", "DESeq2", "pheatmap", "Hmisc", "GGally", "ggfortify", "ggforce",
              "usedist", "lsa", "dendextend", "ComplexHeatmap", "stringr", "glmnet")
libraries(packages)

base = "/Users/ukaraoz/Work/EastRiver/synthesis"
source(file.path(base, "scripts/misc.R"))
outdir = file.path(base, "scripts/neon_manuscript/results")


biogeoremote_temp = read_biogeoremote(biogeodata_file = file.path(base, "data/biogeo_remote/NEON_soil_bgc_master_11.28.2023.csv"),
                                      remotesensingdata_file = file.path(base, "data/biogeo_remote/NEON_RS_master_updated_11.28.2023.csv"),
                                      leaftraitsdata_file = file.path(base, "data/biogeo_remote/NEON_LeafTraits_master_11.28.2023.csv"),
                                      biogeoremotedata_obsfile1 = file.path(base, "data/biogeo_remote/NEON_master.bgc_RS_11.18.2022.csv"),
                                      biogeoremotedata_obsfile2 = file.path(base, "data/biogeo_remote/obs/2018 NEON Soil Nutrients and Microbial Biomass Master Data 04.28.2021.xlsx"),
                                      variables_file = file.path(base, "data/biogeo_remote/biogeo-remote-variables.xlsx"),
                                      plants_file = file.path(base, "data/biogeo_remote/plant-metadata.txt"))
biogeoremote = biogeoremote_temp$data
variables = biogeoremote_temp$variables

#####
# Community aggregated trait matrix
#####
sample2weighted_traits_file = file.path(base, "results/neon-bins_sample2weighted_traits.txt")
# "307-ER18" not in the AE list, remove here
sample2alldata = read.table(sample2weighted_traits_file, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>% 
  dplyr::left_join(biogeoremote, by = c("SampleSiteCode" = "SampleSiteCode")) %>%
  dplyr::left_join(alphaearth_embeddings, by = c("SampleSiteCode" = "sample"))
###########

#####
# 1. AE embeddings
#####
alphaearth = read_alphaearth(AE_file = file.path(base, "data/alphaearth/ersynthesis_metadata_alphaEarth.csv"),
                             AE_similarity_file = file.path(base, "data/alphaearth/ersynthesis_metadata_AEF_cosine_similarity_matrix.csv"))
AE_cols = paste0("A", formatC(seq(0,63,1), width = 2, format = "d", flag = "0"))

alphaearth_embeddings = alphaearth$embeddings %>%
  filter(str_detect(sample, "-ER18-SC-SDNA")) %>%
  mutate(sample = str_replace_all(sample, "-SC-SDNA", "")) %>%
  select(sample, AE_cols)

alphaearth_dist = alphaearth$embedding_cosine_dist
alphaearth_cosine = alphaearth$embedding_cosine

alphaearth_neonsamples = grep("ER18", attr(alphaearth_dist, "Labels"), value=T)
alphaearth_cosine_dist_neon = usedist::dist_subset(alphaearth_dist, alphaearth_neonsamples)

#####

##################
# 3. regress biogeoremote to predict trait data
##################
library(glmnet)
library(caret)

trait_cols = colnames(sample2alldata)[c(2:188)]

# non-zero traits
cols2predict = names(which(sample2alldata[,trait_cols] %>% apply(2,sum) != 0))
modalities = c("biogeochemical", "hyperspectral_leaf", "LiDAR", "AEE")

lasso.results = matrix(nrow = length(cols2predict), ncol = 4)
rownames(lasso.results) = cols2predict
colnames(lasso.results) = c(modalities)

#X <- scale(X)

for(i in 1:length(modalities)) {
  regex = case_when(
    modalities[i] == "biogeochemical" ~ "biogeochemical",
    modalities[i] == "hyperspectral_leaf" ~ "hyperspectral|leaf",
    modalities[i] == "LiDAR" ~ "LiDAR",
    modalities[i] == "AEE" ~ "AEE",
    TRUE ~ "default_result"
  )
  
  if(regex != "AEE") {
    X = sample2alldata %>%
      dplyr::select(SampleSiteCode, variables %>% filter(stringr::str_detect(`variable-source`, regex)) %>% pull(`variable-new`)) %>%
      column_to_rownames(var = "SampleSiteCode") %>%
      drop_na() %>%
      as.matrix()
  }
  if(regex == "AEE") {
    X = sample2alldata %>%
      dplyr::select(SampleSiteCode, AE_cols) %>%
      filter(SampleSiteCode != "307-ER18") %>% # missing from AEE
      column_to_rownames(var = "SampleSiteCode") %>%
      as.matrix()
  }
  sites2include = intersect(rownames(X), sample2alldata %>% pull(SampleSiteCode))

  for(c in 1:length(cols2predict)) {
    y = sample2alldata %>% pull(cols2predict[c])
    names(y) = sample2alldata %>% pull(SampleSiteCode)
    
    if(sum(y, na.rm = T) == 0) {
      next
    }
    X.sites2include = X[sites2include, ]
    y.sites2include = y[sites2include]
    # 3. Use cross-validation to find the optimal lambda (best penalty parameter)
    # cv.glmnet automatically fits the model across a range of lambda values.
    # alpha = 1 specifies Lasso regression (alpha = 0 is Ridge, between 0 and 1 is Elastic Net).
    set.seed(123) # for reproducibility
    cv_model <- cv.glmnet(X.sites2include, y.sites2include, alpha = 1, nfolds = 10, standardize = TRUE) # 10-fold cross-validation is common
    best_lambda <- cv_model$lambda.min
    best_model <- glmnet(X.sites2include, y.sites2include, alpha = 1, lambda = best_lambda, standardize = TRUE)
    # Plot the cross-validation results to visualize MSE vs. log(lambda)
    predicted = predict(best_model, s = best_lambda, newx = X.sites2include)[,1]
    measured = y.sites2include
    
    sst <- sum((measured - mean(measured))^2)
    sse <- sum((predicted - measured)^2)
    rsq <- 1 - sse/sst
    lasso.results[cols2predict[c], modalities[i]] = rsq
    cat(cols2predict[c], "\t", rsq, "\n")
  }
}

write.table(lasso.results, 
            file = file.path(base, "lasso_models_R2.xls"),
            row.names = T, col.names = T, quote = F, sep = "\t")



