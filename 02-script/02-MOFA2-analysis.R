###########################################################################
#PART-02: MOFA+ ANALYSIS
###########################################################################
#Load required packages
library(tidyverse)
library(limma)
library(MOFA2)

#Load required output from part01
load("03-results/p01-output.RData")
###########################################################################
#Keep only omics columns that are present in complete_metadata
mbx_final <- mbx_final[, colnames(mbx_final) %in% complete_metadata$sample_ID, drop = FALSE]
mtx_final <- mtx_final[, colnames(mtx_final) %in% complete_metadata$sample_ID, drop = FALSE]
mgx_final <- mgx_final[, colnames(mgx_final) %in% complete_metadata$sample_ID, drop = FALSE]

#Get the unique sample IDs across the three omic layers
samples_ID <- unique(c(
  colnames(mgx_final),
  colnames(mtx_final),
  colnames(mbx_final)
))

#Filter down complete_metadata to those samples
metadata <- complete_metadata %>%
  dplyr::filter(sample_ID %in% samples_ID) %>%
  dplyr::distinct(sample_ID, .keep_all = TRUE)

setequal(metadata$sample_ID, samples_ID)
###########################################################################
#REMOVE BATCH EFFECT 
#batch effect will be removed considering date of sample receipt similarities
###########################################################################
# METABOLOMICS ------------------------------------------------------------
matched_mbx <- metadata %>% 
  dplyr::filter(sample_ID %in% colnames(mbx_final))

matched_mbx <- matched_mbx[match(colnames(mbx_final), matched_mbx$sample_ID), ]

batch_mbx <- as.factor(matched_mbx$date_of_receipt)
design_mbx <- model.matrix(~ diagnosis, data = matched_mbx)

rm_batch_mbx <- removeBatchEffect(x = as.matrix(mbx_final), batch = batch_mbx, design = design_mbx)
dim(rm_batch_mbx)


# METATRANSCRIPTOMCIS -----------------------------------------------------
matched_mtx <- metadata %>% 
  dplyr::filter(sample_ID %in% colnames(mtx_final))

matched_mtx <- matched_mtx[match(colnames(mtx_final), matched_mtx$sample_ID), ]

batch_mtx <- as.factor(matched_mtx$date_of_receipt)
design_mtx <- model.matrix(~ diagnosis, data = matched_mtx)

rm_batch_mtx <- removeBatchEffect(x = as.matrix(mtx_final), batch = batch_mtx, design = design_mtx)
dim(rm_batch_mtx)


# METAGENOMICS ------------------------------------------------------------
matched_mgx <- metadata %>% 
  dplyr::filter(sample_ID %in% colnames(mgx_final))

matched_mgx <- matched_mgx[match(colnames(mgx_final), matched_mgx$sample_ID), ]

batch_mgx <- as.factor(matched_mgx$date_of_receipt)
design_mgx <- model.matrix(~ diagnosis, data = matched_mgx)

rm_batch_mgx <- removeBatchEffect(x = as.matrix(mgx_final), batch = batch_mgx, design = design_mgx)
dim(rm_batch_mgx)


###########################################################################
#Function to align and pad missing samples with NA
matrix_with_na <- function(mat, all_samples) {
  #Create an empty matrix with rows = features, cols = all sample IDs
  full_mat <- matrix(
    NA, 
    nrow = nrow(mat), 
    ncol = length(all_samples),
    dimnames = list(rownames(mat), all_samples)
  )
  
  #Fill in the data for samples that exist in this omics layer
  common_samps <- intersect(colnames(mat), all_samples)
  full_mat[, common_samps] <- mat[, common_samps]
  
  return(full_mat)
}

#Apply padding to each batch-corrected matrix
mbx_aligned <- matrix_with_na(rm_batch_mbx, samples_ID)
mgx_aligned  <- matrix_with_na(rm_batch_mgx, samples_ID)
mtx_aligned <- matrix_with_na(rm_batch_mtx, samples_ID)

#Verify that column names match across all three matrices
identical(colnames(mgx_aligned), colnames(mtx_aligned))
identical(colnames(mtx_aligned), colnames(mbx_aligned))

#Combine your padded matrices into a named list
data_list <- list(
  metabolomics = mbx_aligned,
  metagenomics = mgx_aligned,
  metatranscriptomics = mtx_aligned
)

#Check dimensions of multi-omics layers
lapply(data_list, dim)
###########################################################################
#Create the MOFA object 
MOFAobject <- create_mofa(data_list)

#Visualize the data overview
plot_data_overview(MOFAobject)
###########################################################################
#Define data, model, and training options (using MOFA+ default parameters)
data_opts <- get_default_data_options(MOFAobject)
head(data_opts)

model_opts <- get_default_model_options(MOFAobject)
head(model_opts)

train_opts <- get_default_training_options(MOFAobject)
head(train_opts)

#Prepare MOFA+ object
MOFAobject <- prepare_mofa(
  object = MOFAobject,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)
###########################################################################
#Train the MOFA+ model and save the output to an HDF5 file
model_path <- "03-results/MOFA_trained.hdf5"

mofa_model <- run_mofa(
  object = MOFAobject, 
  outfile = model_path, 
  use_basilisk = TRUE
)
###########################################################################
#Metadata 
#Extract the exact sample names and order from your MOFA object
mofa_sample_names <- unlist(samples_names(mofa_model)[[1]])

nrow(metadata)
length(mofa_sample_names)

identical(metadata$sample_ID, mofa_sample_names)
metadata <- metadata[match(mofa_sample_names, metadata$sample_ID), ]

identical(metadata$sample_ID, mofa_sample_names)

#Assign to the MOFA model
names(metadata)[1] <- "sample"
samples_metadata(mofa_model) <- metadata

#Save MOFA model with metadata
saveRDS(mofa_model, file = "03-results/mofa_model_with_metadata.rds")
###########################################################################
#Visualize variance explained per factor and total variance explained per omics layer
plot_variance_explained(mofa_model, x="view", y="factor")
plot_variance_explained(mofa_model, x="view", y="factor", plot_total = TRUE)[[2]]
###########################################################################
#Plot a heatmap of log p-values for factor-covariate associations
colnames(samples_metadata(mofa_model))

correlate_factors_with_covariates(
  object = mofa_model, 
  covariates = c("diagnosis", "date_of_receipt", "week_num"),
  plot = "log_pval"  # Use "r" to plot correlation coefficients instead
)
#factors 4, 5, 6 , 10, 11 show the highest signal
###########################################################################
#Calculate variance explained per factor and per omics layer
var_expl <- calculate_variance_explained(mofa_model)

#Extract the R2 matrix for group1 (rows = factors, columns = views)
r2_matrix <- var_expl$r2_per_factor$group1
colnames(r2_matrix)
rownames(r2_matrix)

#Print variance explained across all layers for the top factors
print(r2_matrix[c("Factor4", "Factor5", "Factor6", "Factor10", "Factor11"), ])

###########################################################################
#VISUALIZATIONS 
###########################################################################
plot_data_scatter(mofa_model,
                  view = "metagenomics",
                  factor = 4,
                  features = 10,
                  add_lm = TRUE,
                  color_by = "diagnosis"
)

plot_data_scatter(mofa_model,
                  view = "metatranscriptomics",
                  factor = 4,
                  features = 10,
                  add_lm = TRUE,
                  color_by = "diagnosis"
)

plot_data_scatter(mofa_model,
                  view = "metabolomics",
                  factor = 5,
                  features = 10,
                  add_lm = TRUE,
                  color_by = "diagnosis"
)
###########################################################################
