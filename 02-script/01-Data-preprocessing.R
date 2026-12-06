###########################################################################
#PART-01: DATA PREPROCESSING FOR MOFA+ ANALYSIS
###########################################################################
#Read and prepare metabolomics, metagenomics, and metatranscriptomics outputs 
#Ready to analyze outputs were downloaded from IBDMDB
#MBX refers to Metabolomics
#MGX refers to Metagenomics 
#MTX refers to Metatranscriptomics
#in this section, data will be viewed/pre-processed (filtered/normalized/transformed)
###########################################################################
#Load required library
library(tidyverse)
library(zCompositions)

#Create output directory
dir.create("03-results", showWarnings = FALSE)
###########################################################################
# Metabolomics ------------------------------------------------------------

#Read mbx output
mbx_output <- read_tsv("01-data/metabolomics/metabolite_abundances.tsv", skip=1, col_names = TRUE)
dim(mbx_output)
head(colnames(mbx_output))

#Extract sample IDs and convert into a numeric matrix
mbx_ids <- mbx_output$"#OTU ID"
mbx_matrix <- as.matrix(mbx_output[, -1])
rownames(mbx_matrix) <- mbx_ids

summary(mbx_matrix[1:5])
dim(mbx_matrix)
###########################################################################
# Metagenomics & Metatranscriptomics --------------------------------------

#Preparing df of MG and MTX outputs
mgx_output <- read_tsv("01-data/metagenomics/pathabundances_3.tsv.gz", col_names = TRUE)
dim(mgx_output)
summary(mgx_output[5:10])

mtx_output <- read_tsv("01-data/metatranscriptomics/pathabundances_3.tsv.gz", col_names = TRUE)
dim(mtx_output)
summary(mtx_output[5:10])
###########################################################################
#HMP data HUMAnN-style output files contain sample_ID followed by (_TR, _P, _pathabundance)
#A parsing function will be used to select for "pathabundance" samples only
###########################################################################
#Parsing function for HUMAnN-format output files

parse_humann_output <- function(omic_matrix, target_category = "pathabundance") {
  
  #Description:
  #Reads the HUMAnN-format tsv output as df and extracts the column names
  #Uses strsplit to separate the sampleID from output description
  #Selects specified output based on data col names "pathabundance"
  df <- omic_matrix
  
  col_names      <- names(df)[-1]
  split_sections <- strsplit(col_names, "_")
  split_sections <- sapply(split_sections, function(x) if(length(x) >= 2) x[2] else NA)
  
  target_indices <- which(split_sections == target_category) + 1
  sub_df <- df[, c(1, target_indices)]
  
  feature_ids <- sub_df[[1]]
  feat_mat    <- as.matrix(sub_df[, -1])
  
  clean_cols <- sub(paste0("_", target_category, ".*"), "", colnames(feat_mat))
  colnames(feat_mat) <- clean_cols
  
  layer_out <- data.frame(
    feature = feature_ids,
    feat_mat,
    check.names = FALSE,
    row.names   = NULL
  )
  
  return(layer_out)
}


mgx_layer <- parse_humann_output(mgx_output, target_category = "pathabundance")
mtx_layer <- parse_humann_output(mtx_output, target_category = "pathabundance")

dim(mgx_layer)
dim(mtx_layer)
###########################################################################
#Remove_unmapped function to drop unmapped/unintegrated data columns
#Drop the main columns AND any column containing "unmapped", "unintegrated", or "unclassified"

remove_unmapped <- function(omic_cpm_output) {
  library(tidyverse)
  
  #DESCRIPTION:
  #Filter out unmapped/unintegrated/unclassified rows
  #Extract feature IDs and convert the rest to a matrix and assign feature IDs as row names
  #Clean NA values and low abundances (< 1e-5) into zeros
  #Return a numeric matrix (rows = features, columns = samples)
  layer_filt <- omic_cpm_output %>%
    dplyr::filter(
      !str_detect(feature, regex("unmapped", ignore_case = TRUE)),
      !str_detect(feature, regex("unintegrated", ignore_case = TRUE)),
      !str_detect(feature, regex("unclassified", ignore_case = TRUE))
    )
  
  feature_ids <- layer_filt[[1]]
  mat <- as.matrix(layer_filt[, -1])
  
  rownames(mat) <- feature_ids
  
  mat[is.na(mat)] <- 0
  mat[mat < 1e-5] <- 0
  
  return(mat)
}

#Apply the function to MGX and MTX layers
mgx_matrix_filtered <- remove_unmapped(mgx_layer)
dim(mgx_matrix_filtered)

mtx_matrix_filtered <- remove_unmapped(mtx_layer)
dim(mtx_matrix_filtered)

is.numeric(mgx_matrix_filtered)
is.numeric(mtx_matrix_filtered)
###########################################################
#Read HMP metadata and extract informative columns
hmp_metadata <- read.csv("01-data/hmp2_metadata_2018-08-20.csv")
View(hmp_metadata) 

complete_metadata <- hmp_metadata %>%
  dplyr::select(contains(c("ID", "type", "diagnosis", "week", "day", "date")))
colnames(complete_metadata)

#keep data from the three omics layers
complete_metadata <- complete_metadata %>%
  filter(data_type %in% c("metagenomics", "metabolomics", "metatranscriptomics")) %>%
  select(External.ID, Participant.ID, data_type, week_num, date_of_receipt, diagnosis) %>%
  rename(sample_ID = External.ID, subject_ID = Participant.ID) %>%
  drop_na()

str(complete_metadata)
rm(hmp_metadata)

###########################################################################
#Outlier Detection and Visualization 
#An outlier detection function that outputs the number of outliers detected and a boxplot visualization 
detect_plot_outliers <- function(omic_matrix, layer_name = "Omics Layer") {
  library(ggplot2)
 
  omic_matrix_t <- t(omic_matrix)
  dist_matrix <- as.matrix(dist(omic_matrix_t))
  mean_distances <- rowMeans(dist_matrix, na.rm = TRUE)
  
  Q1  <- quantile(mean_distances, 0.25)
  Q3  <- quantile(mean_distances, 0.75)
  IQR <- Q3 - Q1
  upper_bound <- Q3 + (1.5 * IQR)
  
  outliers <- names(mean_distances)[mean_distances > upper_bound]
  

  df <- data.frame(
    sample_ID = names(mean_distances),
    mean_dist = mean_distances
  )
  

  p <- ggplot(df, aes(x = layer_name, y = mean_dist)) +
    geom_boxplot(fill = "lightblue", outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.6, color = "darkblue", size = 1.5) +
    geom_hline(yintercept = upper_bound, color = "red", linetype = "dashed", linewidth = 1) +
    theme_minimal() +
    labs(
      title = paste("Outlier QC:", layer_name),
      subtitle = paste(length(outliers), "sample(s) above upper bound"),
      y = "Mean Distance to Other Samples",
      x = NULL
    )
  
  dir.create("03-results/qc_plots", showWarnings = FALSE)
  file_name <- paste0("03-results/qc_plots/", tolower(layer_name), "_outlier_qc.png")
  ggsave(filename = file_name, plot = p, width = 6, height = 5)
  print(p)
  
  message("Plot saved to: ", file_name)
  message("Number of outliers detected: ", length(outliers))
  return(outliers)
}

###########################################################################
#Data Processing 
#Filteration/Normalization/Transofrmation/Outlier removal
###########################################################################
# Metabolomics ------------------------------------------------------------

##1-LOW ABUNDANCE / MISSINGNESS FILTERATION (Filtering features/rows)
keep_features <- rowMeans(is.na(mbx_matrix) | mbx_matrix == 0, na.rm = TRUE) <= 0.5
mbx_filtered <- mbx_matrix[keep_features, , drop = FALSE]

table(keep_features)
dim(mbx_filtered)

##2-LOG2 TRANSFORMATION
mbx_log <- log2(mbx_filtered + 1)
dim(mbx_log)

##4-NORMALIZATION 
mbx_median <- median(mbx_log, na.rm = TRUE)
#Calculate median for each column (sample)
mbx_sample_medians <- apply(mbx_log, 2, median, na.rm = TRUE)

#Sweep across columns to center each sample
mbx_norm <- sweep(mbx_log, 2, mbx_sample_medians, "-") + mbx_median
dim(mbx_norm)

##5-Detect and remove outliers 
mbx_outliers <- detect_plot_outliers(mbx_norm, layer_name = "Metabolomics")
mbx_norm <- mbx_norm[, !colnames(mbx_norm) %in% mbx_outliers, drop = FALSE]
dim(mbx_norm)

##6-FEATURE FILTERATION (based on variance via IQR across samples)
#Calculate IQR across columns for each row (feature)
iqr_values <- apply(mbx_norm, 1, IQR, na.rm = TRUE)
selected_features <- names(sort(iqr_values, decreasing = TRUE)) |> head(1000)
mbx_final <- mbx_norm[selected_features, , drop = FALSE]
dim(mbx_final)

###########################################################################
# Metatranscriptomics -----------------------------------------------------

##1-LOW ABUNDANCE FILTERATION/ZERO FREQUENCY 
keep_mtx <- rowMeans(mtx_matrix_filtered == 0, na.rm = TRUE) <= 0.8
mtx_filtered <- mtx_matrix_filtered[keep_mtx, , drop = FALSE]

dim(mtx_filtered)

##2-ZERO IMPUTATION
#Using cmultRepl from zCompositions library 
#method: "GBM" (Geometric Bayesian-Multiplicative)
#data will be transposed because cmultRepl expects samples as rows
mtx_imputed_t <- t(mtx_filtered)
mtx_imputed_t <- cmultRepl(mtx_imputed_t, label = 0, method = "GBM", output = "p-counts")
mtx_imputed <- t(mtx_imputed_t)

dim(mtx_imputed)

#Ensure data is a numeric matrix
is.numeric(mtx_imputed)

rm(mtx_imputed_t)

##3-TRANSFORMATION (Centered Log-Ratio "CLR")
geom_mean_mtx <- apply(mtx_imputed, 2, function(x) exp(mean(log(x))))

#Use sweep to divide each column's features by its sample geometric mean, then take log()
mtx_clr <- log(sweep(mtx_imputed, 2, geom_mean_mtx, "/"))
dim(mtx_clr)

##4-Detect and remove outliers 
mtx_outliers <- detect_plot_outliers(mtx_clr, layer_name = "Metatranscriptomics")
mtx_clr <- mtx_clr[, !colnames(mtx_clr) %in% mtx_outliers, drop = FALSE]
dim(mtx_clr)

##5-FEATURE FILTERATION (based on variance via IQR across samples)
#Calculate IQR across columns for each row (feature)
iqr_values <- apply(mtx_clr, 1, IQR, na.rm = TRUE)
selected_features <- names(sort(iqr_values, decreasing = TRUE)) |> head(1000)
mtx_final <- mtx_clr[selected_features, , drop = FALSE]
dim(mtx_final)
###########################################################
# Metagenomics ------------------------------------------------------------

##1-LOW ABUNDANCE FILTERATION/ZERO FREQUENCY 
keep_mgx <- rowMeans(mgx_matrix_filtered == 0, na.rm = TRUE) <= 0.8
mgx_filtered <- mgx_matrix_filtered[keep_mgx, , drop = FALSE]

dim(mgx_filtered)

##2-ZERO IMPUTATION
#Using cmultRepl from zCompositions library 
#data will be transposed because cmultRepl expects samples as rows
mgx_imputed_t <- t(mgx_filtered)
mgx_imputed_t <- cmultRepl(mgx_imputed_t, label = 0, method = "GBM", output = "p-counts")
mgx_imputed <- t(mgx_imputed_t)

dim(mgx_imputed)

#Ensure data is a numeric matrix
is.numeric(mgx_imputed)
rm(mgx_imputed_t)

##3-TRANSFORMATION (Centered Log-Ratio "CLR")
geom_mean_mgx <- apply(mgx_imputed, 2, function(x) exp(mean(log(x))))

#divide each column's features by its sample geometric mean, then take log
mgx_clr <- log(sweep(mgx_imputed, 2, geom_mean_mgx, "/"))
dim(mgx_clr)

##4-Detect and remove outliers 
mgx_outliers <- detect_plot_outliers(mgx_clr, layer_name = "Metagenomics")
mgx_clr <- mgx_clr[, !colnames(mgx_clr) %in% mgx_outliers, drop = FALSE]
dim(mgx_clr)

##5-FEATURE FILTERATION (based on variance via IQR across samples)
#Calculate IQR across columns for each row (feature)
iqr_values <- apply(mgx_clr, 1, IQR, na.rm = TRUE)
selected_features <- names(sort(iqr_values, decreasing = TRUE)) |> head(1000)
mgx_final <- mgx_clr[selected_features, , drop = FALSE]
dim(mgx_final)
###########################################################################
#Save the output required for Part02 (MOFA+ Analysis)
save(mbx_final, mgx_final, mtx_final, complete_metadata,
     file = "03-results/p01-output.RData")

