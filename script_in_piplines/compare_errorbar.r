#!/usr/bin/env Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2023.10.20
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.xet.tech/s/2G8tHr
#R 语言绘图ggplot2等等：
# https://zzw.xet.tech/s/26edpc

###############################################################################################

library("argparse")
parser <- ArgumentParser(description='use ggpicrust2  to compare diff otu/asv result')

parser$add_argument( "-i", "--table", type="character",required=T,
                     help="input the asv/otu abuance  [required ]",
                     metavar="filepath")
parser$add_argument("-m", "--metadata", type="character",required=T,
                    help="input metadata file path[required]",
                    metavar="filepath")

parser$add_argument( "-t", "--treat", type="character",required=T,
                     help="input treat id in metadata file [required]",
                     metavar="group")
parser$add_argument( "-a", "--groupa", type="character",required=T,
                     help="set group a to compare[required]",
                     metavar="group a")
parser$add_argument( "-b", "--groupb", type="character",required=T,
                     help="set group b to compare[required]",
                     metavar="group b")
parser$add_argument( "-d", "--daa_method", type="character",required=F,default="ALDEx2",
                     help="a character specifying the method for differential abundance analysis, choices are: - \"ALDEx2\": ANOVA-Like Differential Expression tool for high throughput sequencing data - \"DESeq2\": Differential expression analysis based on the negative binomial distribution using DESeq2 - \"edgeR\": Exact test for differences between two groups of negative-binomially distributed counts using edgeR - \"limma.voom\": Limma-voom framework for the analysis of RNA-seq data - \"metagenomeSeq\": Fit logistic regression models to test for differential abundance between groups using metagenomeSeq - \"LinDA\": Linear models for differential abundance analysis of microbiome compositional data - \"Maaslin2\": Multivariate Association with Linear Models (MaAsLin2) for differential abundance analysis - \"Lefser\": Linear discriminant analysis (LDA) effect size algorithm for high-dimensional microbiome data [default=%(default)s]",
                     metavar="daa_method")
parser$add_argument( "--reference", type="character",required=F,default=NULL,
                     help="a character specifying the reference group level, required for several differential abundance analysis methods such as LinDA, limme voom and Maaslin2. This parameter is used to specify the reference group when there are more than two groups. [default=%(default)s]",
                     metavar="reference")
parser$add_argument(  "--select", type="character",nargs='+',required=F,default=NULL,
                      help="	a vector containing sample names for analysis, if NULL all samples are included. This parameter can be used to specify which samples are included in the differential abundance analysis. Default is NULL. [default=%(default)s]",
                      metavar="select")
# parser$add_argument( "-c", "--color", type="character",nargs='+',required=F,default=c("blue", "red"),
#                      help="color map of heatmap, give three color [default=%(default)s]",
#                      metavar="color")
parser$add_argument("-T", "--top", type="integer", default=20,
                    help="The most abundant diff  number to plot errorbar [default %(default)s]",
                    metavar="number")
parser$add_argument("--p_values_threshold", type="double", default=0.05,
                    help=" p_values_threshold for errorbar[default %(default)s]",
                    metavar="number")
parser$add_argument("--order", type="character", default="group",
                    help="A parameter controlling the ordering of the rows in the figure. The options are: \"p_values\" (order by p-values), \"name\" (order by pathway name), \"group\" (order by the group with the highest mean relative abundance), or \"pathway_class\" (order by the pathway category).[default %(default)s]",
                    
                    metavar="order")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default %(default)s]",
                     metavar="path")
parser$add_argument("-p", "--prefix", type="character", default="demo",
                    help="out file name prefix [default %(default)s]",
                    metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=6,
                     help="the height of pic   inches  [default %(default)s]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=10,
                    help="the width of pic   inches [default %(default)s]",
                    metavar="number")
parser$add_argument( "-A", "--groupA", type="character", nargs='+', required=F,
                    help="mamber of group A ")
parser$add_argument( "-B", "--groupB", type="character", nargs='+', required=F,
                    help="mamber of group B ")
parser$add_argument( "--two_group", type="logical", default=FALSE, help="use for two group", metavar="two_group")

opt <- parser$parse_args()

#parser$print_help()

#set some reasonable defaults for the options that are needed,
#but were not specified.
if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}

library(readr)
library(ggpicrust2)
library(tibble)
library(tidyverse)
library(ggprism)
library(patchwork)
library(qiime2R)

#差异比较function
asv_daa <-
  function(abundance,
           metadata,
           group,
           daa_method = "ALDEx2",
           select = NULL,
           p.adjust = "BH",
           reference = NULL) {
    
    # Define valid differential abundance analysis methods
    valid_methods <- c("ALDEx2", "DESeq2", "edgeR", "limma.voom", "metagenomeSeq", "LinDA", "Maaslin2", "Lefser")
    
    # Check if the provided differential abundance analysis method is valid
    if (!daa_method %in% valid_methods) {
      stop(paste("Invalid differential abundance analysis method. Please choose from:",
                 paste(valid_methods, collapse = ", ")))
    }
    
    # Convert metadata to a tibble if it is not already
    if (!tibble::is_tibble(metadata)) {
      message("Converting metadata to tibble...")
      metadata <- tibble::as_tibble(metadata)
    }
    
    # Extract the sample names
    sample_names <- colnames(abundance)
    message("Sample names extracted.")
    
    # Identify the columns in metadata that match the sample names
    message("Identifying matching columns in metadata...")
    matches <- base::lapply(metadata, function(x) {
      intersect(sample_names, x)
    })
    matching_columns <- names(metadata)[sapply(matches, function(x) {
      length(x) == length(sample_names)
    })][1]
    
    # Highlight the importance of matching_columns
    if (!is.null(matching_columns)) {
      message(paste("Matching columns identified:", matching_columns,
                    ". This is important for ensuring data consistency."))
    } else {
      stop("No matching columns found. Please check your input data.")
    }
    
    # If select is null, use all columns, otherwise filter the abundance and metadata
    switch(is.null(select),
           "TRUE" = {
             message("Using all columns in abundance.")
           },
           "FALSE" = {
             message("Filtering the abundance and metadata...")
             abundance <- abundance[, colnames(abundance) %in% select]
             metadata <- metadata[as.matrix(metadata[, matching_columns]) %in% select,]
           })
    
    # Reextract sample names after filtering
    sample_names <- colnames(abundance)
    
    # Convert abundance to a matrix
    message("Converting abundance to a matrix...")
    abundance_mat <- as.matrix(abundance)
    
    # Reorder metadata to match the sample names in abundance
    message("Reordering metadata...")
    metadata_order <- match(sample_names, as.matrix(metadata[, matching_columns]))
    metadata <- metadata[metadata_order,]
    
    # Convert metadata to a matrix and data frame
    message("Converting metadata to a matrix and data frame...")
    metadata_mat <- as.matrix(metadata)
    metadata_df <- as.data.frame(metadata)
    
    # Extract group information and calculate the number of levels
    message("Extracting group information...")
    Group <- factor(metadata_mat[, group])
    Level <- levels(Group)
    length_Level <- length(Level)
    
    switch(
      daa_method,
      "ALDEx2" = {
        # Round the abundance data
        ALDEx2_abundance <- round(abundance)
        
        # Check if there are two levels and execute the relevant analysis
        if (length_Level == 2){
          message("Running ALDEx2 with two groups. Performing t-test...")
          
          # Creating ALDEx2 object for two groups
          ALDEx2_object <- ALDEx2::aldex.clr(
            ALDEx2_abundance,
            Group,
            mc.samples = 256,
            denom = "all",
            verbose = FALSE
          )
          
          # Retrieving t-test results
          ALDEx2_results <- ALDEx2::aldex.ttest(ALDEx2_object,
                                                paired.test = FALSE,
                                                verbose = FALSE)
          # Building the results dataframe
          p_values_df <- data.frame(
            feature = rep(rownames(ALDEx2_results), 2),
            method = c(
              rep("ALDEx2_Welch's t test", nrow(ALDEx2_results)),
              rep("ALDEx2_Wilcoxon rank test", nrow(ALDEx2_results))
            ),
            group1 = rep(Level[1], 2 * nrow(ALDEx2_results)),
            group2 = rep(Level[2], 2 * nrow(ALDEx2_results)),
            p_values = c(ALDEx2_results$we.ep, ALDEx2_results$wi.ep)
          )
          
          message("ALDEx2 analysis with two groups complete.")
          
        } else {
          message("Running ALDEx2 with multiple groups. This might take some time, please wait patiently...")
          
          # Creating ALDEx2 object for multiple groups
          ALDEx2_object <- ALDEx2::aldex.clr(
            ALDEx2_abundance,
            Group,
            mc.samples = 256,
            denom = "all",
            verbose = FALSE
          )
          
          # Retrieving Kruskal-Wallis test results
          ALDEx2_results <- ALDEx2::aldex.kw(ALDEx2_object)
          
          # Building the initial results dataframe
          p_values_df <- data.frame(
            feature = rep(rownames(ALDEx2_results), 2),
            method = c(
              rep("ALDEx2_Kruskal-Wallace test", nrow(ALDEx2_results)),
              rep("ALDEx2_glm test", nrow(ALDEx2_results))
            ),
            p_values = c(ALDEx2_results$kw.ep, ALDEx2_results$glm.ep)
          )
          
          # Loop through levels to complete the results dataframe
          for (k in 1:length_Level) {
            p_values_df <- cbind(p_values_df[, 1:(1 + k)],
                                 rep(Level[k], 2 * nrow(ALDEx2_results)),
                                 p_values_df$p_values)
          }
          colnames(p_values_df)[3:(3 + length_Level)] <- c(paste0("group", 1:length_Level), "p_values")
          
          message("ALDEx2 analysis with multiple groups complete.")
        }
      },
      "DESeq2" = {
        # Inform the user about the requirements of DESeq2
        message("Running DESeq2. Note: DESeq2 is only suitable for comparison between two groups.")
        
        # Rename columns in metadata for DESeq2
        DESeq2_metadata <- metadata_df
        DESeq2_abundance_mat <- abundance_mat
        DESeq2_colnames <- colnames(DESeq2_metadata)
        DESeq2_colnames[DESeq2_colnames == group] <- "Group_group_nonsense"
        colnames(DESeq2_metadata) <- DESeq2_colnames
        DESeq2_metadata[, "Group_group_nonsense"] <- factor(DESeq2_metadata[, "Group_group_nonsense"])
        
        # Generate combinations of groups for comparison
        DESeq2_combinations <- utils::combn(unique(DESeq2_metadata[, "Group_group_nonsense"]), 2)
        DESeq2_results <- list()
        
        # Loop through combinations and perform DESeq2 analysis
        message("Performing pairwise comparisons with DESeq2...")
        for (i in seq_len(ncol(DESeq2_combinations))) {
          j <- DESeq2_combinations[, i]
          
          # Subsetting the data for the current combination of groups
          DESeq2_sub_group <- DESeq2_metadata$Group_group_nonsense %in% j
          DESeq2_metadata_sub <- DESeq2_metadata[DESeq2_sub_group,]
          DESeq2_abundance_mat_sub <- DESeq2_abundance_mat[, DESeq2_sub_group]
          DESeq2_abundance_mat_sub <- round(DESeq2_abundance_mat_sub)
          
          # Creating DESeq2 object and performing analysis
          DESeq2_object <- DESeq2::DESeqDataSetFromMatrix(
            countData = DESeq2_abundance_mat_sub,
            colData = DESeq2_metadata_sub,
            design = ~ Group_group_nonsense
          )
          DESeq2_object <- BiocGenerics::estimateSizeFactors(DESeq2_object, type = "poscounts")
          DESeq2_object_finish <- DESeq2::DESeq(DESeq2_object)
          DESeq2_results[[i]] <- DESeq2::results(DESeq2_object_finish)
        }
        
        # Compile the results into a data frame
        message("Compiling DESeq2 results...")
        DESeq2_results_nrow <- unlist(lapply(DESeq2_results, function(x) nrow(x)))
        DESeq2_results_matrix <- as.matrix(do.call(rbind, DESeq2_results))
        DESeq2_combinations_matrix_t <- t(DESeq2_combinations)
        DESeq2_group_matrix <- matrix(ncol = 2)
        
        # Loop through to build the final results matrix
        for (i in 1:length(DESeq2_results_nrow)) {
          DESeq2_group_matrix <- rbind(matrix(
            rep(DESeq2_combinations_matrix_t[i,], times = DESeq2_results_nrow[i]),
            ncol = 2,
            byrow = TRUE
          ), DESeq2_group_matrix)
        }
        
        # Cleanup and format the results matrix
        DESeq2_group_matrix <- DESeq2_group_matrix[stats::complete.cases(DESeq2_group_matrix),]
        colnames(DESeq2_group_matrix) <- c("group1", "group2")
        p_values_matrix <- cbind(
          feature = rownames(DESeq2_results_matrix),
          method = "DESeq2",
          DESeq2_group_matrix,
          p_values = as.vector(DESeq2_results_matrix[, "pvalue"])
        )
        p_values_df <- as.data.frame(p_values_matrix)
        
        message("DESeq2 analysis complete.")
      },
      "Maaslin2" = {
        # Inform the user that Maaslin2 is starting
        message("Running Maaslin2 analysis...")
        
        # Preparing the data for Maaslin2
        Maaslin2_abundance_mat <- abundance_mat
        Maaslin2_abundance_mat <- t(Maaslin2_abundance_mat)
        Maaslin2_metadata_df <- metadata_df
        rownames(Maaslin2_metadata_df) <- Maaslin2_metadata_df[, matching_columns]
        Maaslin2_metadata_df <- dplyr::select(Maaslin2_metadata_df, -matching_columns)
        
        # Perform Maaslin2 analysis based on the number of levels
        message("Performing Maaslin2 analysis...")
        switch(length_Level == 2,
               "TRUE" = {
                 Maaslin2_results <- Maaslin2::Maaslin2(
                   Maaslin2_abundance_mat,
                   Maaslin2_metadata_df,
                   output = paste0("Maaslin2_results_", group),
                   transform = "AST",
                   fixed_effects = group,
                   reference = Level,
                   normalization = "TSS",
                   standardize = TRUE,
                   min_prevalence = 0.1
                 )
                 p_values_matrix <- cbind(
                   feature = Maaslin2_results$results$feature,
                   method = "Maaslin2",
                   group1 = Level[1],
                   group2 = Level[2],
                   p_values = Maaslin2_results$results$pval
                 )
                 p_values_df <- as.data.frame(p_values_matrix)
               },
               {
                 Maaslin2_results <- Maaslin2::Maaslin2(
                   Maaslin2_abundance_mat,
                   Maaslin2_metadata_df,
                   output = paste0(opt$outdir,"/Maaslin2_results_", group),
                   transform = "AST",
                   fixed_effects = group,
                   reference = paste0(group, ",", reference),
                   normalization = "TSS",
                   standardize = TRUE,
                   min_prevalence = 0.1
                 )
                 p_values_matrix <- cbind(
                   feature = Maaslin2_results$results$feature,
                   method = "Maaslin2",
                   group1 = Maaslin2_results$results$value,
                   group2 = reference,
                   p_values = Maaslin2_results$results$pval
                 )
                 p_values_df <- as.data.frame(p_values_matrix)
               })
        
        # Inform the user of where to find the results
        message(paste0(
          "Maaslin2 analysis complete. You can view the full analysis results and logs in the current default file location: ",
          opt$outdir,
          "/Maaslin2_results_",
          group
        ))
      },
      "LinDA" = {
        # Inform the user that LinDA is starting
        message("Running LinDA analysis...")
        
        # Preparing the data for LinDA
        LinDA_metadata_df <- metadata_df
        LinDA_colnames <- colnames(LinDA_metadata_df)
        LinDA_colnames[LinDA_colnames == group] <- "Group_group_nonsense_"
        colnames(LinDA_metadata_df) <- LinDA_colnames
        rownames(LinDA_metadata_df) <- LinDA_metadata_df[, matching_columns]
        LinDA_metadata_df <- dplyr::select(LinDA_metadata_df, -matching_columns)
        LinDA_metadata_df$Group_group_nonsense_ <- factor(LinDA_metadata_df$Group_group_nonsense_)
        
        # Check conditions for LinDA analysis
        if (length_Level != 2) {
          if (is.null(reference)) {
            stop("Error: A reference group is required when using LinDA or limma voom for comparisons among more than two groups. Please specify a reference group.")
          }
          LinDA_metadata_df$Group_group_nonsense_ <- stats::relevel(LinDA_metadata_df$Group_group_nonsense_, ref = reference)
        }
        
        # Perform LinDA analysis
        message("Performing LinDA analysis...")
        LinDA_results <- MicrobiomeStat::linda(abundance,
                                               LinDA_metadata_df,
                                               feature.dat.type = 'count',
                                               formula = "~Group_group_nonsense_",
                                               alpha = 0.05,
        )$output
        
        # Processing LinDA results
        message("Processing LinDA results...")
        if (length_Level != 2){
          for (i in 1:length(LinDA_results)) {
            LinDA_results[[i]] <- cbind(
              feature = rownames(LinDA_results[[i]]),
              method = "LinDA",
              group1 = substr(names(LinDA_results)[i], 22, stop = nchar(names(LinDA_results)[i])),
              group2 = reference,
              p_values = LinDA_results[[i]]$pvalue
            )
          }
        }else{
          for (i in 1:length(LinDA_results)) {
            LinDA_results[[i]] <- cbind(
              feature = rownames(LinDA_results[[i]]),
              method = "LinDA",
              group1 = Level[1],
              group2 = Level[2],
              p_values = LinDA_results[[i]]$pvalue
            )
          }
        }
        
        # Inform the user that LinDA analysis is complete
        message("LinDA analysis is complete.")
        
        # Combining the results
        p_values_matrix <- as.matrix(do.call(rbind, LinDA_results))
        p_values_df <- as.data.frame(p_values_matrix)
      },
      "edgeR" = {
        message("Processing data with edgeR method...")
        
        # Rounding the abundance matrix values
        edgeR_abundance_mat <- round(abundance_mat)
        
        # Initializing edgeR object
        message("Initializing edgeR object...")
        edgeR_object <- edgeR::DGEList(counts = edgeR_abundance_mat, group = Group)
        
        # Normalization
        message("Calculating normalization factors...")
        edgeR_object <- edgeR::calcNormFactors(edgeR_object)
        
        # Estimating common dispersion
        message("Estimating common dispersions...")
        edgeR_object <- edgeR::estimateCommonDisp(edgeR_object, verbose = TRUE)
        
        # Check if there are only two levels
        switch(length_Level == 2,
               "TRUE" = {
                 # For two groups, perform exact test
                 message("Performing exact test for two groups...")
                 edgeR_results <- edgeR::exactTest(edgeR_object, pair = c(1, 2))
                 
                 # Extracting and structuring results
                 p_values_matrix <-
                   cbind(
                     feature = rownames(edgeR_abundance_mat),
                     method = "edgeR",
                     group1 = Level[1],
                     group2 = Level[2],
                     p_values = edgeR_results$table$PValue
                   )
                 p_values_df <- as.data.frame(p_values_matrix)
               },
               {
                 # For more than two groups, perform multiple tests
                 message("Performing multiple exact tests for multiple groups...")
                 
                 edgeR_results <- list()
                 edgeR_numbers <- seq_along(Level)
                 edgeR_combinations <- utils::combn(edgeR_numbers, 2)
                 
                 for (j in 1:sum(1:(length_Level - 1))) {
                   message(paste("Processing combination", j, "of", sum(1:(length_Level - 1)), "..."))
                   DGEExact <- edgeR::exactTest(edgeR_object, pair = edgeR_combinations[, j])
                   edgeR_results[[j]] <- cbind(
                     feature = rownames(DGEExact$table),
                     method = "edgeR",
                     group1 = DGEExact$comparison[1],
                     group2 = DGEExact$comparison[2],
                     p_values = DGEExact$table$PValue
                   )
                 }
                 
                 # Combining all results
                 message("Combining results...")
                 p_values_matrix <- as.matrix(do.call(rbind, edgeR_results))
                 p_values_df <- as.data.frame(p_values_matrix)
               })
        
        message("edgeR processing completed.")
      },
      "limma.voom" = {
        # Inform the user that limma voom analysis is starting
        message("Starting limma voom analysis...")
        
        # Preparing the data for limma voom analysis
        limma_voom_abundance_mat <- round(abundance_mat)
        
        # Check the number of levels and set the reference group accordingly
        if (length_Level != 2) {
          if (is.null(reference)) {
            stop("Error: A reference group is required when using limma voom for comparisons among more than two groups. Please specify a reference group.")
          }
          Group <- stats::relevel(Group, ref = reference)
          message(paste0("Using '", reference, "' as the reference group for limma voom analysis."))
        } else {
          reference <- Level[1]
          Group <- stats::relevel(Group, ref = reference)
          message(paste0("Using '", reference, "' as the default reference group for limma voom analysis with two levels."))
        }
        
        # Perform limma voom analysis
        message("Performing limma voom analysis...")
        limma_voom_object <- edgeR::DGEList(counts = limma_voom_abundance_mat, group = Group)
        limma_voom_object <- edgeR::calcNormFactors(limma_voom_object)
        limma_voom_Fit <- limma::lmFit(limma::voom(limma_voom_object))
        limma_voom_Fit <- limma::eBayes(limma_voom_Fit)
        
        # Collect p-values
        p_values_matrix <- cbind(
          feature = rep(rownames(abundance), length_Level - 1),
          method = "limma.voom",
          group1 = reference,
          group2 = rep(substr(
            colnames(limma_voom_Fit$p.value)[-1], 6, nchar(colnames(limma_voom_Fit$p.value)[-1])
          ), each = nrow(abundance)),
          p_values = c(limma_voom_Fit$p.value[,-1])
        )
        
        # Convert to a data frame
        p_values_df <- as.data.frame(p_values_matrix)
        
        # Inform the user that the analysis is complete
        message("Limma voom analysis complete.")
      },
      "metagenomeSeq" = {
        # Inform the user that metagenomeSeq analysis is starting
        message("Starting metagenomeSeq analysis...")
        
        # Preparing the data for metagenomeSeq analysis
        metagenomeSeq_combinations <- utils::combn(Level, 2)
        metagenomeSeq_results_list <- list()
        
        # Loop through the combinations
        for (i in seq_len(ncol(metagenomeSeq_combinations))) {
          message(paste0("Processing combination ", i, " of ", ncol(metagenomeSeq_combinations), "..."))
          
          # Subset the data for the current combination
          sub_metadata_df <- metadata_df[metadata_df[, group] %in% metagenomeSeq_combinations[, i], ]
          sub_abundance <- abundance[, metadata_df[, group] %in% metagenomeSeq_combinations[, i]]
          
          # Perform metagenomeSeq analysis
          metagenomeSeq_list <- list(sub_abundance, as.data.frame(rownames(sub_abundance)))
          metagenomeSeq_metadata_df <- sub_metadata_df
          rownames(metagenomeSeq_metadata_df) <- metagenomeSeq_metadata_df[, matching_columns]
          metagenomeSeq_metadata_df <- dplyr::select(metagenomeSeq_metadata_df, -matching_columns)
          metagenomeSeq_colnames <- colnames(metagenomeSeq_metadata_df)
          metagenomeSeq_colnames[metagenomeSeq_colnames == group] <- "Group_group_nonsense_"
          colnames(metagenomeSeq_metadata_df) <- metagenomeSeq_colnames
          metagenomeSeq_phenotypeData <- Biobase::AnnotatedDataFrame(metagenomeSeq_metadata_df)
          metagenomeSeq_object <- metagenomeSeq::newMRexperiment(metagenomeSeq_list[[1]], phenoData = metagenomeSeq_phenotypeData)
          metagenomeSeq_object <- metagenomeSeq::cumNorm(metagenomeSeq_object, p = metagenomeSeq::cumNormStatFast(metagenomeSeq_object))
          metagenomeSeq_mod <- stats::model.matrix(~ Group_group_nonsense_, data = Biobase::pData(metagenomeSeq_object))
          metagenomeSeq_results <- metagenomeSeq::fitFeatureModel(metagenomeSeq_object, metagenomeSeq_mod)
          
          # Store the results
          metagenomeSeq_results_list[[i]] <- cbind(
            feature = names(metagenomeSeq_results@pvalues),
            method = "metagenomeSeq",
            group1 = metagenomeSeq_combinations[, i][1],
            group2 = metagenomeSeq_combinations[, i][2],
            p_values = as.vector(metagenomeSeq_results@pvalues)
          )
        }
        
        # Combine the results into a matrix
        message("Combining results...")
        p_values_matrix <- as.matrix(do.call(rbind, metagenomeSeq_results_list))
        
        # Convert to a data frame
        p_values_df <- as.data.frame(p_values_matrix)
        
        # Inform the user that the analysis is complete
        message("MetagenomeSeq analysis complete.")
      }
      ,
      "Lefser" = {
        # Inform the user that Lefser analysis is starting
        message("Starting Lefser analysis...")
        
        # Preparing the data for Lefser analysis
        Lefser_combinations <- utils::combn(Level, 2)
        Lefser_results <- list()
        Lefser_metadata_df <- metadata_df
        
        # Loop through the combinations
        for (i in seq_len(ncol(Lefser_combinations))) {
          message(paste0("Processing combination ", i, " of ", ncol(Lefser_combinations), "..."))
          
          # Subset the data for the current combination
          Lefser_sub_metadata_df <- Lefser_metadata_df[Lefser_metadata_df[, group] %in% Lefser_combinations[, i], ]
          Lefser_sub_abundance <- abundance[, Lefser_metadata_df[, group] %in% Lefser_combinations[, i]]
          colnames(Lefser_sub_metadata_df)[colnames(Lefser_sub_metadata_df) == group] <- "Group_group_nonsense_"
          Lefser_sub_metadata_df$Group_group_nonsense_ <- factor(Lefser_sub_metadata_df$Group_group_nonsense_)
          
          # Perform Lefser analysis
          Lefser_object <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = as.matrix(Lefser_sub_abundance)),
                                                                      colData = Lefser_sub_metadata_df)
          Lefser_kw_filter <- apply(Lefser_object@assays@data$counts, 1L, function(x) {
            stats::kruskal.test(x ~ as.numeric(Lefser_sub_metadata_df[, "Group_group_nonsense_"]) -
                                  1)[["p.value"]]
          })
          if (!sum(stats::na.omit(as.numeric(Lefser_kw_filter < 0.05)))) {
            next
          }
          Lefser_results[[i]] <- cbind(
            feature = lefser::lefser(Lefser_object, groupCol = "Group_group_nonsense_")$Names,
            method = "Lefser",
            group1 = Lefser_combinations[, i][1],
            group2 = Lefser_combinations[, i][2],
            effect_scores = lefser::lefser(Lefser_object, groupCol = "Group_group_nonsense_")$scores
          )
        }
        
        # Combine the results into a matrix
        message("Combining results...")
        p_values_matrix <- as.matrix(do.call(rbind, Lefser_results))
        
        # Convert to a data frame
        p_values_df <- as.data.frame(p_values_matrix)
        
        # Inform the user that Lefser analysis is complete
        message("Lefser analysis complete.")
        
        # Warn the user that Lefser results are not suitable for pathway_errorbar visualization
        message("Warning: Lefser results are not suitable for visualization with pathway_errorbar, as Lefser does not support outputting p-values.")
        
        # Return the results
        return(p_values_df)
      }
    )
    
    valid_p_adjust <- c("BH", "holm", "bonferroni",  "hochberg", "fdr", "none")
    
    if (!p.adjust %in% valid_p_adjust) {
      stop(paste("Invalid p.adjust method. Please choose from:",
                 paste(valid_p_adjust, collapse = ", ")))
    }
    
    # Checking if p_values_df exists and has any rows
    if (!exists("p_values_df") || nrow(p_values_df) == 0) {
      stop("Notice: There are no statistical significances detected. This is not an error, but it might indicate that your data does not contain any values passing the set significance threshold (p<=0.05). You may refer to the tutorial's FAQ for further help and suggestions.")
    }
    
    switch(
      p.adjust,
      "BH" = {
        adjusted_p_values <- p.adjust(p_values_df$p_values, method = "BH")
      },
      "holm" = {
        adjusted_p_values <- p.adjust(p_values_df$p_values, method = "holm")
      },
      "bonferroni" = {
        adjusted_p_values <-
          p.adjust(p_values_df$p_values, method = "bonferroni")
      },
      "hochberg" = {
        adjusted_p_values <-
          p.adjust(p_values_df$p_values, method = "hochberg")
      },
      "fdr" = {
        adjusted_p_values <-
          p.adjust(p_values_df$p_values, method = "fdr")
      },
      "none" = {
        adjusted_p_values <-
          p.adjust(p_values_df$p_values, method = "none")
      }
    )
    
    daa_results_df <-
      cbind(p_values_df, adj_method = p.adjust, p_adjust = adjusted_p_values)
    return(daa_results_df)
  }


##########################lefser plot lda Score##########################
.trunc1 <- function(scores_df, trim.names){
  Names <- gsub("`", "", scores_df[["feature"]])
  if (trim.names) {
    listNames <- strsplit(Names, "\\||\\.")
    Names <- vapply(listNames, tail, character(1L), 1L)
  }
  scores_df[["feature"]] <- Names
  return(scores_df)
}

lefserPlot1 <- function(df, colors = c("red", "forestgreen"),
                       trim.names = TRUE) {
  #df <- .trunc1(df, trim.names)

  group <- ifelse(df$effect_scores > 0, head(df$group2, 1), head(df$group1, 1))
  df$group <- factor(group, levels = c(head(df$group1, 1),head(df$group2, 1)))
  df$effect_scores=as.double(df$effect_scores)
  print(df)
  plt <- ggplot(df, aes(reorder(feature, effect_scores), effect_scores)) + ylab("LDA SCORE (log 10)") +
    theme(
      axis.title.y = element_blank(),
      axis.title.x = element_text(size = 11, face = "bold"),
      axis.text.y  = element_text(
        vjust = 0.7,
        size = 9,
        face = "bold"
      ),
      axis.text.x  = element_text(
        vjust = 0.7,
        size = 9,
        face = "bold"
      ),
      plot.title = element_text(
        hjust = 0.5,
        size = 13,
        face = "bold"
      ),legend.position="top"
    ) +
    geom_bar(stat = "identity", aes(fill = group)) +
    scale_fill_manual(values = colors) +
    coord_flip()
  return(plt)
}
#########################################################

# fn 为文件名，如："zhi.txt"
# suff为后缀名，如："txt"
testsuffix<-function(fn,suff){
  # 对文件名fn进行分割，如"zhi.txt"，分割依据是“.”
  # "fixed = TRUE"：以防 "." 成为正则表达式
  # 返回的是一个列表
  parts<-strsplit(fn,".",fixed = TRUE)
  # 取出列表的第一个元素，并计算长度
  nparts<-length(parts[[1]])
  # 取出列表第一个元素中的最后一个，并判断是否和 后缀名一致
  return(parts[[1]][nparts]==suff)
}




# opt$table = "/home/wanghj/tmp/30pig/ann/3.export_data/taxa_summary/absolute_abundance/feature_table_tax_L7.txt"

#setwd("/share/nas3/huangls/test/ampliseq/my_ampliseq/06.asv_analysis/")
# 
# # Load metadata as a tibble
# # data(metadata)
#metaData <- read_delim("..//metadata.ckd.txt", delim = "\t", escape_double = FALSE, trim_ws = TRUE) 

metaData <- read_delim(opt$metadata, delim = "\t", escape_double = FALSE, trim_ws = TRUE,comment = "") 

# Load KO abundance as a data.frame
# data(abundance_data)

if(testsuffix(opt$table,"qza")){
  
  qza=read_qza(opt$table)
  #abundance_data=qza$data
  abundance_data=as.data.frame(qza$data)
  
  
}else{
  #abundance_data <- read.delim("../05.export_data/taxa_summary/absolute_abundance/feature_table_tax_L5.txt",row.names = 1,header = T,check.names = F,skip = 1)
  
  abundance_data <- read.delim(opt$table,row.names = 1,header = T,check.names = F,skip = 1)
  
}

##################### func by xun ############################
# opt$groupA= c("P133","P140","P170","P194","P199")
# opt$groupB= c("C11","C12","C13","C14","C15")
# opt$two_group = TRUE
# opt$metadata ="/home/wanghj/tmp/30pig/fastmap.txt"
# abundance_data <- read.delim(opt$table,row.names = 1,header = T,check.names = F,skip = 1)
# metaData <- read_delim(opt$metadata, delim = "\t", escape_double = FALSE, trim_ws = TRUE,comment = "") 

source("/home/wanghj/piplines/micro_biome_v2/scripts/func_by_xun.r")


result <- filter_with_group(abundance_data, metaData, opt)

metaData <- result[[2]]

abundance_data <- result[[1]]
abundance_data <- process_abundance_data(abundance_data, opt)



#head(metaData)
#head(abundance_data)


# opt=list()
# opt$treat="type"
# opt$groupa="CKD"
# opt$groupb="HC"
# opt$daa_method="ALDEx2"
# opt$select=NULL
# opt$reference=NULL
#subset abundance_data=select(abundance_data,metaData[,1,drop=T])






metaData=filter(metaData,get(opt$treat) %in% c(opt$groupa,opt$groupb))


abundance_data=select(abundance_data,metaData[,1,drop=T])



# Perform pathway DAA using ALDEx2 method
# Please change column_to_rownames() to the feature column if you are not using example dataset
# Please change group to "your_group_column" if you are not using example dataset
daa_results_df <- asv_daa(abundance = abundance_data , 
                              metadata = metaData, 
                              group = opt$treat, 
                              daa_method = opt$daa_method, 
                              select = opt$select, 
                              reference = opt$reference)


write.table(daa_results_df,file =paste(opt$outdir,"/",opt$prefix,".",opt$daa_method,".diff-result.tsv",sep=""), quote = F,sep = "\t",row.names = F)
# 
# head(abundance_data)
# head(daa_results_df)
ab=rownames_to_column(abundance_data, var = "feature")
abundance_diff = ab %>% 
  right_join(
    daa_results_df ,by="feature"
  ) 
write.table(abundance_diff,file =paste(opt$outdir,"/",opt$prefix,".",opt$daa_method,".diff-abundance.tsv",sep=""), quote = F,sep = "\t",row.names = F)


# Filter results for ALDEx2_Kruskal-Wallace test method
#setwd(opt$outdir)

for(method in unique(daa_results_df$method)){
  
  #method="ALDEx2_Wilcoxon rank test"
  daa_sub_method_results_df <- daa_results_df[daa_results_df$method == method, ]
  
  # Annotate pathway results without KO to KEGG conversion
  #daa_annotated_sub_method_results_df <- pathway_annotation(pathway = pathway, daa_results_df = daa_sub_method_results_df, ko_to_kegg = F)
  # Generate pathway error bar plot
  # Please change column_to_rownames() to the feature column
  # Please change Group to metadata$your_group_column if you are not using example dataset
  if(method =="Lefser"){
    cat("Lefser results are not suitable for visualization with errorbar, as Lefser does not support outputting p-values.\n")

    errorbar=gsub(" ","_",method)
    errorbar=gsub("'","",errorbar)
    p=lefserPlot1(daa_sub_method_results_df)
    #str(daa_sub_method_results_df)
    pdf(file=paste(opt$outdir,"/",opt$prefix,".",errorbar,".LDA-score.pdf",sep=""), height=opt$height, width=opt$width*1.3)
    print(p)
    dev.off()
    png(filename=paste(opt$outdir,"/",opt$prefix,".",errorbar,".LDA-score.png",sep=""), height=opt$height*300, width=opt$width*1.3*300, res=300, units="px")
    print(p)
    dev.off()
  
  }else if (method =="Maaslin2"){
    cat("Maaslin2 results are not suitable for errorbar , bug need fix\n")
  }else{
    #print(head(abundance_data))
    daa_sub_method_results_df_plot = daa_sub_method_results_df %>% arrange(p_adjust) %>% slice(1:opt$top)
    p <- pathway_errorbar(abundance = abundance_data , daa_results_df = daa_sub_method_results_df_plot, Group = metaData[,opt$treat,drop=T], p_values_threshold = opt$p_values_threshold, order = opt$order,
                          select = NULL, 
                          ko_to_kegg = FALSE, 
                          p_value_bar = TRUE, 
                          #colors = opt$color, 
                          x_lab = "feature")
    
    errorbar=gsub(" ","_",method)
    errorbar=gsub("'","",errorbar)
    pdf(file=paste(opt$outdir,"/",opt$prefix,".",errorbar,".errorbar.pdf",sep=""), height=opt$height, width=opt$width*1.3)
    print(p)
    dev.off()
    png(filename=paste(opt$outdir,"/",opt$prefix,".",errorbar,".errorbar.png",sep=""), height=opt$height*300, width=opt$width*1.3*300, res=300, units="px")
    print(p)
    dev.off()
    
  }

 
  
  
}
