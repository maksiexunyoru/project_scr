#!/usr/bin/env Rscript
############################################################################
# 北京组学生物科技有限公司
# author xun
# date 2023.12.8
# version 1.0
###############################################################################################


library(microbiomeMarker)
library(ggplot2)
library("argparse")
library("phyloseq")
library("cowplot")

parser <- ArgumentParser(description = "use microbiomeMarker to compare diff")

parser$add_argument("-i", "--inputs", type = "character", required = TRUE, help = "Comma-separated input files.")
parser$add_argument("-o", "--output", type = "character", required = FALSE, help = "Output file name. ", default = getwd())
parser$add_argument("-g", "--group", type = "character", required = FALSE, help = "Group file name. ", default = "group")

parser$add_argument("-t", "--type",
    type = "character", required = FALSE,
    help = "Input type. Options: 'dada2', 'qiime2', 'picrust2', 'biom'.
    For dada2: 'seq_tab ,tax_tab, sam_tab'.
    For qiime2: 'otu_qza, taxa_qza, sam_tab, tree_qza'.
    For picrust2: 'otu_tab, tree_file'.
    For biom: 'otu_tab, tree_file', fastmap.",
    default = "biom"
)

parser$add_argument("-n", "--normalizatiom",
    type = "character", required = FALSE,
    help = "Normalization method. including: 'tss', 'css', 'clr', 'cpm', 'rarefy', 'tmm', 'rle'.",
    default = "tss"
)

parser$add_argument("-m", "--method", type = "character", required = FALSE, help = "Method to use. Options: 'wilcox', 'ttest', 'lda'.")
parser$add_argument("--wilcoxon_cutoff", type = "numeric", required = FALSE, help = "Wilcoxon p-value cutoff.", default = 0.05)
parser$add_argument("--kw_cutoff", type = "numeric", required = FALSE, help = "Kruskal-Wallis p-value cutoff.", default = 0.05)
parser$add_argument("--lda_cutoff", type = "numeric", required = FALSE, help = "LDA score cutoff.", default = 2)
parser$add_argument("--all_lda_cutoff", type = "numeric", required = FALSE, help = "LDA score cutoff for all levels.", default = 4)
parser$add_argument('--project', type = 'character', required = FALSE, help = 'project type, 16s or 18s or ITS', default = '16s')

args <- parser$parse_args()


# args$inputs = "/share/nas3/wanghj/project/zx-20240918-807_16sits_12bee/616s/ann/3.export_data/feature_table_tax.biom,/share/nas3/wanghj/project/zx-20240918-807_16sits_12bee/616s/fastmap.txt,/share/nas3/wanghj/project/zx-20240918-807_16sits_12bee/616s/ann/3.export_data/tree.nwk"
# args$group = 'group'
# args$output = '/share/nas3/wanghj/project/zx-20240918-807_16sits_12bee/616s/ann/5.asv_diff_stat/lefse/'
# args$inputs = "/share/nas3/wanghj/project/zx-20240918-807_16sits_12bee/6its/ann/3.export_data/feature_table_tax.biom,/share/nas3/wanghj/project/zx-20240918-807_16sits_12bee/6its/fastmap.txt"






############# function

# import data
import_data <- function(input_files, levels) {
    # Clean up each file path, removing whitespace characters before and after
    cleaned_files <- sapply(input_files, trimws)
    if (args$type == "biom") { # biom
        fastmap <- read.table(cleaned_files[2], header = TRUE, sep = "\t", row.names = 1, comment.char = "", check.names = FALSE)
        if (length(cleaned_files) == 2) {
            ps <- import_biom(cleaned_files[1])
        } else if (length(cleaned_files) == 3) {
            ps <- import_biom(cleaned_files[1], treefilename = cleaned_files[3])
        }
        sampledata <- sample_data(fastmap)
        ps <- merge_phyloseq(ps, sampledata)
        # change ps's ranks name
        tax_table_df <- as.data.frame(tax_table(ps))
        colnames(tax_table_df) <- levels
        new_tax_table <- tax_table(as.matrix(tax_table_df))
        rownames(new_tax_table) <- taxa_names(ps)
        tax_table(ps) <- new_tax_table
    } else if (args$type == "dada2") { # dada2
        seq_tab <- cleaned_files[1]
        tax_tab <- cleaned_files[2]
        sam_tab <- cleaned_files[3]
        ps <- import_dada2(seq_tab = seq_tab, tax_tab = tax_tab, sam_tab = sam_tab)
    } else if (args$type == "qiime2") { # qiime2
        otu_qza <- cleaned_files[1]
        taxa_qza <- cleaned_files[2]
        sample_file <- cleaned_files[3]
        tree_qza <- cleaned_files[4]
        ps <- import_qiime2(otu_qza = otu_qza, taxa_qza = taxa_qza, sam_tab = sample_file, tree_qza = tree_qza)
    } else {
        stop("Incorrect number of input files.")
    }
    return(ps)
}

# main function for lefse
process_single_taxonomic_rank <- function(ps_sub, primary_group_var, taxrank, args, level = NULL) {
    ps_rank <- tax_glom(ps_sub, taxrank = taxrank)
    cat("Processing taxonomic level:", taxrank, if (!is.null(level)) paste("for group:", level), "\n")
    
    result <- run_lefse(
        ps_rank,
        wilcoxon_cutoff = args$wilcoxon_cutoff,
        norm = "CPM",
        group = primary_group_var,
        kw_cutoff = args$kw_cutoff,
        multigrp_strat = TRUE,
        lda_cutoff = args$lda_cutoff
    )
    return(result)
}


#####################################################################
# step 1: import data
levels <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
# levels <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")


input_files <- lapply(strsplit(args$inputs, ","), function(x) trimws(x))[[1]]
group <- lapply(strsplit(args$group, ","), function(x) trimws(x))[[1]]

colors <- c("darkgreen", "red", "blue", "orange", "purple", "pink", "cyan")

ps <- import_data(input_files, levels)
if (args$project == 'ITS' & ncol(tax_table(ps)) == 8) {
    not_na_7 <- !is.na(tax_table(ps)[, 7])
    not_na_8 <- !is.na(tax_table(ps)[, 8])

    tax_table(ps)[not_na_7 & not_na_8, 7] <- paste(tax_table(ps)[not_na_7 & not_na_8, 7], tax_table(ps)[not_na_7 & not_na_8, 8], sep = "_")

    tax_table(ps) <- tax_table(ps)[, -8]
}


results_list = list()
results_all = list()


# View(otu_table(ps))
# View(tax_table(ps))
# View(sample_data(ps))


#####################################################################
# step 3 : differential analysis

###### lefse ########  defult normalization is cpm
if (length(group) == 1) {
    primary_group_var <- group[1]
    print (paste0("Processing taxonomic level: all levels"))
    colnames(tax_table(ps))
    tryCatch({
        results_all[1] = run_lefse(ps, group = primary_group_var, norm = "CPM", wilcoxon_cutoff = args$wilcoxon_cutoff,kw_cutoff = args$kw_cutoff, multigrp_strat = TRUE, lda_cutoff = args$all_lda_cutoff)
        print(paste0("successful with all levels"))
    }, error = function(e) {
        print(paste0("Error processing ", primary_group_var, ": ", e$message))
    })
    for (i in 2:length(levels)) {
      for (attempt_count in 1:3) {
        tryCatch({
          result <- process_single_taxonomic_rank(ps, group[1], levels[i], args)
          results_list[[paste(group[1], levels[i], sep = "_")]] <- result
          print(paste0("successful with ", levels[i]))
          break # break out of the for loop
        }, error = function(e) {
          cat("Attempt", attempt_count, "for taxonomic level", levels[i], "in level", group[1], "failed with error:", e$message, "\n")
        })
        if (attempt_count == 3) {
          cat("Skipping taxonomic level", levels[i], "in level", group[1], "after 3 attempts.\n")
        }
      }
    }
} else if (length(group) == 2) {
    print (paste0("groupnum : ", 2))
    group_counts <- sapply(group, function(g) length(unique(sample_data(ps)[[g]])))

    primary_group_var <- group[1]
    secondary_group_var <- group[2]
    print (paste0("Processing taxonomic level: all levels"))
    tryCatch({
        results_all[1] = run_lefse(ps, group = primary_group_var, norm = "CPM", wilcoxon_cutoff = args$wilcoxon_cutoff,kw_cutoff = args$kw_cutoff, multigrp_strat = TRUE, lda_cutoff = args$all_lda_cutoff)
        results_all[2] = run_lefse(ps, group = secondary_group_var, norm = "CPM", wilcoxon_cutoff = args$wilcoxon_cutoff,kw_cutoff = args$kw_cutoff, multigrp_strat = TRUE, lda_cutoff = args$all_lda_cutoff)
        print(paste0("successful with all levels"))
    }, error = function(e) {
        print(paste0("Error processing ", primary_group_var, ": ", e$message))
    })

    print (paste0("primary_group_var : ", primary_group_var, "group_counts : ", group_counts[1]))
    print (paste0("secondary_group_var : ", secondary_group_var, "group_counts : ", group_counts[2]))
    
    for (level in unique(sample_data(ps)[[secondary_group_var]])) {
        print (paste0("level : ", level))
        ps_sub <- subset_samples(ps, get(secondary_group_var) == level)

        for (i in 2:length(levels)) {
            for (attempt_count in 1:5) {
                tryCatch({
                    result <- process_single_taxonomic_rank(ps_sub, primary_group_var, levels[i], args, level)
                    results_list[[paste(primary_group_var, level, levels[i], sep = "_")]] <- result
                    print(paste0("successful with ", levels[i]))
                    break # break out of the for loop
                }, error = function(e) {
                    cat("Attempt", attempt_count, "for taxonomic level", levels[i], "in level", level, "failed with error:", e$message, "\n")
                })
                if (attempt_count == 5) {
                    cat("Skipping taxonomic level", levels[i], "in level", level, "after 5 attempts.\n")
                }
            }
        }
    }
} else {
    stop("Incorrect number of group files.")
}



# workflow
plot_and_save_results_nested <- function(results_list, base_folder_path, gpname=group) {
    # base_folder_path = args$output
    for (res_name in names(results_list)) {
        print(paste0('Processing res_name: ', res_name))
        if (length(gpname) == 1) {
            primary_group <- gpname
            level_name <- gsub(paste0("^", gpname, "_"), "", res_name)
            
            new_folder_path <- file.path(base_folder_path, primary_group)
        } else if (length(gpname) == 2) {
            split_names <- unlist(strsplit(res_name, "_"))
            primary_group <- split_names[1]
            level_name <- split_names[length(split_names)]

            new_folder_path <- file.path(base_folder_path, primary_group)
        
        }

        tryCatch({
            print(paste0("plot_and_save_results(results_list[['", res_name, "']], '", new_folder_path, "', '", primary_group, "', '", level_name, "')"))
            plot_and_save_results(results_list[[res_name]], new_folder_path, primary_group, level_name)
        }, error = function(e){
            print(paste0("Error processing ", res_name, ": ", e$message))
        })
    }
}

# View(marker_table(result))
# View(result)
# plot and csv
plot_and_save_results <- function(result, folder_path, primary_group, level_name) {
    # result = results_list$group_Order
    # folder_path = '/share/nas3/wanghj/project/zx-20240918-807_16sits_12bee/616s/ann/5.asv_diff_stat/lefse/group'
    # primary_group = group
    # level_name = 'Order'
    # result = results_all[1]
    # primary_group = group[1]
    # level_name = ''

    target_path <- file.path(folder_path, level_name)
    if (!dir.exists(target_path)) {
        dir.create(target_path, recursive = TRUE)
    }
    filename <- function(name, ext) {
        file_name <- paste0(primary_group, if (level_name != "") paste0("_", level_name), if (name != "") paste0("_", name), ext)
        file.path(target_path, file_name)
    }

    write.csv(marker_table(result), filename("", ".csv"), row.names = FALSE)
    print(filename("", ".png"))

    # if marker_table is more than 20, only show 20
    if (nrow(marker_table(result)) > 20) {
        marker_res <- head(marker_table(result)$feature[order(-marker_table(result)$ef_lda)], 20)
    } else {
        marker_res <- marker_table(result)$feature
    }
    
    p_abd <- plot_abundance(result, group = primary_group, markers = marker_res)
    ggsave(filename("abundance_plot", ".png"), p_abd, width = 10, height = 6, dpi = 300)
    ggsave(filename("abundance_plot", ".pdf"), p_abd, width = 10, height = 6)

    p_bar <- plot_ef_bar(result, markers = marker_res)
    ggsave(filename("ef_bar_plot", ".png"), p_bar, width = 10, height = 6, dpi = 300)
    ggsave(filename("ef_bar_plot", ".pdf"), p_bar, width = 10, height = 6)

    p_dot <- plot_ef_dot(result, markers = marker_res)
    ggsave(filename("ef_dot_plot", ".png"), p_dot, width = 10, height = 6, dpi = 300)
    ggsave(filename("ef_dot_plot", ".pdf"), p_dot, width = 10, height = 6)

    num_groups <- min(length(unique(result@marker_table$enrich_group)), 7)
    if (nrow(marker_table(result)) > 100) {
        cladogram_markers <- marker_table(result)[order(-marker_table(result)$ef_lda), ][1:100, ]

        new_result <- microbiomeMarker(
            otu_table = otu_table(result),
            tax_table = tax_table(result),
            sam_data = sample_data(result),
            marker_table = cladogram_markers,
            norm_method = result@norm_method,
            diff_method = result@diff_method
        )
    } else {
        new_result <- result
    }

    cladogram_plot <- plot_cladogram(new_result, only_marker = TRUE, color = colors[1:num_groups]) +
        theme(
            legend.position = "bottom",
            legend.text = element_text(size = 6),
            legend.key.size = unit(0.5, 'cm'),
            plot.title = element_text(hjust = 0.5, face = "bold"),
            axis.text = element_text(size = 8),
            legend.margin = margin(t = 10, b = 10)
        )

    ggsave(filename("cladogram_plot", ".png"), cladogram_plot, width = 14, height = 10, dpi = 300)
    ggsave(filename("cladogram_plot", ".pdf"), cladogram_plot, width = 14, height = 10)
}


#####################################################################
# step 4 : plot

print (length(results_list))

if (length(results_all) == 2) {
    plot_and_save_results(results_all[[1]], file.path(args$output, group[1]), group[1], "")
    plot_and_save_results(results_all[[2]], file.path(args$output, group[2]), group[2], "")
} else {
    plot_and_save_results(results_all[[1]], file.path(args$output, group[1]), group[1], "")
}

plot_and_save_results_nested(results_list, args$output)
























# otuqza_file <- system.file(
#     "extdata", "table.qza",
#     package = "microbiomeMarker"
# )
# taxaqza_file <- system.file(
#     "extdata", "taxonomy.qza",
#     package = "microbiomeMarker"
# )
# sample_file <- system.file(
#     "extdata", "sample-metadata.tsv",
#     package = "microbiomeMarker"
# )

# pss <- import_qiime2(
#     otu_qza = otuqza_file, taxa_qza = taxaqza_file,
#     sam_tab = sample_file
# )
# View(otu_table(pss))
# View(tax_table(pss))
# View(sample_data(pss))
# aaa = run_lefse(ps, group = "subject", norm = "CPM", wilcoxon_cutoff = 0.05,kw_cutoff = 0.05, multigrp_strat = TRUE, lda_cutoff = 2)

# plot_cladogram(aaa, color = c("darkgreen", "red"))


# } else if (length(group) == 3) {
    # print(paste0("groupnum : ", 3))
    # group_counts <- sapply(group, function(g) length(unique(sample_data(ps)[[g]])))
    
    # primary_group_var <- group[1]
    # secondary_group_var <- group[2]
    # tertiary_group_var <- group[3]
    
    # print(paste0("primary_group_var : ", primary_group_var, ", group_counts : ", group_counts[1]))
    # print(paste0("secondary_group_var : ", secondary_group_var, ", group_counts : ", group_counts[2]))
    # print(paste0("tertiary_group_var : ", tertiary_group_var, ", group_counts : ", group_counts[3]))
    
    # for (se in unique(sample_data(ps)[[secondary_group_var]])) {
    #     ps_sub <- subset_samples(ps, get(secondary_group_var) == se)
    #     for (te in unique(sample_data(ps_sub)[[tertiary_group_var]])) {
    #         ps_sub2 <- subset_samples(ps_sub, get(tertiary_group_var) == te)
        
    #         for (i in 2:length(levels)) {
    #             for (attempt_count in 1:7) {
    #                 tryCatch({
    #                     result <- process_single_taxonomic_rank(ps_sub2, primary_group_var, levels[i], args, te)
    #                     results_list[[paste(primary_group_var, se, te, levels[i], sep = "_")]] <- result
    #                     print(paste0("successful with ", levels[i]))
    #                     break # break out of the for loop
    #                 }, error = function(e) {
    #                     cat("Attempt", attempt_count, "for taxonomic level", levels[i], "in level", te, "failed with error:", e$message, "\n")
    #                 })
    #                 if (attempt_count == 7) {
    #                     cat("Skipping taxonomic level", levels[i], "in level", te, "after 7 attempts.\n")
    #                 }
    #             }
    #         }
    #     } 
    # }
