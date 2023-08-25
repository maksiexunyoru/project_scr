### ARGS: [enrichment result] [output dir] [title]

# ==========================================================
# the input enrichment result like :
#' term','ontology','items_num','pvalue'
#
# ==========================================================
library(ggplot2)
library(reshape2)
library(stringr)
args <- commandArgs(TRUE)
input <- args[1]
title <- args[2]


setwd(input)


#------------------------------------------------------------
trim_string <- function(str, num) {
    strTrim <- str
    if (nchar(str) > num) {
        strTrim <- paste(substr(str, 1, num), "...", sep = "")
    }
    strTrim
}
change_name <- function(old_name) {
    change_nu <- length(old_name)
    tmp0 <- c(rep = 0, times = change_nu)
    j <- 30
    for (i in 1:change_nu) {
        tmp <- trim_string(as.character(old_name[i]), j)
        if (tmp %in% tmp0) {
            j <- j + 1
        }
        tmp0[i] <- trim_string(as.character(old_name[i]), j)
    }
    tmp0
}

plotGoEnrich <- function(data, term.col = 3, ontology.col = 1, items_num.col = 10, pvalue = 6, legend.size = 12, line.size = 0.8, point.size = 2,
                         items_num_size = 3,
                         axis.size = 9,
                         lab.size = 14,
                         p_threhold = NULL, y.lab = "GO term",
                         x.lab = paste("-log10(", "qvalue", ")", sep = ""),
                         title.lab = "The Most enriched GO Terms",
                         toplines = 20) {
    df <- data.frame(term = data[, term.col], ontology = data[, ontology.col], items_num = data[, items_num.col], pvalue = data[, pvalue])
    # order data
    df[, 4] <- as.double(df[, 4])
    df <- df[order(df[, 4]), ]
    if (!is.null(toplines)) {
        df <- head(df, toplines)
    } else {
        if (!is.null(p_threhold)) {
            df <- subset(df, pvalue < p_threhold)
        } else {
            df <- head(df, 20)
        }
    }




    class_ontology <- unique(df$ontology)

    df_classed <- data.frame()

    for (i in class_ontology) {
        tmp <- subset(df, df$ontology == i)
        df_classed <- rbind(df_classed, tmp)
    }

    colnames(df_classed) <- c("term", "ontology", "items_num", "pvalue")
    # head(df_classed)
    # df_classed$term<-change_name(df_classed$term)
    # keep the order of  occurrence in the data
    df_classed$term <- factor(df_classed$term, levels = rev(df_classed$term))
    df_classed$ontology <- factor(df_classed$ontology, levels = rev(c("Molecular Function", "Cellular Component", "Biological Process")), ordered = T)
    # df_classed$ontology <- factor(df_classed$ontology, levels = df_classed$term)
    # class_ontology<-factor(class_ontology,levels=rev(class_ontology))

    #-----------------------------------------------------------------
    # plot
    #-----------------------------------------------------------------
    # mian plot
    # write.table(df_classed,file='go_out.txt',sep='\t',quote=F,row.names=F)
    # rownames(df_classed)<-seq(from=1,to=nrow(df_classed))

    # df_classed[df_classed$pvalue==0,4]<-as.double(1e-100)

    if (!is.numeric(df_classed$items_num)) {
        a <- strsplit(as.character(df_classed$items_num), "/", fixed = TRUE)
        df_classed$items_num <- as.integer(sapply(a, "[", 1))
    }

    # write.table(df_classed, file = paste("GO_most_enrich.xls",sep=""), append = FALSE, quote = F, sep = "\t",  row.names = F,col.names = TRUE)
    # cat(df_classed)
    p <- ggplot(data = df_classed, aes(x = term, y = -log10(pvalue), fill = ontology)) +
        geom_bar(stat = "identity") +
        scale_x_discrete(labels = function(x) str_wrap(x, width = 40)) +
        coord_flip() +
        xlab(y.lab) +
        ylab(x.lab) +
        labs(title = title.lab) +
        guides(col = guide_legend(reverse = TRUE)) +
        scale_fill_brewer(palette = "Set2", guide = guide_legend(title = NULL)) +
        geom_text(aes(label = items_num), color = "black", size = items_num_size, hjust = 1)

    p <- p + theme(title = element_text(face = "bold", size = lab.size), axis.text = element_text(face = "bold", size = axis.size))
    p <- p + theme(legend.title = element_text(face = "bold", size = legend.size), legend.text = element_text(size = legend.size))
    p
}

BP <- read.table(paste(input, title, ".GO.Biological.stat", sep = ""), header = T, sep = "\t", fill = TRUE, comment.char = "@", check.names = F)
CC <- read.table(paste(input, title, ".GO.Cellular.stat", sep = ""), header = T, sep = "\t", fill = TRUE, comment.char = "@", check.names = F)
MF <- read.table(paste(input, title, ".GO.Molecular.stat", sep = ""), header = T, sep = "\t", fill = TRUE, comment.char = "@", check.names = F)



df <- rbind(BP, CC, MF)
# head(df)
write.table(df[order(df[, 7]), ], file = paste(args[2], "_GO_enrich.xls", sep = ""), append = FALSE, quote = F, sep = "\t", row.names = F, col.names = TRUE)


p <- plotGoEnrich(df, term.col = 3, ontology.col = 2, items_num.col = 4, pvalue = 7)

ggsave(filename = paste(title, ".enrich_bar_graph.pdf", sep = ""), plot = p, height = 6, width = 10)
ggsave(filename = paste(title, ".enrich_bar_graph.png", sep = ""), type = "cairo-png", plot = p, height = 6, width = 10, dpi = 300)


# file.remove(paste(args[2],c(".GO.Biological.stat",".GO.Biological.xls",".GO.Cellular.stat",".GO.Cellular.xls",".GO.Molecular.stat",".GO.Molecular.xls"),sep=""))
