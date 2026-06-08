library(argparse)
library(clusterProfiler)

parser <- ArgumentParser(description = "KEGG enrichment analysis")
parser$add_argument("DE_results", type = "character", help = "Differential expression results file")
parser$add_argument("KO2id", type = "character", help = "KEGG ID file")
parser$add_argument("key", type = "character", help = "Differential group identifier")
parser$add_argument("Pvalue", type = "numeric", help = "P-value cutoff for enrichment")
parser$add_argument("Qvalue", type = "numeric", help = "Q-value cutoff for enrichment")

args <- parser$parse_args()
KO2name <- '/share/work/wanghj/project_scr/enrich/Enrich/PathwayHtext.txt'

DE_result <- args$DE_results
KO2id <- args$KO2id
pvalue <- args$Pvalue
qvalue <- args$Qvalue
file_prefix <- args$key

kegg_anno <- read.delim(KO2id, colClasses = 'character', header = FALSE, stringsAsFactors = FALSE)
names(kegg_anno) <- c('gene_id', 'pathway')
kegg_class <- read.delim(KO2name, colClasses = 'character', header = FALSE, stringsAsFactors = FALSE)
names(kegg_class) <- c('class_A', 'class_B', 'pathway', 'pathway_description')
diff_gene <- read.delim(DE_result, header = FALSE, stringsAsFactors = FALSE)
gene_select <- diff_gene$V1
subset_ko <- merge(diff_gene, kegg_anno, by.x = "V1", by.y = "gene_id")

if (nrow(subset_ko) > 0) {
  kegg_rich <- enricher(gene = gene_select,
                        TERM2GENE = kegg_anno[,c('pathway', 'gene_id')],
                        TERM2NAME = kegg_class[,c('pathway', 'pathway_description')],
                        pvalueCutoff = pvalue,
                        qvalueCutoff = qvalue)
  
  write.table(as.data.frame(kegg_rich), file = paste(file_prefix, '.ko_enrich.xls', sep = ''), sep="\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
} else {
  cat(paste(file_prefix, ' no ko annotation', sep = ''), "\n")
}
