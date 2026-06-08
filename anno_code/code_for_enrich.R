BiocManager::install("org.Mm.eg.db")

library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)

library(ggplot2)

# 示例基因列表
mydata = read.table("/home/wanghj/project_scr/anno_code/id.txt", header = F, sep = "\t")
ensembl_ids <- mydata$V1





go_result <- enrichGO(gene         = ensembl_ids,
                OrgDb        = org.Mm.eg.db,
                keyType      = "ENSEMBL",
                pAdjustMethod= "BH",
                qvalueCutoff = 0.05)



dotplot(go_result)
barplot(go_result)


entrez_ids <- mapIds(org.Mm.eg.db, keys = ensembl_ids, column = "ENTREZID", keytype = "ENSEMBL", multiVals = "first")
gene_entrez_ids <- unname(entrez_ids)
kegg_result <- enrichKEGG(gene = gene_entrez_ids, organism = 'mmu', pvalueCutoff = 0.05)
dotplot(kegg_result)
barplot(kegg_result)






