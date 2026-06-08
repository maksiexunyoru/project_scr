args=commandArgs(TRUE)
if (length(args) < 1){
    print ("usage: all <DE_results> <GO2id> <GO2name> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: kegg <DE_results> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: go <DE_results> <GO2id> <GO2name> <DiffGroup> <Pvalue> <Qvalue>")
    q()
}

if (args[1] == '-h'){
    print ("usage: all <DE_results> <GO2id> <GO2name> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: kegg <DE_results> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: go <DE_results> <GO2id> <GO2name> <DiffGroup> <Pvalue> <Qvalue>")
    q()
}
if (args[1] == '-help'){
    print ("usage: all <DE_results> <GO2id> <GO2name> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: kegg <DE_results> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: go <DE_results> <GO2id> <GO2name> <DiffGroup> <Pvalue> <Qvalue>")
    q()
}
if (args[1] == '--h'){
    print ("usage: all <DE_results> <GO2id> <GO2name> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: kegg <DE_results> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: go <DE_results> <GO2id> <GO2name> <DiffGroup> <Pvalue> <Qvalue>")
    q()
}
if (args[1] == '--help'){
    print ("usage: all <DE_results> <GO2id> <GO2name> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: kegg <DE_results> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
    print ("usage: go <DE_results> <GO2id> <GO2name> <DiffGroup> <Pvalue> <Qvalue>")
    q()
}

go_enrich <- function(subset, TERM2GENE_file, TERM2NAME_file, file_prefix, pvalue, qvalue){
    go_anno <- read.delim(TERM2GENE_file, colClasses = 'character', header = FALSE, stringsAsFactors = FALSE)
    names(go_anno) <- c('gene_id', 'go_id')
    go_class <- read.delim(TERM2NAME_file, colClasses = 'character', header = FALSE, stringsAsFactors = FALSE)
    names(go_class) <- c('go_id', 'go_description', 'go_class')
    diff_gene <- read.delim(subset, header = FALSE, stringsAsFactors = FALSE)
    gene_select <- diff_gene$V1
    subset_go <- merge(diff_gene, go_anno, by.x = "V1", by.y = "gene_id")
    if ((nrow(subset_go)) > 0){
	go_rich_1 <- enricher(gene = gene_select,
            TERM2GENE = go_anno[,c('go_id', 'gene_id')],
	    TERM2NAME = go_class[,c('go_id', 'go_description')],
	    pvalueCutoff = 1,
	    qvalueCutoff = 1)
        go_rich <- enricher(gene = gene_select,
            TERM2GENE = go_anno[,c('go_id', 'gene_id')],
            TERM2NAME = go_class[,c('go_id', 'go_description')],
            pvalueCutoff = pvalue,
            qvalueCutoff = qvalue)
        go_rich_1_rs <- as.data.frame(go_rich_1)
#    write.table(go_rich_1, 'go_tmp.txt', sep = '\t', row.names = FALSE, quote = FALSE)
#    tmp <- read.delim('go_tmp.txt')
#    tmp <- merge(tmp, go_class[c('ID', 'Ontology')], by = 'ID')
#    tmp <- tmp[c(10, 1:9)]
#    tmp <- tmp[order(tmp$qvalue), ]
#    write.table(tmp, 'go_rich_1.significant.txt', sep = '\t', row.names = FALSE, quote = FALSE)
        write.table(go_rich_1_rs, paste(file_prefix, '.go_enrich.xls', sep=""), sep = '\t', row.names = FALSE, quote = FALSE)
        #barplot
        bar_plot <- barplot(go_rich, drop=TRUE, color = "p.adjust", showCategory=20)
        name <- paste(file_prefix, ".go_barplot.pdf", sep="")
        pdf(name, width=12, height=10)
        print(bar_plot)
        name <- paste(file_prefix, ".go_barplot.png", sep="")
        png(name,width=12*600,height=10*600, res=600)
        print(bar_plot)
        #dotplot
        dot_plot <- dotplot(go_rich, color = "p.adjust", showCategory=20)
        name <- paste(file_prefix, ".go_dotplot.pdf", sep="")
        pdf(name, width=12, height=12)
        print(dot_plot)
        name <- paste(file_prefix, ".go_dotplot.png", sep="")
        png(name,width=12*600,height=12*600, res=600)
        print(dot_plot)
    }else{
        warn <- paste(file_prefix, ' no go annotation', sep = '')
        print (warn)
    }
}

kegg_enrich <- function(subset, TERM2GENE_file, TERM2NAME_file, file_prefix, pvalue, qvalue){
    kegg_anno <- read.delim(TERM2GENE_file, colClasses = 'character', header = FALSE, stringsAsFactors = FALSE)
    names(kegg_anno) <- c('gene_id', 'pathway')
    kegg_class <- read.delim(TERM2NAME_file, colClasses = 'character', header = FALSE, stringsAsFactors = FALSE)
    names(kegg_class) <- c('class_A', 'class_B', 'pathway', 'pathway_description')
    diff_gene <- read.delim(subset, header = FALSE, stringsAsFactors = FALSE)
    gene_select <- diff_gene$V1
    subset_ko <- merge(diff_gene, kegg_anno, by.x = "V1", by.y = "gene_id")
    if ((nrow(subset_ko)) > 0){
	kegg_rich_1 <- enricher(gene = gene_select,
	    TERM2GENE = kegg_anno[,c('pathway', 'gene_id')],
	    TERM2NAME = kegg_class[,c('pathway', 'pathway_description')],
	    pvalueCutoff = 1,
	    qvalueCutoff = 1)
        kegg_rich <- enricher(gene = gene_select,
            TERM2GENE = kegg_anno[,c('pathway', 'gene_id')],
            TERM2NAME = kegg_class[,c('pathway', 'pathway_description')],
            pvalueCutoff = pvalue,
            qvalueCutoff = qvalue)
        kegg_rich_1_rs <- as.data.frame(kegg_rich_1)
        write.table(kegg_rich_1_rs, file = paste(file_prefix, '.ko_enrich.xls', sep = ''), sep="\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
        #barplot
        bar_plot <- barplot(kegg_rich, drop=TRUE, color = "p.adjust", showCategory=20)
        name <- paste(file_prefix, ".ko_barplot.pdf", sep="")
        pdf(name, width=12, height=9)
        print(bar_plot)
        name <- paste(file_prefix, ".ko_barplot.png", sep="")
        png(name,width=12*600,height=9*600, res=600)
        print(bar_plot)
        #dotplot
        dot_plot <- dotplot(kegg_rich, color = "p.adjust", showCategory=20)
        name <- paste(file_prefix, ".ko_dotplot.pdf", sep="")
        pdf(name,width=12,height=9)
        print(dot_plot)
        name <- paste(file_prefix, ".ko_dotplot.png", sep="")
        png(name,width=12*600,height=9*600, res=600)
        print(dot_plot)
    }else{
        warn <- paste(file_prefix, ' no ko annotation', sep = '')
        print (warn)
    }
}

if (args[1] == 'all'){
    if (length(args) != 9) {
        print ("usage: all <DE_results> <GO2id> <GO2name> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
        q()
    }else{
        run_type <- as.character(args[1])
        DE_result <- args[2]
        GO2id <- args[3]
        GO2name <- args[4]
        KO2id <- args[5]
        KO2name <- args[6]
        prefix <- as.character(args[7])
        pvalue <- as.double(args[8])
        qvalue <- as.double(args[9])
        library(clusterProfiler)
        go_enrich(DE_result,GO2id,GO2name,prefix,pvalue,qvalue)
        kegg_enrich(DE_result,KO2id,KO2name,prefix,pvalue,qvalue)
    }
}else{
    if (args[1] == 'kegg'){
        if (length(args) != 7) {
            print ("usage: kegg <DE_results> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
            q()
        }else{
            run_type <- as.character(args[1])
            DE_result <- args[2]
            KO2id <- args[3]
            KO2name <- args[4]
            prefix <- as.character(args[5])
            pvalue <- as.double(args[6])
            qvalue <- as.double(args[7])
            library(clusterProfiler)
            kegg_enrich(DE_result,KO2id,KO2name,prefix,pvalue,qvalue)
        }
    }else{
        if (args[1] == 'go'){
            if (length(args) != 7) {
                print ("usage: go <DE_results> <GO2id> <GO2name> <DiffGroup> <Pvalue> <Qvalue>")
                q()
            }else{
                run_type <- as.character(args[1])
                DE_result <- args[2]
                GO2id <- args[3]
                GO2name <- args[4]
                prefix <- as.character(args[5])
                pvalue <- as.double(args[6])
                qvalue <- as.double(args[7])
                library(clusterProfiler)
                go_enrich(DE_result,GO2id,GO2name,prefix,pvalue,qvalue)
            }
        }else{
            print ("usage: all <DE_results> <GO2id> <GO2name> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
            print ("usage: kegg <DE_results> <KO2id> <KO2name> <DiffGroup> <Pvalue> <Qvalue>")
            print ("usage: go <DE_results> <GO2id> <GO2name> <DiffGroup> <Pvalue> <Qvalue>")
        }
    }
}
