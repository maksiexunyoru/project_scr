workdir=/share/nas1/wanghj/person/cancer/ann/TCGA-LUAD_designation_gene
scriptdir=/share/nas5/wanghj/project_scr/tcga

grep -wFf $workdir/gene.txt TCGA-LUAD_gene_expression_TPM.tsv > $workdir/filtered_gene_expression.tsv




# According to the barcode column of metadata, the expression data of the samples included in the analysis were extracted into a new file
Rscript $scriptdir/merge_tsv_files.r \
    -i /share/nas1/wanghj/person/cancer/ann/ann2/metadata.tsv ./hclust/hclusters.tsv ./immu/estimate_score.tsv \
    -p metadata.group  \
    -o $workdir \
    -b barcode

# and survival time
Rscript $scriptdir/merge_tsv_files.r \
    -i /share/nas1/wanghj/person/cancer/ann/ann2/survival_time.tsv $workdir/metadata.group.tsv \
    -p metadata_survival_time \
    -o $workdir \
    -b barcode 