#下载镜像
#docker pull omicsclass/r-server:latest
#运行镜像
#docker run --rm -v D:\TCGA_immu:/work -d -w /work   --privileged -p 8787:8787 omicsclass/r-server:latest


#设置工作路径
#workdir=/share/nas1/huangls/test/TCGA_immu
workdir=/share/nas5/wanghj/person/cancer/ann/ann_2
scriptdir=/share/nas5/wanghj/project_scr/tcga

########################################################################
#数据下载
#########################################################################
cd $workdir #回到工作路径
mkdir 01.TCGA_download
cd 01.TCGA_download

Rscript $scriptdir/tcga_gene_exp_download.r -p TCGA-LUAD 

#样本信息与临床信息合并
Rscript $scriptdir/merge_tsv_files.r -i TCGA-LUAD_sample_info.tsv TCGA-LUAD_clinical_index.tsv \
  -b patient bcr_patient_barcode -p meta

########################################################################
#样本筛选 实验设计metadata文件准备
#########################################################################
cd $workdir
mkdir 02.sample_select
cd 02.sample_select

#根据自己分析数据需要，结合临床信息与样本信息挑选合适的样本，制作metadata.tsv文件.

#根据metadata的barcode列提取纳入分析的样本表达量数据到新的文件
Rscript  $scriptdir/subset_column.r -i ../01.TCGA_download/TCGA-LUAD_gene_expression_TPM.tsv \
 -m $workdir/metadata.tsv -c barcode  -p TCGA-LUAD_gene_expression_TPM 

########################################################################
#免疫侵润分析
#########################################################################
cd $workdir
mkdir 03.TIME
cd 03.TIME


/share/work/biosoft/R/R-v3.2.3_rpy2/bin/Rscript $scriptdir/immune_infiltrates_rnaseq.r     -t stad   \
   -i ../02.sample_select/TCGA-LUAD_gene_expression_TPM.tsv  \
   -o immu
#ssGSEA 分析
Rscript $scriptdir/ssGSEA.r -i ../02.sample_select/TCGA-LUAD_gene_expression_TPM.tsv \
    -g $scriptdir/immune_gene_set/geneset28.Bindea.tsv -o immu -p ssgsea.res


#绘制免疫侵润柱状图
Rscript $scriptdir/immune_bar_plot.r -i immu/cibersort.res.tsv -n cibersort.bar1 \
    -o immu --ylab fraction --height 5    --no.xaxis
Rscript $scriptdir/immune_bar_plot.r -i immu/xcell.res.tsv -n xcell.bar1 \
    -o immu --ylab fraction --height 5    --no.xaxis
#按照分组进行排序    
Rscript $scriptdir/immune_bar_plot.r -i immu/cibersort.res.tsv -n cibersort.bar.g \
    -m ../metadata.tsv -g gender -o immu --ylab fraction  --no.xaxis


########################################################################
#免疫亚型分析
#########################################################################

####hcluster  层次聚类 

#第一次运行不指定K，通过nbclust 结果选择合适的K （亚型）
Rscript $scriptdir/hclust_analysis.r -i immu/ssgsea.res.tsv  -o hclust  -M 20 --distance "euclidean"  
#再次运行指定最佳K
Rscript $scriptdir/hclust_analysis.r -i immu/ssgsea.res.tsv  -o hclust   --distance "euclidean" -k 2 


#聚类的分组结果与metadata 文件合并，注意合并的关键列为：barcode

Rscript $scriptdir/merge_tsv_files.r -i $workdir/metadata.tsv hclust/hclusters.tsv \
  immu/estimate_score.tsv -p metadata.group  --by barcode

#降维验证分组
#####t-SNE
Rscript $scriptdir/tsne_analysis.r -i immu/ssgsea.res.tsv -m metadata.group.tsv \
  -o tsne -g subtype.hclust -p 6 -n tsne

#热图展示不同免疫亚型免疫侵润结果
Rscript  $scriptdir/heatmap_group_plot.r  -i immu/ssgsea.res.tsv -m metadata.group.tsv   \
  -g subtype.hclust vital_status StromalScore  ImmuneScore   ESTIMATEScore    \
  -p  ssgsea.heatmap -o immu -H 12 --cluster_rows --show_rownames


########################################################################
#免疫亚型比较分析
#########################################################################

#免疫侵润差异比较检验
Rscript $scriptdir/immune_compare_stat.r -i immu/ssgsea.res.tsv \
  -m metadata.group.tsv -g subtype.hclust \
  --celltype "B cells"  "T cells" -o immu -n ssgse

#box图展示

Rscript $scriptdir/immune_box_plot.r -i immu/ssgsea.res.tsv   \
  -m metadata.group.tsv -g subtype.hclust  -y NES  \
  -G boxplot  -o immu -n ssgse 

#splitviolin图展示
Rscript $scriptdir/immune_box_plot.r -i immu/ssgsea.res.tsv   \
  -m metadata.group.tsv -g subtype.hclust  -y NES  \
  -G splitviolin  -o immu -n ssgse

########################################################################
#差异比较分析
#########################################################################

cd $workdir
mkdir 04.deg
cd 04.deg



#免疫亚型之间差异表达, S1 为免疫侵润高组 edgeR
Rscript $scriptdir/edger_analysis.r  -i ../01.TCGA_download/TCGA-LUAD_gene_expression_Counts.tsv \
   --fdr 0.05 --fc 2   -m ../03.TIME/metadata.group.tsv -t subtype.hclust\
   --case S1 --control  S2 -p S1_vs_S2.edger
#免疫亚型之间差异表达, S1 为免疫侵润高组 DESeq2
Rscript $scriptdir/deseq_analysis.r  -i ../01.TCGA_download/TCGA-LUAD_gene_expression_Counts.tsv \
   --fdr 0.01 --fc 2   -m ../03.TIME/metadata.group.tsv -t subtype.hclust\
   --case S1 --control  S2 -p S1_vs_S2.deseq

#差异表达基因热图
Rscript $scriptdir/deg_heatmap.r -i ../02.sample_select/TCGA-LUAD_gene_expression_TPM.tsv \
  -l S1_vs_S2.edger.DEG.final.tsv -m ../03.TIME/metadata.group.tsv \
  -t subtype.hclust  --case S1 --control  S2  -p S1_vs_S2.deg_gene_heatmap --log2  --cluster_rows 
##################################################
#差异表达基因功能富集分析
##################################################
cd $workdir
mkdir 05.enrich
cd 05.enrich

#GO,KEGG 富集分析

Rscript $scriptdir/enrichGO_pip.r --gene.list $workdir/04.deg/S1_vs_S2.edger.DEG.final.tsv \
  -o GO -n S1_vs_S2 --pvalueCutoff 0.05 --ann.db org.Hs.eg.db --width 12 --showCategory 20\
    --idtype SYMBOL

Rscript $scriptdir/enrichKEGG_pip.r --gene.list $workdir/04.deg/S1_vs_S2.edger.DEG.final.tsv \
  -o KEGG -n S1_vs_S2 --pvalueCutoff 0.01 --ann.db org.Hs.eg.db --organism hsa \
  --idtype SYMBOL

#GSEA分析只有数据
#更多GSEA功能富集数据下载：http://software.broadinstitute.org/gsea/downloads.jsp#msigdb
wget -c https://data.broadinstitute.org/gsea-msigdb/msigdb/release/7.4/c2.cp.kegg.v7.4.symbols.gmt


Rscript $scriptdir/enrichGSEA_pip.r   --all.deg.file $workdir/04.deg/S1_vs_S2.edger.all.tsv \
  --gmtfile  c2.cp.kegg.v7.4.symbols.gmt -o GSEA -n S1_vs_S2_KEGG -p 0.05 -W 8




#################################
#蛋白互作网络分析 STRING
#######################################
cd $workdir
mkdir 06.ppi_network
cd 06.ppi_network


wget -c https://stringdb-static.org/download/protein.links.v11.0/9606.protein.links.v11.0.txt.gz

Rscript $scriptdir/ppi_network.r -g ../04.deg/S1_vs_S2.edger.DEG.final.tsv -t 900 -p S1_vs_S2

Rscript $scriptdir/ppi_network.r -g test.tsv -p test



##################################################
#筛选预后相关的signature
##################################################
cd $workdir
mkdir 07.survival
cd 07.survival

####1.准备生存数据
#1.1.结合  metadata_group, 与临床数据，生成病人的生存数据：survival_time.tsv
###注意：获取生存信息需要手动完成,一个病人找到对应一个barcode ID


#1.2.合并生存数据与分组信息得到：metadata_survival_time.tsv
Rscript $scriptdir/merge_tsv_files.r -i ../survival_time.tsv ../03.TIME/metadata.group.tsv \
    -b barcode -p metadata_survival_time

####2.单因素批量cox分析筛选预后相关基因

##2.1 差异基因中查找预后相关基因：

#获取差异表达基因的表达量

Rscript $scriptdir/subset_row.r -m ../04.deg/S1_vs_S2.edger.DEG.final.tsv -c ID \
  -i ../02.sample_select/TCGA-LUAD_gene_expression_TPM.tsv -p deg_gene_exp_tpm 

##2.2 差异基因中再筛选免疫基因
Rscript $scriptdir/subset_row.r -m ../immu_gene.tsv -c ID \
  -i deg_gene_exp_tpm.tsv -p immu_deg_gene_exp_tpm 

##2.2 差异免疫基因批量单因素cox分析
#根据barcode 信息合并生存数据与表达数据，并进行cox分析
Rscript $scriptdir/univariate_cox_batch.r -m metadata_survival_time.tsv \
   -g immu_deg_gene_exp_tpm.tsv  -e EVENT -t TIME -p  imm.unicox  --pvalue 0.05  --log2


###3.lasso cox 进一步筛选预后基因（排除共线性），简化模型

Rscript $scriptdir/lasso_cox.r -i imm.unicox.metadata-exp.tsv -e EVENT -t TIME \
  -v CXCR4 GHR GLP2R NPR1 SLIT2 THBS1 PLXNC1 CX3CR1 PDCD1 RORB AKT3 CXCR6 CSF1R FASLG APLNR \
  -o lasso


#再用多因素cox分析筛选一下
Rscript $scriptdir/multi_cox.r -i imm.unicox.metadata-exp.tsv -e EVENT -t TIME \
    -v CXCR4   GLP2R   PLXNC1   PDCD1   RORB CXCR6      CSF1R \
    -o multicox   -p  multicox


############################Nomogram#######################################################
###多因素cox回归分析  纳入其他变量，构建Nomogram

cd $workdir
mkdir 08.Nomogram
cd 08.Nomogram


#合并风险值和meta信息
Rscript $scriptdir/merge_tsv_files.r -i ../03.TIME/metadata.group.tsv ../07.survival/lasso/lasso_cox.Risk_Score.tsv \
   -b barcode ID -p metadata_risk_score  -t inner

#先用单因素cox回归分析，查看哪些临床指标与预后相关
Rscript $scriptdir/univariate_cox.r -i metadata_risk_score.tsv -e EVENT -t TIME \
  -v gender  riskScore age_at_index  primary_diagnosis  ajcc_pathologic_stage \
  -o univariate_cox\
  -p  univariate_cox

#再用多因素cox回归分析，构建模型，以及查看风险值是否可以作为独立的预后指标： 
Rscript $scriptdir/multi_cox.r -i metadata_risk_score.tsv -e EVENT -t TIME \
  -v gender  riskScore age_at_index  primary_diagnosis  ajcc_pathologic_stage  -o multicox\
  -p  multicox
  


#######################################################################
cd $workdir
mkdir 09.other
cd 09.other

#基因表达与免疫相关性分析

#挑选感兴趣基因的表达量
Rscript $scriptdir/subset_row.r -i ../02.sample_select/TCGA-LUAD_gene_expression_TPM.tsv \
   -m gene.list -c ID -p gene_exp
#基因表达与免疫侵润相关性分析
Rscript $scriptdir/exp_immu_cor_plot.r -i ../03.TIME/immu/timer.res.tsv  -e gene_exp.tsv -o timer_cor --log2


