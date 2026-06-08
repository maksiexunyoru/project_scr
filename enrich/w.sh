perl /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/DEG_Annotation.pl \
    -DEG /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/gene.xls \
    -id /share/nas1/wanghj/project/15arairal_test/ann/4.Unigene_Anno/Result \
    -od /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/Anno_enrichment \
    -key all








perl /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/KeggGo_enrich_map_web.pl \
    -d /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/gene.xls \
    -k all \
    -i /share/nas1/wanghj/project/15arairal_test/ann/4.Unigene_Anno/Result \
    -o /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/Anno_enrichment \
    -map /share/work/database/blastdb/db_file.cfg




perl /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/kegg_enrichment_plot.pl \
    -enrich_file /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/Anno_enrichment/pathway/kegg_enrichment/all.KEGG.enrich.stat.xls \
    -od /share/nas1/wanghj/project/15arairal_test/ann/7.DEG_Analysis/test/Anno_enrichment/pathway/kegg_enrichment \
    -key all




perl /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/draw_KEGG_histogram.pl \
    --ipf /share/nas1/wanghj/project/15arairal_test/ann/7.DEG_Analysis/test/Anno_enrichment/pathway/kegg_enrichment/all.KEGG.xls \
    --opd /share/nas1/wanghj/project/15arairal_test/ann/7.DEG_Analysis/test/Anno_enrichment/pathway/kegg_enrichment/ \
    --prf all.KEGG















perl /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/draw_GO_DAG_map.pl \
    -All_GO /share/nas1/wanghj/project/15arairal_test/ann/4.Unigene_Anno/Result/unigene.fa.GO.list.txt \
    -DEG_list /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/gene.xls \
    -od /share/nas1/wanghj/project/15arairal_test/ann/7.DEG_Analysis/test/Anno_enrichment/go_enrichment/ \
    -key all


perl /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/Modify_topgo.pl \
    -indir /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/Anno_enrichment/go_enrichment \
    -link /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/GO/GO.name


Rscript /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/draw_go_enrichment.r  \
    /share/nas1/wanghj/project/15arairal_test/ann/7.DEG_Analysis/test/Anno_enrichment/go_enrichment/ \
    all




perl /share/work/wangq/piplines/bin/euka_no_ref_trans/deg_analysis/bin/KeggGo_enrich_map_web.pl \
    -d /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/gene.xls \
    -k all \
    -i /share/nas1/wanghj/project/15arairal_test/ann/4.Unigene_Anno/Result \
    -o /share/nas1/wanghj/project/zx-20231124-29_ntr_15arairal/ann/7.DEG_Analysis/test/Anno_enrichment \
    -map /share/work/database/blastdb/db_file.cfg





Rscript /home/wanghj/project_scr/enrich/enrichment/draw_go_enrichment.r  \
    /share/work/wanghj/project_scr/enrich/test_enrich/Anno_enrichment/go_enrichment \
    demo