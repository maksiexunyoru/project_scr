perl KEGG_histogram.pl -ipf unigene.fa.Kegg.pathway -opd ann/out.txt -map pathway_classnew.txt
perl KEGG_histogram.2.pl -ipf ann/out.txt -opd ann/out2.txt
##去除Human Diseases
grep -v "^Human Diseases" ann/out2.txt |awk -F "\t" '$3 > 500 {print $0}' >ann/out3.txt

Rscript ~/project_scr/bin/KEGG.GO/KEGG.sort/kegg.bar.R -i ann/out3.txt -o ann/ -n jutai
##分组排序
Rscript kegg.bar.sort.R -i ann/out3.txt -o /share/nas1/renzx/project/zx-20210728-76_noref_6jutai/Kegg -n jutaisort
