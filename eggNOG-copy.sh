if [ -f "./env.sh" ]; then
 source ./env.sh
else
 echo "env.sh file not in current directory, please check" 
 exit
fi


#####################################################

mkdir 12.eggNOG
cd 12.eggNOG

#使用帮助：https://github.com/eggnogdb/eggnog-mapper/wiki/

#最新数据库下载整理方法：https://www.omicsclass.com/article/1515

ln -s ../10.PASA_update/pep.fa pep.fa
ln -s ../10.PASA_update/genome.final.gff3 genome.final.gff3

#获得基因最长的蛋白序列作为基因的代表序列，用于功能注释
perl $scriptsdir/get_gene_longest_fa.pl pep.fa genome.final.gff3 gene.pep.fa



# 第一步：使用eggNOG提供的 emapper 流程进行注释

eggnogdb=$database/eggNOG/latest/  #设置数据库所在路径

#查看 物种分类：emapper.py --list_taxa  ：在线网站：http://eggnog-mapper.embl.de/
#emapper.py -i gene.fa --itype proteins -o gene -m diamond \
#  --cpu 10 --seed_ortholog_evalue 1e-5 --override --tax_scope Viridiplantae \
#  --dmnd_db $eggnogdb/eggnog_proteins.dmnd --data_dir $eggnogdb

emapper.py -i gene.pep.fa --itype proteins -o eggnog -m diamond \
  --cpu 10 --seed_ortholog_evalue 1e-5 --override  --tax_scope Viridiplantae \
  --dmnd_db $eggnogdb/eggnog_proteins.dmnd --data_dir $eggnogdb

# 第二步：注释结果统计

Rscript  $scriptsdir/eggNOG/eggnog_stat.r  --emapper_anno eggnog.emapper.annotations -f gene.pep.fa -e "Human Diseases" "Drug Development"





