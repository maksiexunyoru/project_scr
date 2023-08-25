mv raw.vcf.gz raw.vcf.bak.gz
perl /share/work/wangq/script/vcf/vcf_sample_ploidy_1to2.pl -vcf raw.vcf.bak.gz -o raw.vcf.gz
