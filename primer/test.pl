#!/usr/bin/perl

use strict;
use warnings;

my $vcf_file = "/share/nas5/wanghj/person/QTL/snp/differences.vcf";

# 读取 VCF 文件
open(my $vcf_fh, "<", $vcf_file) or die "Cannot open VCF file: $!";

while (my $line = <$vcf_fh>) {
    chomp $line;

    # 跳过注释行
    if ($line =~ /^#/) {
        print "$line\n";
        next;
    }

    my @fields = split(/\t/, $line);

    # 提取样本信息
    my $format = $fields[8];
    my $sample1_data = $fields[9];
    my $sample2_data = $fields[10];

    # 获取基因型所在的格式索引
    my @format_fields = split(/:/, $format);
    my ($gt_index) = grep { $format_fields[$_] eq 'GT' } 0..$#format_fields;

    # 提取样本基因型
    my @sample1_fields = split(/:/, $sample1_data);
    my @sample2_fields = split(/:/, $sample2_data);
    my $sample1_gt = $sample1_fields[$gt_index];
    my $sample2_gt = $sample2_fields[$gt_index];

    # 比较基因型
    my $comparison_result = $sample1_gt eq $sample2_gt ? "SAME" : "DIFFERENT";

    # 输出比较结果
    print join("\t", @fields, $comparison_result), "\n";
}

close($vcf_fh);
