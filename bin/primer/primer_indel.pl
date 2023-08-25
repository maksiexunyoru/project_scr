#!/usr/bin/perl -w
#use strict;
use Cwd qw(abs_path getcwd);##路径
use Getopt::Long;
use Data::Dumper;#导出
use FindBin qw($Bin $Script);#脚本所在路径；脚本
use File::Basename qw(basename dirname);
use Config::General;

use File::Path qw(make_path remove_tree);
use File::Copy;
use File::Spec;
my $BEGIN_TIME=time();
my $version="1.0";
use PerlIO::gzip;
use Bio::SeqIO;
#use File::Cmp;
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------

my ($vcf,$flank,$fa,$epcrfa,$od,$outprefix,$PRIMER_NUM_RETURN,$PRIMER_OPT_SIZE,$PRIMER_MIN_SIZE,$PRIMER_MAX_SIZE,$PRIMER_PRODUCT_SIZE_RANGE,$PRIMER_MAX_NS_ACCEPTED);

GetOptions(
                "help|?" =>\&USAGE,
				"fa=s"=>\$fa,	#参考基因组
				"vcf=s"=>\$vcf,	#样本基因组indel文件
				"flank=s"=>\$flank,	
				"PRIMER_MIN_SIZE=s"=>\$PRIMER_MIN_SIZE,		#primer最小大小
				"PRIMER_OPT_SIZE=s"=>\$PRIMER_OPT_SIZE,		
				"PRIMER_MAX_SIZE=s"=>\$PRIMER_MAX_SIZE,	#primer最大大小
				"PRIMER_NUM_RETURN=s"=>\$PRIMER_NUM_RETURN,
				"$PRIMER_MAX_NS_ACCEPTED=s"=>\$PRIMER_MAX_NS_ACCEPTED,
				"PRIMER_PRODUCT_SIZE_RANGE=s"=>\$PRIMER_PRODUCT_SIZE_RANGE,	#primer长度
				"epcrfa=s"=>\$epcrfa,
				"od=s"=>\$od,	#输出目录
				"prefix=s"=>\$outprefix,
                ) or &USAGE;
&USAGE unless($fa and $vcf);

sub USAGE {
	my $usage=<<"USAGE";
Program: $0
Version: $version
Contact: huangls 
Discription:

Usage:
  Options:
  -fa	<file>	Input fa file, forced
  -vcf	<file>	Input indel vcf file, forced
  -flank  200	     cut 200   ;   
  -PRIMER_MIN_SIZE 18 Minimum acceptable length of a primer. Must be greater than 0 and less than or equal to 
                      PRIMER_MAX_SIZE
  -PRIMER_OPT_SIZE 20 Optimum length (in bases) of a primer. Primer3 will attempt to pick primers close to this length.
  -PRIMER_MAX_SIZE 23 Maximum acceptable length (in bases) of a primer. Currently this parameter cannot be 
                      larger than 35. This limit is governed by maximum oligo size for which primer3's melting-temperature 
                      is valid.
  -PRIMER_PRODUCT_SIZE_RANGE 100-300 The associated values specify the lengths of the product that the user
                       wants the primers to create, and is a space separated list of elements of the form; 
  -PRIMER_NUM_RETURN 1 Total num primer to search 
  -epcrfa  run E-PCR to filter multi mapped primers; 
  -od	<str>	Key of output dir,default cwd;
  -prefix <str> defoult demo;
    -h		Help


USAGE
	print $usage;
	exit 1;
}
$PRIMER_MIN_SIZE||=18;
$PRIMER_OPT_SIZE||=20;
$PRIMER_MAX_SIZE||=23;
$PRIMER_NUM_RETURN||=1;
$PRIMER_MAX_NS_ACCEPTED||=1;
$PRIMER_PRODUCT_SIZE_RANGE||="100-500";
$od||=getcwd;
$od=abs_path($od);
unless(-d $od){	mkdir $od;}
$outprefix||="indel";

my%indel_length_range=('mi'=>2,'ma'=>5);		#indel变异核苷酸位数；#哈希
my%ref=();
my%ref_len=();

my$in  = Bio::SeqIO->new(-file => "$fa" ,
                               -format => 'Fasta');
while ( my $seq = $in->next_seq() ) {
            $ref{$seq->id}=$seq;
            $ref_len{$seq->id}=$seq->length;
        }
$in->close();

############find SSR by misa#######################
$fa=abs_path($fa); #/share/work/database/ref/Triticum_aestivum/IWGSC_v2.1/iwgsc_refseqv2.1_gene_annotation_200916/iwgsc_refseqv2.1_assembly.fa
$epcrfa||=$fa;
$epcrfa=abs_path($epcrfa);
#print "perl $Bin/make_index_of_fa.pl $fa $od/origin\n"; ##索引？？？
#system("perl $Bin/make_index_of_fa.pl $fa $od/origin");
###########################primer design ###############################
open IN,"$vcf" or die "$!";	#打开VCF文件
$flank||=100;
my%ssr_pos=();
my%SSR=();
my%genotype=();

unless(-d "$od/split"){mkdir "$od/split";}	#创建split目录
open OUT, ">$od/split/p_in_0.txt" or die "$!";
open SH, ">$od/primer3.sh" or die "$!";

print SH "/share/work/biosoft/primer3/primer3-2.3.7/src/primer3_core  -p3_settings_file=/share/work/biosoft/primer3/primer3-2.3.7/default_settings.txt  -output=$od/split/0primers.txt $od/split/p_in_0.txt\n";
my$num=0;
my$n=0;

while(my$line=<IN>){
	chomp $line;
	next if $line=~/^##/;
	next if $line=~/Scaffold/i;
	my@tmp=split(/\t/,$line);
	next if $tmp[4]=~/,/;
	if($line=~/^#C/){	#首字符为#C的行
		@{$genotype{head}}=@tmp[7..$#tmp];
		next;
	}
	
	my($ref_len,$alt_len)=(length $tmp[3],length $tmp[4]);	#返回字符个数
	my$indel_len=abs($ref_len-$alt_len);	#返回绝对值，如果输入字符则返回0##2
	my$indel_len_s=$alt_len-$ref_len;
	next if ($ref_len==1 and $alt_len ==1);	#筛选
	next if ($indel_len<=1);
	next if ($indel_len >50);
	my$ID="$tmp[0]_$tmp[1]_$indel_len";
	$ssr_pos{$ID}="$tmp[0]\t$tmp[1]\t$tmp[3]\t$tmp[4]\t$indel_len_s";
	$tmp[7]=~s/^.*ANNOVAR_DATE=[^;]+;//;	#ALLELE_END
	@{$genotype{$ID}}=@tmp[7..$#tmp];
	my$seq="";
	my$indel_len_target=$indel_len;#2

	if ($alt_len>1){		
		$seq=&get_target_fa($tmp[0],$tmp[1]-$flank,$tmp[1]+$flank,$flank,$tmp[4]);	#&get_target_fa 为一个小程序
		#输出indel左右大约200bp的碱基序列；
		$indel_len_target=1;
	}else{		
		$seq=&get_target_fa($tmp[0],$tmp[1]-$flank,$tmp[1]+$flank+$indel_len,$flank);
	}
	#print "$ID\t$seq\n";
	
	if ($seq){	
		my($is_have_ssr,$ssr)=&has_ssr($ID,$seq);	#$ID="$tmp[0]_$tmp[1]_$indel_len";###$seq为200bp碱基序列；
		if($is_have_ssr){
			$SSR{$ID}=join(",",@{$ssr});
		}else{
			$SSR{$ID}="--";
		}
		#next if ($is_have_ssr);
		print OUT "SEQUENCE_ID=$ID\n";
		print OUT "SEQUENCE_TEMPLATE=$seq\n";
		printf OUT ("SEQUENCE_TARGET=%d,%d\n",$flank+1,$indel_len_target);
							#如果是1，则$alt_len>1；如果是2，则$alt_len=1；
		print OUT "SPRIMER_TASK=pick_detection_primers\n";
		print OUT "PRIMER_PICK_LEFT_PRIMER=1\n";
							#左右各合成一条primer
	#	print OUT "PRIMER_PICK_INTERNAL_OLIGO=1\n";
		print OUT "PRIMER_PICK_RIGHT_PRIMER=1\n";
		print OUT "PRIMER_NUM_RETURN=$PRIMER_NUM_RETURN\n";
							#?
		print OUT "PRIMER_MAX_END_STABILITY=250\n";
							#stability稳定性
		print OUT "PRIMER_MIN_SIZE=$PRIMER_MIN_SIZE\n";
							#默认最小primer为18
		print OUT "PRIMER_OPT_SIZE=$PRIMER_OPT_SIZE\n";
							#默认最适挑选为20
		print OUT "PRIMER_MAX_SIZE=$PRIMER_MAX_SIZE\n";
							#默认最大primer为23
		print OUT "PRIMER_PRODUCT_OPT_SIZE=125\n";
							#
		#print OUT "PRIMER_WT_GC_PERCENT_GT=70\n";
		print OUT "PRIMER_OPT_GC_PERCENT=50\n";
		#print OUT "PRIMER_WT_GC_PERCENT_LT=30\n";
		
		print OUT "PRIMER_MIN_TM=50\n";
		print OUT "PRIMER_OPT_TM=55\n";
		print OUT "PRIMER_MAX_TM=65\n";
		
		print OUT "PRIMER_MAX_NS_ACCEPTED=1\n";
						#ns_accepted
		print OUT "PRIMER_FIRST_BASE_INDEX=1\n";
						#first_base_index
		print OUT "PRIMER_MIN_GC=40.0\nPRIMER_MAX_GC=60.0\n";
		print OUT "PRIMER_PRODUCT_SIZE_RANGE=$PRIMER_PRODUCT_SIZE_RANGE\n";
						#
		printf OUT ("SEQUENCE_INTERNAL_EXCLUDED_REGION=%d,%d\n",$flank+1,$indel_len_target);
		print OUT "=\n";
		
		$n++;
		if($n>100){
			$n=0;
			$num++;
			close(OUT);
			open OUT, ">$od/split/p_in_$num.txt" or die "$!";
			print SH "/share/work/biosoft/primer3/primer3-2.3.7/src/primer3_core  -p3_settings_file=/share/work/biosoft/primer3/primer3-2.3.7/default_settings.txt  -output=$od/split/${num}primers.txt $od/split/p_in_$num.txt\n";
		}
	}
}
close(OUT);
close(IN);
close(SH);

system("perl /share/work/biosoft/tools/qsub-sge.pl --maxproc 150 --queue general.q --resource vf=2G --reqsub $od/primer3.sh --independent");
system ("cat $od/split/*primers.txt >$od/$outprefix.primers");

#print "/share/work/biosoft/primer3/primer3-2.3.7/src/primer3_core  -p3_settings_file=/share/work/biosoft/primer3/primer3-2.3.7/default_settings.txt  -output=$od/$outprefix.primers $od/primer3.input\n";
#system("/share/work/biosoft/primer3/primer3-2.3.7/src/primer3_core  -p3_settings_file=/share/work/biosoft/primer3/primer3-2.3.7/default_settings.txt  -output=$od/$outprefix.primers $od/primer3.input");
$/="=\n";
###############################e-PCR#####################
my%Pseq=();

open IN ,"$od/$outprefix.primers" or die "$!";
open OUT,">$od/$outprefix.primers.xls" or die "$!";
print OUT "#SEQUENCE_ID\tPRIMER_LEFT_SEQUENCE\tPRIMER_RIGHT_SEQUENCE\tPRIMER_PAIR_PRODUCT_SIZE\tPRIMER_LEFT_TM\tPRIMER_RIGHT_TM\tPRIMER_LEFT_GC_PERCENT\tPRIMER_RIGHT_GC_PERCENT\tSSR\tSSR_TYPE\n";
while(my$line=<IN>){
	chomp$line;
	my@field=split(/\n/,$line);
	my%primers=&get_hash(@field);
	next if  ! defined($primers{"PRIMER_PAIR_NUM_RETURNED"}) or $primers{"PRIMER_PAIR_NUM_RETURNED"}==0;
#	my$ssr_type="";
#	my$repN=() =$SSR{$primers{"SEQUENCE_ID"}} =~ /[ATGC]/gi;
#	my$complex=() =$SSR{$primers{"SEQUENCE_ID"}} =~ /[()]/gi;
#	
#	if($complex>2){
#		$ssr_type="complex";
#	}else{
#		$ssr_type="repeat$repN";
#	}
	
	
	if($primers{"PRIMER_PAIR_NUM_RETURNED"}==1){

		$Pseq{"$primers{SEQUENCE_ID}"}=[$primers{"PRIMER_LEFT_0_SEQUENCE"},$primers{"PRIMER_RIGHT_0_SEQUENCE"}];
		print OUT join("\t",("$primers{SEQUENCE_ID}",$primers{"PRIMER_LEFT_0_SEQUENCE"},$primers{"PRIMER_RIGHT_0_SEQUENCE"},$primers{"PRIMER_PAIR_0_PRODUCT_SIZE"},$primers{"PRIMER_LEFT_0_TM"},$primers{"PRIMER_RIGHT_0_TM"},$primers{"PRIMER_LEFT_0_GC_PERCENT"},$primers{"PRIMER_RIGHT_0_GC_PERCENT"},$SSR{$primers{"SEQUENCE_ID"}}))."\n";
		
	}else{
		for my$i(0..($primers{"PRIMER_PAIR_NUM_RETURNED"}-1)){
			$Pseq{"$primers{SEQUENCE_ID}.$i"}=[$primers{"PRIMER_LEFT_${i}_SEQUENCE"},$primers{"PRIMER_RIGHT_${i}_SEQUENCE"}];
			print OUT join("\t",("$primers{SEQUENCE_ID}.$i",$primers{"PRIMER_LEFT_${i}_SEQUENCE"},$primers{"PRIMER_RIGHT_${i}_SEQUENCE"},$primers{"PRIMER_PAIR_${i}_PRODUCT_SIZE"},$primers{"PRIMER_LEFT_${i}_TM"},$primers{"PRIMER_RIGHT_${i}_TM"},$primers{"PRIMER_LEFT_${i}_GC_PERCENT"},$primers{"PRIMER_RIGHT_${i}_GC_PERCENT"},$SSR{$primers{"SEQUENCE_ID"}}))."\n";
		}
	}

}
$/="\n";
close(OUT);

print "/share/work/biosoft/e-PCR/Linux-x86_64/e-PCR -w9 -f 1 -m100 $od/$outprefix.primers.xls D=$PRIMER_PRODUCT_SIZE_RANGE $epcrfa N=0 G=0 T=3 > $od/$outprefix.epcr.out\n";
system("/share/work/biosoft/e-PCR/Linux-x86_64/e-PCR -w9 -f 1 -m100 $od/$outprefix.primers.xls D=$PRIMER_PRODUCT_SIZE_RANGE $epcrfa N=0 G=0 T=3 > $od/$outprefix.epcr.out");
######################################################################################

open IN ,"$od/$outprefix.epcr.out" or die "$!";
open OUT,">$od/$outprefix.primers.result.xls" or die "$!";
#open OUT1,">$od/$outprefix.primers.result.opt.xls" or die "$!";

my %P=();
while(my$line=<IN>){
	chomp$line;
	 
	my@tmp=split(/\t/,$line);
	next if $tmp[6]+$tmp[7] >1;
	$tmp[5]=~s#/.*$##;
	
	print "$tmp[1]---------->@{$genotype{$tmp[1]}}\n";
	$P{$tmp[1]}{"$tmp[1]_$tmp[3]_$tmp[4]"}=[$tmp[1],$ssr_pos{$tmp[1]},$Pseq{$tmp[1]}->[0],$Pseq{$tmp[1]}->[1],$tmp[5],@tmp[6..$#tmp],@{$genotype{$tmp[1]}}];
}
close(IN);
print OUT "#PRIMER_ID\tCHROM\tPOS\tREF\tALT\tINDEL_LENGTH\tPRIMER_LEFT_SEQUENCE\tPRIMER_RIGHT_SEQUENCE\tPRIMER_PAIR_PRODUCT_SIZE\tMISM\tGAPS\tPRIMER_LEFT_TM\tPRIMER_RIGHT_TM\tPRIMER_LEFT_GC_PERCENT\tPRIMER_RIGHT_GC_PERCENT\tHAS_SSR\t".join("\t",@{$genotype{head}})."\n";
#print OUT1 "#SEQUENCE_ID\tPRIMER_LEFT_SEQUENCE\tPRIMER_RIGHT_SEQUENCE\tPRIMER_PAIR_PRODUCT_SIZE/PREDICT_RANGE\tMISM\tGAPS\tPRIMER_LEFT_TM\tPRIMER_RIGHT_TM\tPRIMER_LEFT_GC_PERCENT\tPRIMER_RIGHT_GC_PERCENT\tSSR\n";

for my $id (sort  keys %P){
	my@ps=(keys %{$P{$id}});
	if(@ps ==1){
		print OUT join("\t",@{$P{$id}{$ps[0]}})."\n";
		#print OUT1 join("\t",@{$P{$id}{$ps[0]}})."\n" if $id=~/\.0$/;
	}
}
close(OUT);

print "head -1 $od/$outprefix.primers.result.xls >$od/head && cat $od/$outprefix.primers.result.xls|grep -v '#' |sort -k2,2 -k3,3n >$od/$outprefix.primers.result.xls.sorted && cat $od/head $od/$outprefix.primers.result.xls.sorted >$od/$outprefix.primers.result.xls && rm $od/head $od/$outprefix.primers.result.xls.sorted\n";
system "head -1 $od/$outprefix.primers.result.xls >$od/head && cat $od/$outprefix.primers.result.xls|grep -v '#' |sort -k2,2 -k3,3n >$od/$outprefix.primers.result.xls.sorted && cat $od/head $od/$outprefix.primers.result.xls.sorted >$od/$outprefix.primers.result.xls && rm $od/head $od/$outprefix.primers.result.xls.sorted";



open OUT,">$od/readme.txt" or die "$!";
my $readme=<<"README";
*primers.result.xls
PRIMER_ID 引物ID （命名规则：idnel所在来源序列_indel所在位置start_indel所在位置长度）
CHROM 所在染色体
POS  所在染色体位置
REF  参考基因基因组碱基
ALT  变异碱基
INDEL_LENGTH  indel长度（负数表示缺失，正数表示插入）
PRIMER_LEFT_SEQUENCE-- 左引物
PRIMER_RIGHT_SEQUENCE-- 右引物
PRIMER_PAIR_PRODUCT_SIZE/PREDICT_RANGE--  引物产物长度
MISM--  Total number of mismatches for two primers(ePCR)
GAPS--  Total number of gaps for two primers(ePCR)
PRIMER_LEFT_TM-- 退火温度
PRIMER_RIGHT_TM-- 退火温度
PRIMER_LEFT_GC_PERCENT-- GC含量
PRIMER_RIGHT_GC_PERCENT-- GC含量
HAS_SSR-- indel是否含有SSR （默认去除含有SSR的indel）
INFO  vcf注释信息 参照变异检测说明

FORMAT vcf注释信息 参照变异检测说明
		AD,"Allelic depths for the ref and alt alleles in the order listed"
		DP,"Approximate read depth (reads with MQ=255 or with bad mates are filtered)"
		GQ,"Genotype Quality"
		GT,"Genotype"   0表示和参考基因型相同（REF），1表示变异基因型（ALT）。
		PL,"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification"
样品基因型    信息，用":"隔开与FORMAT列对应

方法：
1.提取indel左右各$flank bp序列，用primer3设计引物[2]
2.用Epcr ，在参考基因组上电子PCR，去除有多处比对的引物,保证引物扩增的特异性[3]
3.检测indel附近是否有SSR[1]

[1] MISA:Exploiting EST databases for the development and characterization of gene-derived SSR-markers in barley (Hordeum vulgare L.).
[2] Primer3: Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG (2012) Primer3 - new capabilities and interfaces. Nucleic Acids Research 40(15):e115
[3] Schuler, G. D. (1997). Sequence Mapping by Electronic PCR. Genome Research, 7(5), 541–550.

README

print OUT $readme;
close(OUT);

################################################################################
sub get_hash{			#将key=value整理成哈希
	my@info=@_;
	my%result=();
	for my$i(@info){
		next if $i=~/^\s*$/;
		my($k,$v)=split(/=/,$i);
		$result{$k}=$v;
	}
	return %result;
}
sub get_target_fa(){			#&get_target_fa($tmp[0],$tmp[1]-$flank,$tmp[1]+$flank,$flank,$tmp[4]);
	my $id=shift;				#移除数组首元素，并返回该元素；
	my $posU=shift;
	my $posD=shift;
	if($posU<=0){
		$posU=1;
		#return $seqobj->seq;
	}
	#my $ref_fa=Bio::Index::Fasta->new(-filename=>"$od/origin.ref.inx");
	#my $seqobj=$ref_fa->get_Seq_by_id($id);
	my $seqobj=$ref{$id};	#参考基因组序列
	my $len=$ref_len{$id};	#参考基因组长度
	return $seqobj->subseq($posU,$len) if $posD>$len;
	my $tri="";

	$tri=$seqobj->subseq($posU,$posD);	#一段在indel左右大约200bp的碱基序列
	
#	my $tri=substr($seqobj,$pos-1,3);
	return $tri;	#跳出子程序用return;
}
sub has_ssr(){
my ($id,$seq)=@_;
#print "$id\t$seq\n";
my@SSR;
my %typrep=(
          '2' => '5',
          '5' => '4',
          '3' => '4',
          '6' => '4',
          '1' => '8',
          '4' => '4'
);
my $amb =200;  #interruptions(max_difference_between_2_SSRs)
my @typ = sort { $a <=> $b } keys %typrep;###@typ=(1,2,3,4,5,6)
my $max_repeats = 1; #count repeats	#
my $min_repeats = 1000; #count repeats
my (%count_motif,%count_class); #count
my ($number_sequences,$size_sequences,%ssr_containing_seqs,%count_motifs); #stores number and size of all sequences examined
my $ssr_in_compound = 0;

	my ($nr,%start,@order,%end,%motif,%repeats); # store info of all SSRs from each sequence
	$seq =~ s/[\d\s>]//g; #remove digits, spaces, line breaks,...
	$id =~ s/^\s*//g; 
	$id =~ s/\s*$//g;
	#$id =~ s/\s/_/g; #replace whitespace with "_"
	
	$number_sequences++;
	$size_sequences += length $seq;	#序列长度
	for (my$i=0; $i < scalar(@typ); $i++){ #check each motif class	###@typ=(1,2,3,4,5,6)
		my $motiflen = $typ[$i];
		my $minreps = $typrep{$typ[$i]} - 1;
		if ($min_repeats > $typrep{$typ[$i]}) {
					$min_repeats = $typrep{$typ[$i]}
		}; #count repeats
		my $search = "(([acgt]{$motiflen})\\2{$minreps,})"; #acgt任一重复若干\()2重复x次及以上；
							#aaaa/cccc/gggggg/tttttttt
		while ( $seq =~ /$search/ig ) #scan whole sequence for that class
		{
			my $motif = uc $2;#aa/cc/ggg/tt
			my $redundant; #reject false type motifs [e.g. (TT)6 or (ACAC)5]
			for (my$j = $motiflen - 1; $j > 0; $j--){
				my $redmotif = "([ACGT]{$j})\\1{".($motiflen/$j-1)."}";
										#A.AA.
				$redundant = 1 if ( $motif =~ /$redmotif/ );
			};
			next if $redundant;
			$motif{++$nr} = $motif;
			my $ssr = uc $1;
			$repeats{$nr} = length($ssr) / $motiflen;
			$end{$nr} = pos($seq);
			$start{$nr} = $end{$nr} - length($ssr) + 1;
			# count repeats
			$count_motifs{$motif{$nr}}++; #counts occurrence of individual motifs
			#print "$nr\t".Dumper(\%repeats).Dumper(\%motif);
			$motif{$nr}{$repeats{$nr}}++; #counts occurrence of specific SSR in its appearing repeat
			$count_class{$typ[$i]}++; #counts occurrence in each motif class
			if ($max_repeats < $repeats{$nr}) {$max_repeats = $repeats{$nr};};
		};
	};
	 if (!$nr){
	 	return (0,\@SSR);
	 } #no SSRs
	
	
	$ssr_containing_seqs{$nr}++;
	@order = sort { $start{$a} <=> $start{$b} } keys %start; #put SSRs in right order
	my$i = 0;
	my $count_seq; #counts
	my ($start,$end,$ssrseq,$ssrtype,$size);
	while ($i < $nr)
	{
		my $space = $amb + 1;
		if (!$order[$i+1]) #last or only SSR
		{
			$count_seq++;
			my $motiflen = length ($motif{$order[$i]});
			$ssrtype = "p".$motiflen;
			$ssrseq = "($motif{$order[$i]})$repeats{$order[$i]}";
			$start = $start{$order[$i]}; $end = $end{$order[$i++]};
			next;
		};
		if (($start{$order[$i+1]} - $end{$order[$i]}) > $space)
		{
			$count_seq++;
			my $motiflen = length ($motif{$order[$i]});
			$ssrtype = "p".$motiflen;
			$ssrseq = "($motif{$order[$i]})$repeats{$order[$i]}";
			$start = $start{$order[$i]}; $end = $end{$order[$i++]};
			next;
		};
		my ($interssr);
		if (($start{$order[$i+1]} - $end{$order[$i]}) < 1)
		{
			$count_seq++; $ssr_in_compound++;
			$ssrtype = 'c*';
			$ssrseq = "($motif{$order[$i]})$repeats{$order[$i]}($motif{$order[$i+1]})$repeats{$order[$i+1]}*";
			$start = $start{$order[$i]}; $end = $end{$order[$i+1]};
		}else{
			$count_seq++; $ssr_in_compound++;
			$interssr = lc substr($seq,$end{$order[$i]},($start{$order[$i+1]} - $end{$order[$i]}) - 1);
			$ssrtype = 'c';
			$ssrseq = "($motif{$order[$i]})$repeats{$order[$i]}$interssr($motif{$order[$i+1]})$repeats{$order[$i+1]}";
			$start = $start{$order[$i]};  $end = $end{$order[$i+1]};
			#$space -= length $interssr
		};
		while ($order[++$i + 1] and (($start{$order[$i+1]} - $end{$order[$i]}) <= $space))
		{
			if (($start{$order[$i+1]} - $end{$order[$i]}) < 1)
			{
				$ssr_in_compound++;
				$ssrseq .= "($motif{$order[$i+1]})$repeats{$order[$i+1]}*";
				$ssrtype = 'c*';
				$end = $end{$order[$i+1]};
			}else{
				$ssr_in_compound++;
				$interssr = lc substr($seq,$end{$order[$i]},($start{$order[$i+1]} - $end{$order[$i]}) - 1);
				$ssrseq .= "$interssr($motif{$order[$i+1]})$repeats{$order[$i+1]}";
				$end = $end{$order[$i+1]};
				#$space -= length $interssr
			}
		};
		$i++;
	}continue{
		#push @SSR,"$id\t$count_seq\t$ssrtype\t$ssrseq\t",($end - $start + 1),"\t$start\t$end\n";
		push @SSR,"$ssrseq";
	};
my$has_ssr=@SSR;
return($has_ssr,\@SSR);
}
