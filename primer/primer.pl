#!/usr/bin/perl -w
use strict;
use Cwd qw(abs_path getcwd);
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Config::General;

use File::Path qw(make_path remove_tree);
use File::Copy;
use File::Spec;
my $BEGIN_TIME=time();
my $version="1.0";
use PerlIO::gzip;
use Bio::SeqIO;
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------

my ($fa,$target,$epcrfa,$od,$cut,$outprefix,$PRIMER_NUM_RETURN,$PRIMER_OPT_SIZE,$PRIMER_MIN_SIZE,$PRIMER_MAX_SIZE,$PRIMER_PRODUCT_SIZE_RANGE,$PRIMER_MAX_NS_ACCEPTED);




GetOptions(
                "help|?" =>\&USAGE,
				"fa=s"=>\$fa,
				"cut=s"=>\$cut,
				"target=s"=>\$target,
				"PRIMER_MIN_SIZE=s"=>\$PRIMER_MIN_SIZE,
				"PRIMER_OPT_SIZE=s"=>\$PRIMER_OPT_SIZE,
				"PRIMER_MAX_SIZE=s"=>\$PRIMER_MAX_SIZE,
				"PRIMER_NUM_RETURN=s"=>\$PRIMER_NUM_RETURN,
				"PRIMER_PRODUCT_SIZE_RANGE=s"=>\$PRIMER_PRODUCT_SIZE_RANGE,
				"epcrfa=s"=>\$epcrfa,
				"od=s"=>\$od,
				"prefix=s"=>\$outprefix,
                ) or &USAGE;
&USAGE unless($fa and $target);

sub USAGE {
	my $usage=<<"USAGE";
Program: $0
Version: $version
Contact: huangls 
Discription:

Usage:
  Options:
  -fa	<file>	Input fa file, forced
  -target        target region filt to design primer,required; 
  -cut  100	     cut 100			
  -PRIMER_MIN_SIZE 18 Minimum acceptable length of a primer. Must be greater than 0 and less than or equal to 
                      PRIMER_MAX_SIZE
  -PRIMER_OPT_SIZE 20 Optimum length (in bases) of a primer. Primer3 will attempt to pick primers close to this length.
  -PRIMER_MAX_SIZE 23 Maximum acceptable length (in bases) of a primer. Currently this parameter cannot be 
                      larger than 35. This limit is governed by maximum oligo size for which primer3's melting-temperature 
                      is valid.
  -PRIMER_PRODUCT_SIZE_RANGE 100-300 The associated values specify the lengths of the product that the user
                       wants the primers to create, and is a space separated list of elements of the form
  -PRIMER_NUM_RETURN 1 Total num primer to search 
  -epcrfa  run E-PCR to filter multi mapped primers; required; 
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
$fa=abs_path($fa);
$target=abs_path($target);
unless(-d $od){	mkdir $od;}
$outprefix||="Primer";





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


$fa=abs_path($fa);
$epcrfa||=$fa;


$epcrfa=abs_path($epcrfa);
#print "perl $Bin/make_index_of_fa.pl $fa $od/origin\n";
#system("perl $Bin/make_index_of_fa.pl $fa $od/origin");
#print "perl /share/work/biosoft/tools/misa.pl $fa $od/$outprefix.misa $od/$outprefix.misa.statistics\n";
#system("perl /share/work/biosoft/tools/misa.pl $fa $od/$outprefix.misa $od/$outprefix.misa.statistics");
############################primer design ###############################
open IN,"$target" or die "$!";
# chr start  end len


open OUT,">$od/primer3.input" or die "$!";
my($rangeMin,$rangeMax)=split(/\-/,$PRIMER_PRODUCT_SIZE_RANGE);

my%ssr_pos=();
my%SSR=();
while(my$line=<IN>){
	chomp $line;
	my@tmp=split(/\s+/,$line);
	next if ($tmp[0] eq "ID"  );
	next if $line=~/^#/;
	my $tar_len=$tmp[2]-$tmp[1];
	my$ID="$tmp[0]_$tmp[1]_$tmp[2]_$tar_len";
	$ssr_pos{$ID}="$tmp[0]\t$tmp[1]\t$tmp[2]\t$tar_len";
	
	
	my$flank=int(($rangeMax-$tar_len)/2);
	
	if($cut){
		
		$flank=$cut;
	}	
	my$seq=&get_target_fa($tmp[0],$tmp[1]-$flank,$tmp[2]+$flank);
	
	#print $seq."\n";
	my$tar=0;
	if(($tmp[1]-$flank)<=0){
		
		$tar=$tmp[1];
	}else{
		$tar=$flank;
	}
	
	
	if ($seq){
		$SSR{$ID}=$tmp[4];
		print OUT "SEQUENCE_ID=$ID\n";
		print OUT "SEQUENCE_TEMPLATE=$seq\n";
		printf OUT ("SEQUENCE_TARGET=%d,%d\n",$tar,$tar_len);
		print OUT "SPRIMER_TASK=pick_detection_primers\n";
		print OUT "PRIMER_PICK_LEFT_PRIMER=1\n";
	#	print OUT "PRIMER_PICK_INTERNAL_OLIGO=1\n";
		print OUT "PRIMER_PICK_RIGHT_PRIMER=1\n";
		print OUT "PRIMER_NUM_RETURN=$PRIMER_NUM_RETURN\n";
		print OUT "PRIMER_MAX_END_STABILITY=250\n";
		print OUT "PRIMER_MIN_SIZE=$PRIMER_MIN_SIZE\n";
		print OUT "PRIMER_OPT_SIZE=$PRIMER_OPT_SIZE\n";
		print OUT "PRIMER_MAX_SIZE=$PRIMER_MAX_SIZE\n";
		print OUT "PRIMER_MAX_NS_ACCEPTED=1\n";
		print OUT "PRIMER_MIN_GC=40.0\nPRIMER_MAX_GC=60.0\n";
		print OUT "PRIMER_PRODUCT_SIZE_RANGE=$PRIMER_PRODUCT_SIZE_RANGE\n";
		printf OUT ("SEQUENCE_INTERNAL_EXCLUDED_REGION=%d,%d\n",$tar,$tar_len);
		#printf OUT ("SEQUENCE_INTERNAL_EXCLUDED_REGION=%d,%d\n",101,10);
		print OUT "=\n";
	}
		
		
	

}
close(OUT);
close(IN);
print "/share/work/biosoft/primer3/primer3-2.3.7/src/primer3_core  -p3_settings_file=/share/work/biosoft/primer3/primer3-2.3.7/default_settings.txt  -output=$od/$outprefix.primers $od/primer3.input\n";
system("/share/work/biosoft/primer3/primer3-2.3.7/src/primer3_core  -p3_settings_file=/share/work/biosoft/primer3/primer3-2.3.7/default_settings.txt  -output=$od/$outprefix.primers $od/primer3.input");
$/="=\n";
###############################e-PCR#####################
my%Pseq=();

open IN ,"$od/$outprefix.primers" or die "$!";
open OUT,">$od/$outprefix.primers.xls" or die "$!";
print OUT "#SEQUENCE_ID\tPRIMER_LEFT_SEQUENCE\tPRIMER_RIGHT_SEQUENCE\tPRIMER_PAIR_PRODUCT_SIZE\tPRIMER_LEFT_TM\tPRIMER_RIGHT_TM\tPRIMER_LEFT_GC_PERCENT\tPRIMER_RIGHT_GC_PERCENT\n";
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
		print OUT join("\t",("$primers{SEQUENCE_ID}",$primers{"PRIMER_LEFT_0_SEQUENCE"},$primers{"PRIMER_RIGHT_0_SEQUENCE"},$primers{"PRIMER_PAIR_0_PRODUCT_SIZE"},$primers{"PRIMER_LEFT_0_TM"},$primers{"PRIMER_RIGHT_0_TM"},$primers{"PRIMER_LEFT_0_GC_PERCENT"},$primers{"PRIMER_RIGHT_0_GC_PERCENT"}))."\n";
		
	}else{
		for my$i(0..($primers{"PRIMER_PAIR_NUM_RETURNED"}-1)){
			$Pseq{"$primers{SEQUENCE_ID}.$i"}=[$primers{"PRIMER_LEFT_${i}_SEQUENCE"},$primers{"PRIMER_RIGHT_${i}_SEQUENCE"}];
			print OUT join("\t",("$primers{SEQUENCE_ID}.$i",$primers{"PRIMER_LEFT_${i}_SEQUENCE"},$primers{"PRIMER_RIGHT_${i}_SEQUENCE"},$primers{"PRIMER_PAIR_${i}_PRODUCT_SIZE"},$primers{"PRIMER_LEFT_${i}_TM"},$primers{"PRIMER_RIGHT_${i}_TM"},$primers{"PRIMER_LEFT_${i}_GC_PERCENT"},$primers{"PRIMER_RIGHT_${i}_GC_PERCENT"}))."\n";
		}
	}

}
$/="\n";
close(OUT);

print "/share/work/biosoft/e-PCR/Linux-x86_64/e-PCR -w9 -f 1 -m100 $od/$outprefix.primers.xls D=100-400 $epcrfa N=1 G=1 T=3 > $od/$outprefix.epcr.out\n";
system("/share/work/biosoft/e-PCR/Linux-x86_64/e-PCR -w9 -f 1 -m100 $od/$outprefix.primers.xls D=100-400 $epcrfa N=1 G=1 T=3 > $od/$outprefix.epcr.out");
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
	$P{$tmp[1]}{"$tmp[1]_$tmp[3]_$tmp[4]"}=[$tmp[1],$ssr_pos{$tmp[1]},$Pseq{$tmp[1]}->[0],$Pseq{$tmp[1]}->[1],$tmp[5],@tmp[6..$#tmp]];
}
close(IN);
print OUT "#primerID\tCHR\tTARGET_START\tTARGET_END\tTARGET_LENGTH\tPRIMER_LEFT_SEQUENCE\tPRIMER_RIGHT_SEQUENCE\tPRIMER_PAIR_PRODUCT_SIZE/PREDICT_RANGE\tMISM\tGAPS\tPRIMER_LEFT_TM\tPRIMER_RIGHT_TM\tPRIMER_LEFT_GC_PERCENT\tPRIMER_RIGHT_GC_PERCENT\n";
#print OUT1 "#SEQUENCE_ID\tPRIMER_LEFT_SEQUENCE\tPRIMER_RIGHT_SEQUENCE\tPRIMER_PAIR_PRODUCT_SIZE/PREDICT_RANGE\tMISM\tGAPS\tPRIMER_LEFT_TM\tPRIMER_RIGHT_TM\tPRIMER_LEFT_GC_PERCENT\tPRIMER_RIGHT_GC_PERCENT\tSSR\n";

for my $id (sort keys %P){
	my@ps=(keys %{$P{$id}});
	if(@ps ==1){
		print OUT join("\t",@{$P{$id}{$ps[0]}})."\n";
		#print OUT1 join("\t",@{$P{$id}{$ps[0]}})."\n" if $id=~/\.0$/;
	}
}
close(OUT);


open OUT,">$od/readme.txt" or die "$!";
my $readme=<<"README";
建议使用editplus打开本文件；

*primers.result.xls
#SEQUENCE_ID-- 引物ID （命名规则：target所在来源序列_target所在位置start_target所在位置end_target长度 ; 后面的点小号为该target的不同引物老师可选结尾.）
PRIMER_LEFT_SEQUENCE-- 左引物
PRIMER_RIGHT_SEQUENCE-- 右引物
PRIMER_PAIR_PRODUCT_SIZE/PREDICT_RANGE--
ISM--  Total number of mismatches for two primers(ePCR)
GAPS--  Total number of gaps for two primers(ePCR)
PRIMER_LEFT_TM-- 退火温度
PRIMER_RIGHT_TM-- 退火温度
PRIMER_LEFT_GC_PERCENT-- GC含量
PRIMER_RIGHT_GC_PERCENT-- GC含量




方法：

1.提取target及其左右序列，用primer3设计引物[2]
2.用Epcr ，在fasta上电子PCR，去除有多处比较的引物,保证引物扩增的特异性[3]

[1] Primer3: Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG (2012) Primer3 - new capabilities and interfaces. Nucleic Acids Research 40(15):e115
[2] http://www.ncbi.nlm.nih.gov/tools/epcr/

README

print OUT $readme;
close(OUT);

################################################################################
sub get_hash{
	my@info=@_;
	my%result=();
	for my$i(@info){
		next if $i=~/^\s*$/;
		my($k,$v)=split(/=/,$i);
		$result{$k}=$v;
	}
	return %result;
}
sub get_target_fa(){
	my $id=shift;
	my $posU=shift;
	my $posD=shift;
	if($posU<=0){
		$posU=1;
		#return $seqobj->seq;
	}
	#my $ref_fa=Bio::Index::Fasta->new(-filename=>"$od/origin.ref.inx");
	#my $seqobj=$ref_fa->get_Seq_by_id($id);
	my $seqobj=$ref{$id};
	my $len=$ref_len{$id};
	return $seqobj->subseq($posU,$len) if $posD>$len;
	my $tri="";

	$tri=$seqobj->subseq($posU,$posD);
	
#	my $tri=substr($seqobj,$pos-1,3);
	return $tri;
}
