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

my ($cfg,$od,%config,$outprefix,$maxproc,$step);
GetOptions(
                "help|?" =>\&USAGE,
				"cfg=s"=>\$cfg,
				"od=s"=>\$od,
				"step:s" =>\$step
                ) or &USAGE;
&USAGE unless ($cfg);

sub USAGE {
	my $usage=<<"USAGE";
Program: $0
Version: $version
Contact: huangls 
Discription:

Usage:
  Options:
  -cfg	<file>	Input file, forced
  -od	<str>	Key of output file,forced
  -prefix <str>
-step defult 0,all step analysis
		  1.data_assess
		  2.hisat_stringtie
		  3.newgene_predict
		  4.gene_expression
		  5.Gene_Func_Anno
		  6.DEG_Analysis
		  7.DEG_PPI
		  8.Altsplice_Analysis
		  9.SNP_Analysis
		  11.TF
		  12.report
    -h		Help


USAGE
	print $usage;
	exit 1;
}


my$userName=$ENV{'USER'};
$outprefix||="Trans";
my$index=$outprefix;
$od||=getcwd;
$cfg=abs_path($cfg);
$od=abs_path($od);
unless(-d $od){	`mkdir $od`;}
%config=&readConfig($cfg);

my$Rscript=$config{Rscript};
my$perl=$config{perl};
my$python=$config{python};
my$qsubsge=$config{qsubsge};

my %step;
$step ||= join ',',(1..20);
my@t=split(/,/,$step);
for my $i (@t){
	$step{$i}=1;
}

my$cmd;
if($step{1}){
&log_current_time("data assess start ");
&run_or_die("$perl $Bin/data_asess/data_assess.pl -cfg $cfg -od $od/1.data_assess");
&log_current_time("data assess end ");
}

if($step{2}){
&log_current_time("hisat2_stringtie");
&run_or_die("$perl $Bin/hisat2_stringtie/hisat2_stringtie.pl -cfg  $cfg -od $od/2.hisat2_stringtie");
&log_current_time("hisat2_stringtie end ");
}

if ($step{3}){
	mkdir "$od/3.newgene_predict" unless (-d "$od/3.newgene_predict");
	mkdir "$od/3.newgene_predict/work_sh" unless (-d "$od/3.newgene_predict/work_sh");
	&run_or_die("$perl $Bin/newgene_predict/newgene_predict.v3.pl -cfg $cfg -assemble_gtf $od/2.hisat2_stringtie/4.gffcompare/gffcompare.combined.gtf -od $od/3.newgene_predict -ref_gtf $config{gtf} ");
}


if($step{4}){
&log_current_time("gene_expression");
&run_or_die("$perl $Bin/gene_expression/gene_expression.pl -cfg  $cfg -od $od/4.gene_expression -gtf $od/3.newgene_predict/all.final.transcript.gtf -genome $config{ref} -bam $od/2.hisat2_stringtie/1.Mapping/  -map $od/3.newgene_predict/mRNA_map_id.txt ");
&log_current_time("gene_expression end ");
}
#####################################################################


if($step{5}){
####################################################################
my $all_unigene;
######################### Function Annotation & Integrate
	mkdir "$od/5.Gene_Func_Anno" unless (-d "$od/5.Gene_Func_Anno");
	mkdir "$od/5.Gene_Func_Anno/work_sh" unless (-d "$od/5.Gene_Func_Anno/work_sh");
	open SH ,">$od/5.Gene_Func_Anno/work_sh/new_gene_ann.sh" or die "$!";
    my $known_unigene = $config{Known_unigene};
    my $known_anno = $config{Known_anno};
    my $novel_unigene = "$od/3.newgene_predict/final_new_mRNA_longest_gene.fa";
	$all_unigene="$od/3.newgene_predict/All.longest_transcript.fa";
	`cat $known_unigene $novel_unigene >$all_unigene `;
    $cmd = "perl $Bin/annotation/v1.5/Gene_Func_Anno_Pipline.pl --qnuc $novel_unigene --cfg $cfg --od $od/5.Gene_Func_Anno/New_Anno ";

    # load specified database
    $cmd.= "--nr " if (exists $config{nr});
    $cmd.= "--swissprot " if (exists $config{Swissprot});
    $cmd.= "--kog " if (exists $config{Kog});
    $cmd.= "--cog " if (exists $config{Cog});
    $cmd.= "--kegg " if (exists $config{Kegg});
    $cmd.= "--GO " if (exists $config{nr});
    $cmd.= "-pfam " if (exists $config{Pfam});

    $cmd.= "\n perl $Bin/annotation/annotation_integrate/anno_integrated.pl -i ${index}_gene -gene $known_unigene,$novel_unigene -anno $known_anno,$od/5.Gene_Func_Anno/New_Anno -od $od/5.Gene_Func_Anno/Allgene_Anno  -filedb /share/work/database/blastdb/db_file.cfg -cfg $cfg";
    #$cmd.= "&& perl -e 'print \"Dear $data_analyzer,\\n\\t$project_id Gene Function Annotation & Integration is done. The result statistic is shown below:\\n\"; system \"cat $od/5.Gene_Func_Anno/Allgene_Anno/Result/Function_Annotation.stat.xls \"; print \"\\nResult Directory: $od/Anno_Integrate/Allgene_Anno/Result/ \";' |mail -s \"$project_id Gene Function Annotation & Integration Result\" $data_analyzer\@biomarker.com.cn ";   #mail result to data analyzer
	print SH "$cmd\n";
	close(SH);
    &run_or_die("sh $od/5.Gene_Func_Anno/work_sh/new_gene_ann.sh");  #huangls 2022.2.14
    }
if($step{6}){
##################################################################################
######################### DEG Analysis
	if(exists $config{Com} or exists $config{Sep}){
		mkdir "$od/6.DEG_Analysis" unless (-d "$od/6.DEG_Analysis");
		mkdir "$od/6.DEG_Analysis/work_sh" unless (-d "$od/6.DEG_Analysis/work_sh");
			
		my $gtf=$config{gtf};
		$cmd = "perl $Bin/deg_analysis/DEG_Analysis.pl -idir $od/4.gene_expression -cfg $cfg -enrichment 1 -anno $od/5.Gene_Func_Anno/Allgene_Anno/Result -od $od/6.DEG_Analysis -tophat  $od/2.hisat2_stringtie/1.Mapping -gtf $gtf ";
		
		&run_or_die($cmd);
		mkdir "$od/7.DEG_PPI" unless (-d "$od/7.DEG_PPI");
		mkdir "$od/7.DEG_PPI/work_sh" unless (-d "$od/7.DEG_PPI/work_sh");
		my@deg_gene_file=glob("$od/6.DEG_Analysis/*_vs_*/*DEG*final.xls");
		
		if($step{7}){
		open OUT ,">$od/7.DEG_PPI/work_sh/ppi.sh" or die "$!";
		print OUT "perl $Bin/deg_analysis/Protein_to_protein.pl -cfg $cfg -uni $od/3.newgene_predict/All.longest_transcript.fa  -id $od/6.DEG_Analysis  -od $od/7.DEG_PPI/  -queue $config{Queue_type2}\n";
		close(OUT);
		&run_or_die("sh $od/7.DEG_PPI/work_sh/ppi.sh >$od/7.DEG_PPI/work_sh/ppi.sh.o");
		}
	}

}

###########################################################################################

######################### Alternative Splicing Analysis
if($step{8}){

$cmd = "perl $Bin/altsplice_analysis/altsplice_analysis_rMAT.pl -cfg $cfg -tophat $od/2.hisat2_stringtie/  -od $od/8.Altsplice_Analysis  -queue $config{Queue_type2} ";
&run_or_die($cmd);
}


######################### SNP Analysis
if($step{9}){
$cmd = "perl $Bin/snp_analysis/v2.0/SNP_Trans_main_Ref.pl -cfg $cfg  -tophat $od/2.hisat2_stringtie/1.Mapping -od $od/9.SNP_Analysis  ";
&run_or_die($cmd);
}

######################### Genic Structure Optimize

if($step{11}){
$cmd = "perl $Bin/deg_analysis/TF_ann.pl  -cfg $cfg -uni $config{Known_unigene}  -id $od/6.DEG_Analysis  -od $od/11.DEG_TF  -queue $config{Queue_type2} -ann $od/5.Gene_Func_Anno/Allgene_Anno/Result \n";
#$cmd.= "&& perl -e 'print \"Dear $data_analyzer,\\n\\t$project_id Gene Structure Optimization Analysis is done. \\n\\nResult Directory: $od/Gene_Structure_Optimize/ \";' |mail -s \"$project_id Gene Structure Optimization Analysis Result\" $data_analyzer\@biomarker.com.cn ";   #mail result to data analyzer
&run_or_die($cmd);
}


if($step{12}){
#########################report###########################################
	if (-d "$od/report"){system("rm -r $od/report");}
	$cmd="perl $Bin/report/Result_extract2.pl -id $od -c $cfg -od $od/report";
	&run_or_die($cmd);
	my($sam)=(sort keys %{$config{sample}});
	$cmd="$python $Bin/report/xml_report/RNA_xml_report.py --cfg $cfg -d $od/report -s $sam -p $outprefix";
	&run_or_die($cmd);
	
	system ("rm -r $od/report/template");
	system "rm $od/report/*.xml";
	system "cd $od && echo \"GZIP=\'-9\'  tar -h -zcvf $config{Project_id}.tar.gz report &&md5sum $config{Project_id}.tar.gz >md5.txt\" >tar.sh";
	
}

#############################################################################################################
sub log_current_time {
     # get parameter
     my ($info) = @_;

     # get current time with string
     my $curr_time = date_time_format(localtime(time()));

     # print info with time
     print STDOUT "[$curr_time] $info\n";
}
sub run_or_die()
{
	my ($cmd) = @_ ;
	&log_current_time($cmd);
	my $flag = system($cmd) ;
	if ($flag != 0){
		&log_current_time("Error: command fail: $cmd");
		exit(1);
	}
	&log_current_time("done.");
	return ;
}
#############################################################################################################
sub date_time_format {
    my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
    return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}
#####################################################################################
sub qsub()
{
	my ($shfile, $queue ,$mem,$ass_maxproc) = @_ ;
	$queue ||= "general.q";
	$ass_maxproc ||= 10 ;
	$mem||="10G";
	print STDOUT "[".&date_time_format."] $perl $qsubsge --maxproc $ass_maxproc --queue $queue --resource vf=$mem --reqsub $shfile --independent \n";
	my$e=system(" $perl $qsubsge --maxproc $ass_maxproc --queue $queue --resource vf=$mem --reqsub $shfile --independent ");
	if($e){
		die "qsub [$shfile] die with error : $e \n";
	}

	return ;
}

sub readConfig{
	my$cfgFile=shift;
    my $d=Config::General->new(-ConfigFile => "$cfgFile");
    my %config=$d->getall;	
    return %config;
}

##################################################################################
sub writeConfig{
    my($config,$outFile)=@_;
#    if(-e $outFile){
#        system(qq(mv $outFile  $outFile.bak));
#    }
    my $con=Config::General->new(-SplitPolicy=> 'custom' , -SplitDelimiter => '\s*=\s*',-StoreDelimiter=>'  ',-SaveSorted => 1);
     $con->save_file($outFile, \%$config);
}
