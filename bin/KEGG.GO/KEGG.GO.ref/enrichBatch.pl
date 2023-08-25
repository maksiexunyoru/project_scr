#!/usr/bin/perl 
#!/usr/bin/envperl 
use warnings;
use Data::Dumper;
use Getopt::Long;
use strict;
use Cwd qw(abs_path getcwd);
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Bio::SeqIO;
#use Cwd 'abs_path';

my$qsubsge = "/share/work/biosoft/tools/qsub-sge.pl";#
my$perl = "/share/work/biosoft/perl/perl-5.22.1/bin/perl";

########################
my %opts;
print`perldoc -u -f atan2`;

GetOptions(\%opts,"listDir=s","annoDir=s","outDir=s");
if(!defined($opts{listDir})||!defined($opts{annoDir})||!defined($opts{outDir})){
	&USAGE;
}

my $od=$opts{outDir};
$od||=getcwd;
$od=abs_path($od);
unless(-d $od){	mkdir $od;}

#########################get the dir of all enrich list Files (.xls)##################
my $annoDir = abs_path($opts{annoDir});
print $annoDir."\n";
opendir ( DIR, $annoDir ) || die "Error in opening annotation dir for file\n";
my $GOlist;
while((my $filename = readdir(DIR))){
	if($filename=~/\.GO\.list\.txt/){
	$GOlist = $annoDir."/".$filename;
	}
}
close(DIR);
print $GOlist;

my $listDir = abs_path($opts{listDir});
mkdir "$od/EnrichResult" unless (-d "$od/EnrichResult");
mkdir "$od/EnrichResult/work_sh" unless (-d "$od/EnrichResult/work_sh");

open(SH, ">$od/EnrichResult/work_sh/enrich.sh")||die "open enrich.sh  failed\n";
opendir ( DIR, $listDir ) || die "Error in opening list dir for file\n";
while((my $filename = readdir(DIR))){
	if ($filename =~ /\.xls|\.txt/) {
		$filename =~ m/(.*)\.(xls|txt)/;
	    my $filepref = $1;
	    mkdir "$od/EnrichResult/$filepref" unless (-d "$od/EnrichResult/$filepref");
	       
	    print SH "perl /share/work/wanghj/piplines/rna_seqv2.0/deg_analysis/bin/KeggGo_enrich_map_web.pl -d $listDir/$filename -k $filepref -i $annoDir -o $od/EnrichResult/$filepref -map /share/work/database/blastdb/db_file.cfg ";
	    print SH "&& perl /share/work/pipline/rna_seqv2.0/deg_analysis/DEG_Annotation.pl -DEG $listDir/$filename  -id $annoDir -od $od/EnrichResult/$filepref -key $filepref ";
	    print SH "&& perl /share/work/pipline/rna_seqv2.0/deg_analysis/bin/kegg_enrichment_plot.pl -enrich_file $od/EnrichResult/$filepref/pathway/kegg_enrichment/$filepref.KEGG.enrich.stat.xls -od $od/EnrichResult/$filepref/pathway/kegg_enrichment/ -key $filepref ";	    
	    print SH "&& perl /share/work/pipline/rna_seqv2.0/deg_analysis/bin/draw_GO_DAG_map.pl -All_GO $GOlist -DEG_list $listDir/$filename -od $od/EnrichResult/$filepref/go_enrichment/ -key $filepref ";
	    print SH "&& perl /share/work/pipline/rna_seqv2.0/deg_analysis/bin/Modify_topgo.pl -indir $od/EnrichResult/$filepref/go_enrichment/ -link /share/work/pipline/rna_seqv2.0/deg_analysis/bin/GO/GO.name ";
	    print SH "&& perl /share/nas5/wanghj/project_scr/bin/KEGG.GO/KEGG.GO.ref/draw_KEGG_histogram.pl --ipf $od/EnrichResult/$filepref/pathway/kegg_enrichment/$filepref.KEGG.xls --opd $od/EnrichResult/$filepref/pathway/kegg_enrichment/ --prf $filepref.KEGG ";
	    print SH "&& /share/work/biosoft/R/R-v4.2.0/bin/Rscript /share/nas5/wanghj/project_scr/bin/KEGG.GO/KEGG.GO.ref/draw_go_enrichment.r $od/EnrichResult/$filepref/go_enrichment/ $filepref &&\n";
	}	
}
close(DIR);
close(SH);

&qsub("$od/EnrichResult/work_sh/enrich.sh");

##############################
sub date_time_format {
    my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
    return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

##################################
sub qsub()
{
        my ($shfile, $queue ,$mem,$ass_maxproc) = @_ ;
        $queue ||= "general.q";
        $ass_maxproc ||= 10 ;
        $mem||="10G";
        print STDOUT "[".&date_time_format."] $perl $qsubsge --maxproc $ass_maxproc --queue $queue --resource vf=$mem --reqsub $shfile --independent \n";
        my $e=system(" $perl $qsubsge --maxproc $ass_maxproc --queue $queue --resource vf=$mem --reqsub $shfile --independent ");
        if($e){
                die "qsub [$shfile] die with error : $e \n";
        }

        return ;
}

sub USAGE{
	print "usage:perl enrichBatch.pl -listDir(forDEGs)  -annoDir(annotation)  -outDir \n";exit;
}
