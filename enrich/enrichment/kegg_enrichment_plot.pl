#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Spreadsheet::WriteExcel;
use Spreadsheet::ParseExcel;

my $BEGIN_TIME=time();
my $version="1.0";
#######################################################################################
# ------------------------------------------------------------------
# GetOptions, Check format, Output info.
# ------------------------------------------------------------------
my ($enrich_file,$key,$od);
GetOptions(
				"help|?" =>\&USAGE,
				"enrich_file:s"=>\$enrich_file,
				"key:s"=>\$key,
				"od:s"=>\$od,
				) or &USAGE;
&USAGE unless ($enrich_file and $od and $key) ;
################################
$enrich_file=&ABSOLUTE_DIR($enrich_file);
&MKDIR($od);
$od=&ABSOLUTE_DIR($od);

####################################### Make info for the program
my %enrich_info;
&info_stat ($enrich_file,\%enrich_info,$key);

my $scatter = "$od/$key.KEGG.Phase.png";
&Phase_plot ("$od/$key.KEGG.list",$scatter);


system "rm $od/$key.KEGG.list";
######################################### subs
sub info_stat
{
	my $xls = shift;
	my $enrich_info = shift;
	my $key = shift;

	#open IN,"$xls" || die $!;
	
	my $parser   = Spreadsheet::ParseExcel->new();
	my $workbook = $parser->parse("$xls");
	
	    if ( !defined $workbook ) {
        die $parser->error(), ".\n";
    }

	open OUT,">$od/$key.KEGG.list" || die $!;
	print OUT "#Pathway\tko\tEnrichment_Factor\tQ-value\tDEGene_number\n";
	
    for my $worksheet ( $workbook->worksheets() ) {

        my ( $row_min, $row_max ) = $worksheet->row_range();
        my ( $col_min, $col_max ) = $worksheet->col_range();

        for my $row ( $row_min .. $row_max ) {
        	next if $row eq 0;
        	my @tmp=();
            for my $col ( $col_min .. $col_max ) {
				
                my $cell = $worksheet->get_cell( $row, $col );
                next unless $cell;


                print "Value       = ", $cell->value(),       "\n";
                #print "Unformatted = ", $cell->unformatted(), "\n";
				$tmp[$col]=$cell->value();
            }
				
				my ($m,$n,$M,$N);
				$tmp[2] =~ /(\d+)\/(\d+)/;
				$m = $1;
				$n = $2;
				$tmp[3] =~ /(\d+)\/(\d+)/;
				$M = $1;
				$N = $2;
		
				$enrich_info->{$tmp[0]}->{$tmp[1]}{"Rich_f"} = ($m/$n)/($M/$N);
				$enrich_info->{$tmp[0]}->{$tmp[1]}{"P_value"} = $tmp[5];
				print OUT "$tmp[0]\t$tmp[1]\t";
				printf OUT "%.2f",($m/$n)/($M/$N);
				print OUT "\t$tmp[6]\t$m\n";
            
        }
    }
    
    

#	while (<IN>) {
#		chomp;
#		next if (/^$/ || /^\#/);
#		my $info = $_;
#		my @tmp = split /\t+/,$_;
#		my ($m,$n,$M,$N);
#		$tmp[2] =~ /(\d+)\/(\d+)/;
#		$m = $1;
#		$n = $2;
#		$tmp[3] =~ /(\d+)\/(\d+)/;
#		$M = $1;
#		$N = $2;
#
#		$enrich_info->{$tmp[0]}->{$tmp[1]}{"Rich_f"} = ($m/$n)/($M/$N);
#		$enrich_info->{$tmp[0]}->{$tmp[1]}{"P_value"} = $tmp[-1];
#		print OUT "$tmp[0]\t$tmp[1]\t";
#		printf OUT "%.2f",($m/$n)/($M/$N);
#		print OUT "\t$tmp[-1]\t$m\n";
#	}
#	close IN;
	close OUT;
}

sub Phase_plot
{
	my $file = shift;
	my $png = shift;
    my $Rscript = "/share/work/biosoft/R/latest/bin/Rscript";
	
	print("$Rscript $Bin/bin/kegg_pathway_enrich_dot.r $key $od $file\n");
	system("$Rscript $Bin/bin/kegg_pathway_enrich_dot.r $key $od $file");
}

sub MKDIR
{ # &MKDIR($out_dir);
	my ($dir)=@_;
	rmdir($dir) if(-d $dir);
	mkdir($dir) if(!-d $dir);
}

sub ABSOLUTE_DIR
{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	
	if(-f $in)
	{
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}
	elsif(-d $in)
	{
		chdir $in;$return=`pwd`;chomp $return;
	}
	else
	{
		warn "Warning just for file and dir in [sub ABSOLUTE_DIR]\n";
		exit;
	}
	
	chdir $cur_dir;
	return $return;
}
sub USAGE {#
	my $usage=<<"USAGE";
Program: 
Version: $version
Contact: Meng Fei <mengf\@biomarker.com.cn>

Description:
	
Usage:
	-enrich_file      pathway enrichment file              must be given
	-od               output dir                           must be given
	-key              out file prefix                      must be given
USAGE
	print $usage;
	exit;
}
