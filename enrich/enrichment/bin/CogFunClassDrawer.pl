#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="2.0.0";
#######################################################################################

# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$fOut,$PNG);
GetOptions(
				"help|?"  => \&USAGE,
				"i:s" => \$fIn,
				"o:s" => \$fOut,
				"png"=>\$PNG,
				) or &USAGE;
&USAGE unless ($fIn and $fOut);

#my $ConvertSVGtoPNG="/share/nas1/litc/tools/svg2xxx_release/svg2xxx";
my $ConvertSVGtoPNG="/share/work/biosoft/tools/distributing_svg_4.74/svg2xxx_release/svg2xxx"; # 2014-12-11 ~ 

# ------------------------------------------------------------------
# Class Anno
# ------------------------------------------------------------------
my %Class=(
	"J" => [1,"Translation, ribosomal structure and biogenesis"],
	"A" => [2,"RNA processing and modification"],
	"K" => [3,"Transcription"],
	"L" => [4,"Replication, recombination and repair"],
	"B" => [5,"Chromatin structure and dynamics"],
	"D" => [6,"Cell cycle control, cell division, chromosome partitioning"],
	"Y" => [7,"Nuclear structure"],
	"V" => [8,"Defense mechanisms"],
	"T" => [9,"Signal transduction mechanisms"],
	"M" => [10,"Cell wall/membrane/envelope biogenesis"],
	"N" => [11,"Cell motility"],
	"Z" => [12,"Cytoskeleton"],
	"W" => [13,"Extracellular structures"],
	"U" => [14,"Intracellular trafficking, secretion, and vesicular transport"],
	"O" => [15,"Posttranslational modification, protein turnover, chaperones"],
	"C" => [16,"Energy production and conversion"],
	"G" => [17,"Carbohydrate transport and metabolism"],
	"E" => [18,"Amino acid transport and metabolism"],
	"F" => [19,"Nucleotide transport and metabolism"],
	"H" => [20,"Coenzyme transport and metabolism"],
	"I" => [21,"Lipid transport and metabolism"],
	"P" => [22,"Inorganic ion transport and metabolism"],
	"Q" => [23,"Secondary metabolites biosynthesis, transport and catabolism"],
	"R" => [24,"General function prediction only"],
	"S" => [25,"Function unknown"],
);
my $TILE="COG Function Classification of Consensus Sequence";
my $Xtile="Function Class";
my $Ytile="Frequency";

# ------------------------------------------------------------------
# Get Data
# ------------------------------------------------------------------
my %Data;
&LoadData($fIn,\%Data);
open (OUT,">$fIn.stat") || die "can't open file  $fIn.stat\n ";
&OutHash(\%Data);
close(OUT);







#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------


sub LoadData {#
	my ($fIn,$Data)=@_;
	open (IN,"<",$fIn) or die $!;
	<IN>;
	while (<IN>) {
		chomp;
		#my ($class)=(split /\t/,$_)[7];
		my ($class)=$1 if(/.*\s+(\[[A-Z]+\])\s+.*/);
		next if(!defined $class);
		$class=~s/[\[\]]//g;
		foreach my $elem (split "",$class) {
			$$Data{$elem}++;
		}
	}
	close (IN) ;
}
sub OutHash
{
	my ($hash)=@_;
	print OUT "#ID\tClass_Name\tNumbers\n";
	foreach my $sty (sort {$Class{$a}[0] <=> $Class{$b}[0]} keys %Class)
	{
		print OUT "$sty\t"."$Class{$sty}[1]\t".(${$hash}{$sty}||0)."\n";
	}
}
sub USAGE {#
	my $usage=<<"USAGE";
Program: CogFunClassDrawer.pl
Version: $version
Revised: Yangsh <2011-07-20>
Description:
	Make COG Annotation Classify Graph

Usage:
  Options:
  -i <file>  input cog annotation result file, forced
  -o <file>  SVG output file.
  -png       Convert to png format

USAGE
	print $usage;
	exit;
}
