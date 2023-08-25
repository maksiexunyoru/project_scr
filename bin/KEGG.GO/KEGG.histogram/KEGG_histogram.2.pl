#! /usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
#use File::Basename qw(basename dirname);
my $BEGIN_TIME = time();
my $version = "1.0.0";
##########################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($input,$odir);

GetOptions(
    "help|?" =>\&USAGE,
    "ipf:s" => \$input,
    "opd:s" => \$odir,
#    "prf:s" => \$prefix,
#    "map:s" => \$kegg_map_file,
#    "png:s" => \$png,
#    "top:i" => \$top_show,
) or &USAGE;
my %AB;
open (IN, "$input") or die $!;
open (OUT,">$odir")or die $!;
while (<IN>) {
	chomp;
	next if (/^\s*$/ or /^#/);
	my @a =split /\t/;
	my $abc ="$a[0]\t$a[1]";
	if (exists $AB{$abc}){
		$AB{$abc} += $a[4];
#	print OUT "$AB{$abc}\n";
	}else{
		$AB{$abc} = $a[4];
#	print OUT "222\n";
	}
#	print OUT "$AB{$abc}\n";
}
close IN;
#open (OUT,">$odir")or die $!;
while (my ($key,$value)=each %AB){
	print OUT "$key\t$value\n";
}
#print Dumper(\%kegg_map_tree);
#--------------------------------------------------------------------
close OUT;
