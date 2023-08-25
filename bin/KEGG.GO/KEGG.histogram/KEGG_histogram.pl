#! /usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME = time();
my $version = "1.0.0";
##########################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($input,$odir,$kegg_map_file);

GetOptions(
    "help|?" =>\&USAGE,
    "ipf:s" => \$input,
    "opd:s" => \$odir,
#    "prf:s" => \$prefix,
    "map:s" => \$kegg_map_file,
#    "png:s" => \$png,
#    "top:i" => \$top_show,
) or &USAGE;
#&USAGE unless ($input);
#my%pathway_class_file=&readConfig("/share/work/database/blastdb/db_file.cfg");
#$kegg_map_file ||= $pathway_class_file{"pathway_class_file"};
my %kegg_map_tree;
open (MAP, $kegg_map_file) or die $!;
$/ = "\n!\n"; <MAP>;

my $A_hierarchy_name;
my $B_hierarchy_name;
my $C_hierarchy_name;
while (<MAP>) {
    chomp;
    next if (/^\s*$/ or /^#/);
    my @B_hierarchy = (split /\nB\s+/);
    my ($A_hierarchy_name) = $B_hierarchy[0] =~/A<b>(.+)<\/b>/;

    for (my $b=1; $b<@B_hierarchy; $b++) {
        my @C_hierarchy = (split /\nC\s+/,$B_hierarchy[$b]);
        my $B_hierarchy_name = $C_hierarchy[0];

        for (my $c=1; $c<@C_hierarchy; $c++) {
            my $C_hierarchy_name = (split /\s+/,$C_hierarchy[$c],2)[1];
#		$kegg_map_tree{$A_hierarchy_name}{$B_hierarchy_name}{$C_hierarchy_name} = 1;
#		$kegg_map_tree{$C_hierarchy_name[1]}="$C_hierarchy[0]\t$B_hierarchy[0]"    
		$kegg_map_tree{$C_hierarchy_name}="$A_hierarchy_name\t$B_hierarchy_name\t" 
 }
    }

}
close MAP;
$/ = "\n";
#print Dumper(\%kegg_map_tree);
#--------------------------------------------------------------------
open (IN, "<$input") or die $!;
open (OUT,">$odir")or die $!;
while (<IN>){
	chomp;
	my@in=split /\t/;
#	my($in1,$in2,$in3)=(split /\t+/)[0,1,2];
#	if (exists $kegg_map_tree{$A_hierarchy_name}{$C_hierarchy[0]}{$in[0]}){
	 print OUT "$kegg_map_tree{$in[0]}$_\n";
}
close IN;
close OUT;
## my (%annotated_gene, %kegg_ortholog_groups);
##my %annotation;
##my (%annotated_gene_saved, %kegg_ortholog_groups_saved);
##my ($pathway_number, $gene_number);
##open (ANN, "<$input") or die $!;
##while (<ANN>) {
##	chomp;
##	next if (/^#/);
#	$gene_number = (split /\t/)[2];
####	my @col = (split /\t+/);
##	my ($pathway_id, $gene_num, $Gs, $Ks)=(split /\t+/)[0,2,-2,-1];
##	my %tmp_Ks;
	








