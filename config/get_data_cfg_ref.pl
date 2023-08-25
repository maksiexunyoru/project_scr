#!/usr/bin/perl -w
use strict;
use Cwd qw(abs_path getcwd);
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Config::General;
use  warnings;
use File::Path qw(make_path remove_tree);
use File::Copy;
use File::Spec;
my $BEGIN_TIME=time();
my $version="1.1";
use PerlIO::gzip;
use Bio::SeqIO;
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------

my $amp = 0;
my ($info,$id,$o,%sample,$m,);
GetOptions(
                "help|?" =>\&USAGE,
				"idlist=s"=>\$info,
				"o=s"=>\$o,
				"id=s"=>\$id,
                ) or &USAGE;
&USAGE unless ($info and $id);


sub USAGE {
	my $usage=<<"USAGE";
Program: $0
Version: $version
Contact: huangls 
Discription:

Usage:
  Options:
  -idlist	<file>	Input file, required
		report_id data_id  ; report_id will be used to display in report;
  -id	data dir , required
  -o	<str>	output file [default data.cfg]

Example:
perl $0 -idlist id.txt -id /share/nas1/DATA/zx-20171118-4

USAGE
	print $usage;
	exit 1;
}


my%sample_id_check=();
$o||="data.cfg";
$id=abs_path($id);
my %reportID=();

open IN ,"$info" or die "$!";

while(<IN>){
	chomp;
	next if (/^\s*$/);
	next if /^#/;
	my($s,$v)=split(/\s+/);
	$sample{sample}{$s}{fq1}=0;
	if($v){
		$sample{sample}{$s}{mName}=$v;
		$sample{sample_id_check}{$s}=$v;
	}else{
		$sample{sample}{$s}{mName}=$s;
	}
	
	if (exists $reportID{$s}){
		die "please check duplicated ID : $s\n";
	}else{
		$reportID{$s}=1;
	}
}

read_directory($id);

my$sample_num=0;
for my $s(keys %{$sample{sample}}){
	$sample_num++;
	next unless($sample{sample}{$s}{fq2});
	if(length($sample{sample}{$s}{fq1}) !=  length($sample{sample}{$s}{fq2})){
		warn "-" x (length($sample{sample}{$s}{fq2})+30)."\n";
		warn "custom_id: $s\n";
		warn "data_id: $sample{sample}{$s}{mName}\n"  ;
		warn "fq1: $sample{sample}{$s}{fq1}\n"  ;
		warn "fq2: $sample{sample}{$s}{fq2}\n" ;
		
	}
}

print "\nget data sample num :$sample_num\n";

for my $k(keys %reportID){
	if (! exists $sample{sample}{$k}){
		
		print "ID: $k not get data,please check\n";
		
	}
}


writeConfig(\%sample,$o);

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

##################################################################################
#Read the file directory
sub read_directory {
    my ($dir) = @_;
    opendir(my $dh, $dir) || die "Error opening directory $dir: $!";
    while (my $filename = readdir($dh)) {
        next if $filename =~ /^\.\.?$/;  # Skip "." and ".." directories
        my $filepath = "$dir/$filename";
        if (-d $filepath) {
            read_directory($filepath);  # Recurse into subdirectory
        } elsif ($filename =~ /\.clean.fq|\.clean.fastq/) {
            for my $s (keys %{$sample{sample}}){
				if ($filename =~ /^${sample{sample}{$s}{mName}}(.+)/){
					my $filename_cut = $1;
					if ($filename_cut =~ /_1[\._]/ or $filename_cut =~ /R1[\._]/){
						$sample{sample}{$s}{fq1} = $filepath;
					} elsif ($filename_cut =~ /_2[\._]/ or $filename_cut =~ /R2[\._]/){
						$sample{sample}{$s}{fq2} = $filepath;
					} else {
						$sample{sample}{$s}{fq1} = $filepath;
					}
				}
            }
        }
    }
    closedir($dh);
}
