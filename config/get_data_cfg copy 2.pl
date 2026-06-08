#!/share/work/biosoft/perl/perl-5.22.1/bin/perl -w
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
my $version="2.0";
use PerlIO::gzip;
use Bio::SeqIO;
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------

my ($idlist,$id,$o,%sample,$m,$type);
GetOptions(
                "help|?" =>\&USAGE,
				"idlist=s"=>\$idlist,
				"o=s"=>\$o,
				"m=s"=>\$m,
				"id=s"=>\$id,
				"type=s"=>\$type,
                ) or &USAGE;
&USAGE unless ($id);


sub USAGE {
	my $usage=<<"USAGE";
Program: $0
Version: $version
Contact: xun 
Discription:

Usage:
  Options:
  -idlist	<file>	Input file, required
		report_id data_id  ; report_id will be used to display in report;
  -id	data dir , required
  -o	<str>	output file [default data.cfg]
  -m	<str>   If your file grouping is part of the sample name
  		enter this parameter and enter the symbol of your split point
  -type <str>	choose clean or raw data (and amp data)[default clean]
		
Example:
perl $0 -idlist id.txt -id /share/nas1/DATA/zx-20171118-4 -type raw -m -

USAGE
	print $usage;
	exit 1;
}


my%sample_id_check=();
$o||="data.cfg";
$id=abs_path($id);
$type||="clean";
$idlist||="id.txt";
my %reportID=();
if ($m){
	output_meta();
}
open IN ,"$idlist" or die "$!";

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
sub process_filename {
    my ($s, $filename_cut, $filepath) = @_;
    if ($filename_cut =~ /_1[\._]/ or $filename_cut =~ /R1[\._]/){
        $sample{sample}{$s}{fq1} = $filepath;
    } elsif ($filename_cut =~ /_2[\._]/ or $filename_cut =~ /R2[\._]/){
        $sample{sample}{$s}{fq2} = $filepath;
    } else {
        $sample{sample}{$s}{fq1} = $filepath;
    }
}

sub read_directory {
    my ($dir) = @_;
    opendir(my $dh, $dir) || die "Error opening directory $dir: $!";
    while (my $filename = readdir($dh)) {
        next if ($type ne "clean" and $filename eq "bak");
        next if $filename =~ /^\.\.?$/;
        my $filepath = "$dir/$filename";
        if (-d $filepath) {
            read_directory($filepath);
        } else {
            for my $s (keys %{$sample{sample}}){
                if ($sample{sample}{$s}{mName} =~ /^\d+$/){
                    if ($filename =~ /(^|[^0-9])${sample{sample}{$s}{mName}}(?=_[1-2][._])/){
                        print "The sample name is pure digital\n";
                        print "$filename\n";
                        process_filename_with_cut($s, $filename, $filepath, $type);
                    }
                } else {
                    if ($filename =~ /${sample{sample}{$s}{mName}}(?=[._])/){
                        print "$filename\n";                 
                        process_filename_with_cut($s, $filename, $filepath, $type);
                    }
                } else {
                    if ($filename =~ /${sample{sample}{$s}{mName}}(?=[._])/){
                        print "$filename\n";                 
                        process_filename_with_cut($s, $filename, $filepath, $type);
                    }
                }
            }
        }
    }
    closedir($dh);
}
# sub read_directory {
#     my ($dir) = @_;
#     opendir(my $dh, $dir) || die "Error opening directory $dir: $!";
#     while (my $filename = readdir($dh)) {
#         next if ($type ne "clean" and $filename eq "bak");
#         next if $filename =~ /^\.\.?$/;
#         my $filepath = "$dir/$filename";
#         if (-d $filepath) {
#             read_directory($filepath);
#         } else {
#             for my $s (keys %{$sample{sample}}){
#                 if ($sample{sample}{$s}{mName} =~ /^\d+$/){
#                     if ($filename =~ /\b${sample{sample}{$s}{mName}}(?=_[1-2][._])/){
#                         print "The sample name is pure digital\n";
#                         print "$filename\n";
#                         process_filename_with_cut($s, $filename, $filepath, $type);
#                     }
#                 } else {
#                     if ($filename =~ /\b${sample{sample}{$s}{mName}}(?=[._])/){
#                         print "$filename\n";                        
#                         process_filename_with_cut($s, $filename, $filepath, $type);
#                     }
#                 }
#             }
#         }
#     }
#     closedir($dh);
# }


sub process_filename_with_cut {
    my ($s, $filename, $filepath, $type) = @_;
    my $filename_cut = $filename;
    $filename_cut =~ s/\Q${sample{sample}{$s}{mName}}\E//;

    if ($type eq "amp" && $filename =~ /\.fq|\.fastq/){
        if ($filename_cut =~ /raw_1/){
            $sample{sample}{$s}{fq1} = $filepath;
        } elsif ($filename_cut =~ /raw_2/){
            $sample{sample}{$s}{fq2} = $filepath;
        }
    } elsif ($type eq "clean" && $filename =~ /\.clean.fq|\.clean.fastq/ && $filename =~ /\.(q|gz)$/){
        process_filename($s, $filename_cut, $filepath);
    } elsif ($type eq "raw" && $filename =~ /\.fq|\.fastq/ && $filename =~ /\.(q|gz)$/){
        process_filename($s, $filename_cut, $filepath);
    }
}


sub output_meta {
	open IN ,"$idlist" or die "$!";
	open(my $out, '>', 'meta.txt') or die "$!";

	print $out "ID\tgroup\n";
	while (my $line = <IN>) {
		chomp $line; 
		my @fields = split(/\h/, $line); # 使用制表符分隔符分割每行数据
		my ($changefield) = split /$m/, $fields[0], 0; 
		print $out "$fields[0]\t$changefield\n"; # 输出结果，加上换行符
	}
	close $out;
	print "meta.txt Created successfully";
}
