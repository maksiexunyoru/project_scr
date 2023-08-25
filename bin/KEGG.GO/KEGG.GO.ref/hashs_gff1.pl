die "perl $0 <txt> <OUT>" unless ( @ARGV == 2 );
use Data::Dumper;
open IN, "$ARGV[0]" or die "$!";
open IN1, ">$ARGV[1]" or die "$!";
while (<IN>) {
        chomp;
        next if /^#/;
	my @a=/\t/;	   
	print IN1 "$_\t"."up\n";

}
close (IN);
close (IN1);
