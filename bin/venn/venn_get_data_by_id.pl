#北京组学生物科技有限公司
#学习perl语言：
#perl入门：https://study.163.com/course/introduction/1006448023.htm?share=1&shareId=1030291076
#perl高级：https://study.163.com/course/introduction/1004833023.htm?share=1&shareId=1030291076

print "perl $0  <data_file> <id_list> <out_file>\n" and die unless(@ARGV==3);
open IN,"$ARGV[0]" or die "$!; can't open file $ARGV[0]\n";
open OUT,">$ARGV[2]" or die "$!; can't open file $ARGV[2]\n";
my%t;
while(<IN>){
	chomp;
	print OUT if $_=~/^#/;
	my@tmp=split(/\s+/);	
	$t{$tmp[0]}=$_;
}
close(IN);

open IN,"$ARGV[1]" or die "$!; can't open file $ARGV[1]\n";
print OUT "\n";
while(<IN>){
	chomp;
	my@b=split(/\s+/);

	if(exists $t{$b[0]}){
		print OUT "$t{$b[0]}\n";
	}else{
		print OUT  "$_\n";
	}
}
close(IN);

close(OUT);
