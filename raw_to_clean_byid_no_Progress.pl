use Bio::SeqIO;
use Bio::Seq;
=p same id
if (@ARGV == 3) {
    my ($id_file, $fq1_file, $out1_file) = @ARGV;

    filter_fastq($id_file, $fq1_file, $out1_file);

} elsif (@ARGV == 5) {
    my ($id_file, $fq1_file, $fq2_file, $out1_file, $out2_file) = @ARGV;

    filter_fastq($id_file, $fq1_file, $out1_file, $fq2_file, $out2_file);

} else {
    die "Usage: perl $0 <id> <fq1> [<fq2>] <OUT1> [<OUT2>]\n";
}

sub filter_fastq {
    my ($id_file, $fq1_file, $out1_file, $fq2_file, $out2_file) = @_;

    my %keep;
    open my $ID, $id_file or die "Cannot open ID file: $id_file\n";
    while (<$ID>) {
        chomp;
        next if /^#/;
        my @tmp = split(/\s+/);
        my ($cleaned_id) = $tmp[0] =~ /([^@]+)/; # 移除 "@" 符号
        $keep{$cleaned_id} = 1;
    }
    close($ID);

    process_fastq_file($fq1_file, $out1_file, \%keep);

    if (defined $fq2_file && defined $out2_file) {
        process_fastq_file($fq2_file, $out2_file, \%keep);
    }
}

sub process_fastq_file {
    my ($input_file, $output_file, $keep_ref) = @_;

    open my $FQ, "zcat $input_file |" or die "Cannot open input file: $input_file\n";
    open my $GZ, "| gzip >$output_file" or die "Cannot open output file: $output_file\n";

    my $fq_in  = Bio::SeqIO->new(-fh => $FQ, -format => 'fastq');
    my $fq_out = Bio::SeqIO->new(-fh => $GZ, -format => 'fastq');

    while (my $seq_obj = $fq_in->next_seq()) {
        my $id = $seq_obj->id;
        my ($cleaned_id) = $id =~ /([^@]+)/; # 移除 "@" 符号

        if (exists $keep_ref->{$cleaned_id}) {
            $fq_out->write_seq($seq_obj);
        }
    }

    close($FQ);
    close($GZ);
}
=cut


if (@ARGV == 3) {
    my ($id_file, $fq1_file, $out1_file) = @ARGV;

    filter_fastq($id_file, $fq1_file, $out1_file);

} elsif (@ARGV == 5) {
    my ($id_file, $fq1_file, $fq2_file, $out1_file, $out2_file) = @ARGV;

    filter_fastq($id_file, $fq1_file, $out1_file, $fq2_file, $out2_file);

} else {
    die "Usage: perl $0 <id> <fq1> [<fq2>] <OUT1> [<OUT2>]\n";
}

sub filter_fastq {
    my ($id_file, $fq1_file, $out1_file, $fq2_file, $out2_file) = @_;

    my %keep;
    open my $ID, $id_file or die "Cannot open ID file: $id_file\n";
    while (<$ID>) {
        chomp;
        next if /^#/;
        my @tmp = split(/\s+/);
        my ($cleaned_id) = $tmp[0] =~ /@([^@]+)/; # 移除 "@" 符号
        $keep{$cleaned_id} = 1;
    }
    close($ID);

    process_fastq_file($fq1_file, $out1_file, \%keep);

    if (defined $fq2_file && defined $out2_file) {
        process_fastq_file($fq2_file, $out2_file, \%keep);
    }
}

sub process_fastq_file {
    my ($input_file, $output_file, $keep_ref) = @_;

    open my $FQ, "zcat $input_file |" or die "Cannot open input file: $input_file\n";
    open my $GZ, "| gzip >$output_file" or die "Cannot open output file: $output_file\n";

    my $fq_in  = Bio::SeqIO->new(-fh => $FQ, -format => 'fastq');
    my $fq_out = Bio::SeqIO->new(-fh => $GZ, -format => 'fastq');

    while (my $seq_obj = $fq_in->next_seq()) {
        my $id = $seq_obj->id;
        my ($cleaned_id) = $id =~ /([^@]+)\//; # 移除 "@" 符号和 "/1"

        if (exists $keep_ref->{$cleaned_id}) {
            $fq_out->write_seq($seq_obj);
        }
    }

    close($FQ);
    close($GZ);
}
