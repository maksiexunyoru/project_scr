import sys
import vcf

input_file = sys.argv[1]
output_file = sys.argv[2]
parents = sys.argv[3].split(',')

def find_best_match(name, samples):
    best_match = None
    best_score = 0
    for sample in samples:
        score = sum(1 for a, b in zip(name, sample) if a == b)
        if score > best_score:
            best_match = sample
            best_score = score
    return best_match

# Read the VCF file
vcf_reader = vcf.Reader(open(input_file, 'r'))
samples = vcf_reader.samples

# Find the parent sample names in the VCF file
parent1_name = find_best_match(parents[0], samples)
parent2_name = find_best_match(parents[1], samples)

# Filter the records with different genotypes between the parents
diff_records = []
for record in vcf_reader:
    parent1_gt = record.genotype(parent1_name).gt_bases
    parent2_gt = record.genotype(parent2_name).gt_bases
    if parent1_gt != parent2_gt:
        diff_records.append(record)

# Write the output to a new VCF file
with open(output_file, 'w') as f:
    vcf_writer = vcf.Writer(f, vcf_reader)
    for record in diff_records:
        vcf_writer.write_record(record)
