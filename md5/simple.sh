#!/bin/bash

# Output file
outfile="md5sums.txt"

# Initialize or empty the output file
echo "" > $outfile

# Iterate over each file in the current directory and its subdirectories
find . -type f -exec md5sum {} \; >> $outfile













