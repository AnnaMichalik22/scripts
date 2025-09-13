#!/bin/bash

# Validate input
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 input_fasta_file output_folder"
    exit 1
fi

input="$1"
output_dir="$2"

# Check if file exists
if [ ! -f "$input" ]; then
    echo "Error: File '$input' not found."
    exit 2
fi

# Create output directory
mkdir -p "$output_dir"

# Split FASTA file
awk -v outdir="$output_dir" '
  /^>/ {
    if (file) close(file);
    name = substr($1, 2);
    gsub(/[^a-zA-Z0-9_.-]/, "_", name);
    file = outdir "/" name ".fasta";
  }
  {
    print >> file
  }
' "$input"
