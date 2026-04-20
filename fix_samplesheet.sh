#!/bin/bash

# Get the directory where FASTQ files are located
FASTQ_DIR="$1"

# If no directory provided, assume current data directory
if [ -z "$FASTQ_DIR" ]; then
    FASTQ_DIR="./data"
fi

# Get absolute path
FASTQ_DIR=$(readlink -f "$FASTQ_DIR")

# Output file
OUTPUT="data/samplesheet_corrected.tsv"

# Create header (tab-separated for .tsv)
echo -e "sampleID\tforwardReads\treverseReads" > "$OUTPUT"

# Find all R1 files, exclude Undetermined, sort them
find "$FASTQ_DIR" -name "*_R1_001.fastq.gz" ! -name "Undetermined*" | sort | while read r1_file; do
    # Get corresponding R2 file
    r2_file="${r1_file/_R1_001.fastq.gz/_R2_001.fastq.gz}"
    
    # Extract sample name from filename
    sample_name=$(basename "$r1_file" | sed 's/_R1_001.fastq.gz//')
    
    # Fix sample names that start with numbers by prepending 'S'
    if [[ $sample_name =~ ^[0-9] ]]; then
        sample_name="S${sample_name}"
    fi
    
    # Check if R2 exists
    if [ -f "$r2_file" ]; then
        echo -e "${sample_name}\t${r1_file}\t${r2_file}"
    else
        echo "Warning: Missing R2 for $r1_file" >&2
    fi
done >> "$OUTPUT"

echo "✓ Created corrected samplesheet: $OUTPUT"
echo "Number of samples: $(tail -n +2 "$OUTPUT" | wc -l)"