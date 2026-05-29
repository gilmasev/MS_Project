#!/bin/bash

# This is a shell pipeline to process raw Digest experiment fastq.gz files; unzip and merge them by barcode and perform fastqc 

# by Gilma Sevilla

shopt -s nullglob
source /opt/Miniconda3/Miniconda3-py312_24.9.2-0-science/etc/profile.d/conda.sh


# WORKING DIRECTORIES
read -p "Enter the full path of the Digest raw files input directory: " INPUT_DIR
MAP_FILE="${INPUT_DIR}/map1.txt"
OUTPUT_DIR="${INPUT_DIR}/merged_raw"


# SAFETY CHECK
if [ ! -d "$INPUT_DIR" ]; then
	echo "Error: Directory '$INPUT_DIR' is not found."
	exit 1
fi

if [ ! -f "$MAP_FILE" ]; then
	echo "Error: Could not find 'map1.txt' inside '$INPUT_DIR'."
	exit 1
fi


# DIRECTORY STRUCTURE
mkdir -p "$OUTPUT_DIR/merged_raw_fastqc_results"
mkdir -p "$OUTPUT_DIR/merged_raw_multiqc_results"


#1. uncompress fastq.gz files 

# loop through every directory that starts with 'barcode'
# renaming files to treatment instead of barcode to avoid confusion with NanoASV dir structure 

while read -r barcode treatment || [ -n "$barcode" ]; do
	[[ -z "$barcode" || "$barcode" =~ ^# ]] && continue
	
	MATCHED_DIRS=(${INPUT_DIR}/raw_files/${barcode}*)
	BARCODE_PATH="${MATCHED_DIRS[0]}"

	if [ -d "$BARCODE_PATH" ]; then
		FILES=("${BARCODE_PATH}"/*.f*q*)
		if [ ${#FILES[@]} -gt 0 ]; then
			echo "Found: $(basename "$BARCODE_PATH"). Concatenating: $barcode -> $treatment."
			zcat -f "${FILES[@]}" > "${OUTPUT_DIR}/raw_${treatment}.fastq"
		else
			echo "Error: No fastq files found in $BARCODE_PATH."

		fi
	else
		echo "Error: No directory matching ${barcode}* found in ${INPUT_DIR}/raw_files."
	fi

done < "$MAP_FILE"


#2. fastqc
conda activate fastqc_env
hash -r

FASTQ_FILES=("$OUTPUT_DIR"/raw_*.fastq)

if [ ${#FASTQ_FILES[@]} -gt 0 ]; then
	echo "Starting FastQC on ${#FASTQ_FILES[@]} files..."
	
	for fq in "${FASTQ_FILES[@]}"; do
		echo "Running FastQC on: $(basename "$fq")"
		fastqc "$fq" -o "$OUTPUT_DIR/merged_raw_fastqc_results"
	done

	multiqc "$OUTPUT_DIR/merged_raw_fastqc_results" -o "$OUTPUT_DIR/merged_raw_multiqc_results" --force
	echo "FastQC/MultiQC reports saved to $OUTPUT_DIR."

else
	echo "Error: No merged .fastq files were found. FastQC failed."
	exit 1
fi