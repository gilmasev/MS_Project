#!/bin/bash

# This is a shell pipeline to further process raw Digest experiment files after data_processing1.sh
# for each barcode/treatment adapter ends are trimmed with porechop and splits sequence by length thresholds with fastp, and perform fastqc/multiqc
# by Gilma Sevilla


read -p "Provide full input path for Digestx_raw fastq files. " INPUT_DIR
read -p "Provide full output path for porechop and fastp. " OUTPUT_DIR

source /opt/Miniconda3/Miniconda3-py312_24.9.2-0-science/etc/profile.d/conda.sh


#directory structure
mkdir -p "${OUTPUT_DIR}/porechop"
mkdir -p "${OUTPUT_DIR}/porechop/porechop_fastqc_results"
mkdir -p "${OUTPUT_DIR}/porechop/porechop_multiqc_results"
mkdir -p "${OUTPUT_DIR}/fastp"
mkdir -p "${OUTPUT_DIR}/fastp/fastp_fastqc_results"
mkdir -p "${OUTPUT_DIR}/fastp/fastp_multiqc_results"


#3. porechop
conda activate porechop_env

for file in "${INPUT_DIR}/merged_raw/raw_"*.fastq; do
	sample=$(basename "$file" .fastq | sed 's/^raw_//')
	
	porechop -i "$file" -o "${OUTPUT_DIR}/porechop/${sample}_chopped.fastq" \
		--adapter_threshold 90 --middle_threshold 90 --min_split_read_size 55 --extra_end_trim 1 --threads 16

done


#4. fastqc after porechop
conda activate fastqc_env

if ls "${OUTPUT_DIR}/porechop/"*.fastq >/dev/null 2>&1; then
	echo "Files found in porechop directory. Starting QC."
	fastqc "${OUTPUT_DIR}/porechop"/*.fastq -o "${OUTPUT_DIR}/porechop/porechop_fastqc_results"
	multiqc "${OUTPUT_DIR}/porechop/porechop_fastqc_results" -o "${OUTPUT_DIR}/porechop/porechop_multiqc_results"

else
	echo "Error: No .fastq files found in ${OUTPUT_DIR}/porechop/"
	exit 1
fi	


#5. fastp
conda activate fastp_env

# determine min read length in treatment01 (control)
min_length=$(awk 'NR%4==2 {if(!min || length($0)<min) min=length($0)} END {print min}' "${OUTPUT_DIR}/porechop/treatment01_chopped.fastq")
echo "Minimum read length from control (treatment01) is: $min_length"


for file in "${OUTPUT_DIR}/porechop"/*_chopped.fastq; do
	sample=$(basename "$file" _chopped.fastq) #removes raw so the following code works	

	#assign thresholds for treatments
	case $sample in
		"treatment01")
			cp "$file" "${OUTPUT_DIR}/fastp/${sample}_full.fastq"
			continue ;;
		"treatment02") threshold=939 ;;
		"treatment03") threshold=739 ;;
		"treatment04"|"treatment05"|"treatment06") threshold=1013 ;;
		"treatment07") threshold=965 ;;
		*) echo "Unknown treatment $sample, skipping."; continue ;;
	esac

	echo "Splitting $sample at ${threshold} and setting max read length at 2000bp."


	# large fragments
	fastp -i "$file" -o "${OUTPUT_DIR}/fastp/${sample}_gt${threshold}.fastq" \
		-q 7 --length_required $threshold --length_limit 2000 \
		-A -G \
		-h "${OUTPUT_DIR}/fastp/${sample}_gt${threshold}.html" -j /dev/null

	# small fragments
	limit=$((threshold - 1))
	fastp -i "$file" -o "${OUTPUT_DIR}/fastp/${sample}_lt${threshold}.fastq" \
		-q 7 --length_limit $limit --length_required $min_length \
		-A -G \
		-h "${OUTPUT_DIR}/fastp/${sample}_lt${threshold}.html" -j "${OUTPUT_DIR}/fastp/${sample}.json"

done


#6. fastqc after fastp
conda activate fastqc_env

if ls "${OUTPUT_DIR}/fastp/"*.fastq >/dev/null 2>&1; then
	echo "Files found in fastp directory. Starting FastQC."
	fastqc "${OUTPUT_DIR}/fastp/"*.fastq -o "${OUTPUT_DIR}/fastp/fastp_fastqc_results"
	multiqc "${OUTPUT_DIR}/fastp/fastp_fastqc_results" -o "${OUTPUT_DIR}/fastp/fastp_multiqc_results"

else
	echo "Error: No .fastq files found in ${OUTPUT_DIR}/fastp/"
	exit 1
fi


echo "All porechop adapter trimming, fastp splitting, and FastQC/MultiQC is done."
