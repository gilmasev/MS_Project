#!/bin/bash

#this is a script to run nanoasv in one command

# ensure script is inside a persistent terminal (tmux)
if [ -z "$TMUX" ]; then
	echo -e "Error: This script cannot run unless it's inside a 'tmux' persistent terminal \nThis will prevent broken pipes and stops when computer sleeps."
	echo "***** tmux quick guide *****"
	echo "1. 'tmux' starts tmux; can exit HPC at any time"
	echo "2. 'Ctrl+B' then 'D' to detach; run continues without risk of broken pipe, frees up terminal"
	echo "3. 'tmux attach' check on run"
	echo "4. 'exit' to exit tmux"
	exit 1 # stops script from continuing outside tmux
fi


# set up conda environment 
source /opt/Miniconda3/Miniconda3-py312_24.9.2-0-science/etc/profile.d/conda.sh
conda activate NanoASV


#1. ask user for directory paths
echo "Define input and output directories:"
read -p "Provide full path for Input files: " INPUT_PATH
read -p "Provide full path for Output files: " OUTPUT_PATH

echo "Removing temp/previous run files..."
rm -rf ./tmp_files/
rm -rf ./.snakemake/
rm -rf "${OUTPUT_PATH:?}/Results"


#ensure only one barcode01 file exists and is not empty
BARCODE01_FILE=$(ls "${INPUT_PATH}/barcode01"/*.fastq 2>/dev/null | head -n 1)


#2. calculate min length from barcode01/control
if [ -f "$BARCODE01_FILE" ]; then
	MIN_LEN=$(awk 'NR%4==2 {if(!min || length($0)<min) min=length($0)} END {print min}' "$BARCODE01_FILE")
else
	MIN_LEN=""
fi


#safety check
if [ -z "$MIN_LEN" ] || [ "$MIN_LEN" -eq 0 ]; then
	echo "Warning: Could not calculate min length from barcode01. Defaulting to 125."
	MIN_LEN=125
elif [ "$MIN_LEN" -lt 125 ]; then
	echo "Min length found in barcode01 is $MIN_LEN, which is under threshold: 125 bp. Script defaulting to MIN_LEN=125"
	MIN_LEN=125
else
	echo "Min length found in barcode01: $MIN_LEN. Using this as --minlength in NanoASV."
fi


#3. run nanoasv
NANO_EXEC="/scratch/home/galvarez/NanoASV/workflow/run.sh"
if [ ! -f "$NANO_EXEC" ]; then
	echo "Error: Cannot find $NANO_EXEC. Run 'run_nanoasv.sh' from '/scratch/home/galvarez/NanoASV/workflow.'"
	exit 1
fi

bash "$NANO_EXEC" --version

echo "Starting NanoASV on $INPUT_PATH..."

bash "$NANO_EXEC" \
	--num-process 16 \
	-d "$INPUT_PATH" \
	-o "$OUTPUT_PATH" \
	-q 7 \
	--minlength "$MIN_LEN" \
	--maxlength 2000 \
	--minab 2 \
	--notree 	


echo "NanoASV done. Find results in $OUTPUT_PATH."