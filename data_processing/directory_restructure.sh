#!/bin/bash

#this is a pipeline to re-structure the fastq files after fastp to be compatible with running NanoASV 

#1. define source and destination directories
read -p "Provide full input path for fastp fastq files. " SOURCE_DIR
read -p "Provide full output path for experiment (location to run_NanoASV barcode directory). " DEST_DIR

# directory structure 
mkdir -p "${DEST_DIR}/run_NanoASV"

#2. configure nanoasv directory structure
count=1

for file in $(ls "$SOURCE_DIR"/*.fastq | sort); do
	BARCODE_NUM=$(printf "%02d" $count)	
	TARGET_DIR="$DEST_DIR/run_NanoASV/barcode${BARCODE_NUM}"
	
	mkdir -p "$TARGET_DIR"
	cp "$file" "$TARGET_DIR/"	
	
	echo "Moved $(basename "$file") to $TARGET_DIR"

	((count++))
done

echo "NanoASV directory structure achieved. Next step: Run NanoASV."


