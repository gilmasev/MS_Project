### San José State University MS Project Thesis 
by Gilma Sevilla (Spring 2026)

# Combining CRISPR and NanoASV to Uncover the Rare Bacterial Communities of the Human Oral Microbiome

**Background:** <br>Pathogenic bacteria in the human oral microbiome (HOM) are associated with poor oral health and diseases beyond the oral cavity, like cardiovascular disease and Alzheimer's disease. Thus, it is important to understand the complete biodiversity of the HOM. However, the HOM is dominated by a handful of bacterial phyla that occupy 94% of the  taxonomic composition. Due to the limitations of current next generation sequencing technologies, the remaining 6% of bacteria are not detected or are detected in low quantities, which makes it difficult to draw conclusions from. 

**Purpose:** <br>The goal of this project is to validate CRISPR-Cas9 as a viable tool to diminish the highly abundant phyla of the HOM to enrich the rare, less abundant groups. To achieve this I expanded on the [NanoASV](https://github.com/ImagoXV/NanoASV) 16S/18S SSU rRNA processing pipeline specialized for Oxford Nanopore Technologies (ONT) long sequences to compare the differences in biodiversity among different CRISPR-Cas9 treatments.

___

**Methods:** <br>The scripts I generated are in the two following directories: 
```
data_processing
├── data_processing1.sh
├── data_processing2.sh
└── directory_restructure.sh
data_analysis
├── bubbleplot.py
├── diversity.py
├── krona_prep.py
├── run_krona.sh
├── run_nanoasv.sh
└── unknown_clusters_summary.py
```
<br>
The scripts should be run in this order:

___
#### `/data_processing`
1. `data_processing1.sh` - concatenates raw ONT fastq files based on barcode (CRISPR treatment) and performs FastQC
2. `data_processing2.sh` - performs adapter trimming with [Porechop](https://github.com/rrwick/Porechop), read filtering by size with [fastp](https://github.com/OpenGene/fastp), and performs FastQC.
    -  *Porechop settings*
        ```
        porechop -i "$file" -o "${OUTPUT_DIR}/porechop/${sample}_chopped.fastq" \
		--adapter_threshold 90 --middle_threshold 90 --min_split_read_size 55 --extra_end_trim 1 --threads 16
        ```
   - *fastp settings*
   <br>full-size (large, undigested) fragments
        ```
        fastp -i "$file" -o "${OUTPUT_DIR}/fastp/${sample}_gt${threshold}.fastq" \
		-q 7 --length_required $threshold --length_limit 2000 \
		-A -G \
		-h "${OUTPUT_DIR}/fastp/${sample}_gt${threshold}.html" -j /dev/null
        ```
        digested (small) fragments
        ```
        fastp -i "$file" -o "${OUTPUT_DIR}/fastp/${sample}_lt${threshold}.fastq" \
		-q 7 --length_limit $limit --length_required $min_length \
		-A -G \
		-h "${OUTPUT_DIR}/fastp/${sample}_lt${threshold}.html" -j "${OUTPUT_DIR}/fastp/${sample}.json"
        ```
        fastp thresholds <br>(note: treatment01 is the control, which did not receive the CRISPR-Cas9 treatment, so it was not included in fastp filtering.)
        ```
        "treatment01")
			cp "$file" "${OUTPUT_DIR}/fastp/${sample}_full.fastq"
			continue ;;
	    "treatment02") threshold=939 ;;
		"treatment03") threshold=739 ;;
		"treatment04"|"treatment05"|"treatment06") threshold=1013 ;;
		"treatment07") threshold=965 ;;
        ```
3. `directory_restructure.sh` - restructures the output from `data_processing2.sh` to integrate NanoASV.
#### `/data_analysis`
4. `run_nanoasv.sh` - runs NanoASV.
    - *NanoASV settings*
    ```
    bash "$NANO_EXEC" \
	--num-process 16 \
	-d "$INPUT_PATH" \
	-o "$OUTPUT_PATH" \
	-q 7 \
	--minlength "$MIN_LEN" \
	--maxlength 2000 \
	--minab 2 \
	--notree 
    ```
5. `krona_prep.py` - restructures the taxonomy abundance table output from NanoASV to integrate Krona pie chart visualization.
6. `run_krona.sh` - runs Krona and outputs an interactive .html file to view the taxonomy proportions in each sample.
7. `bubbleplot.py` - generates an interactive  .html and static .svg file to compare taxonomic abundance at the Class level within sample and across treatments.
8. `diversity.py` - generates .html and .svg files to visualize alpha and beta diversity differences among treatments.
9. `unknown_clusters_summary.py` - summarizes count and ASV characteristics from the unknown clusters output from NanoASV. Unknown clusters are those ASVs that did not have a match in the provided database ([SILVA 138.2 SSU Ref](https://www.arb-silva.de/arb-files)).

<br>

___

**Results:**
- Krona
See the interactive pie chart for Digest experiment #7 [here](.
- Bubble plot
- Diversity
- Unknown Clusters Summary