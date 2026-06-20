### San José State University MS Project Thesis 
by Gilma Sevilla (Spring 2026)

<br>

# Combining CRISPR and NanoASV to Uncover the Rare Bacterial Communities of the Human Oral Microbiome
<small>[Complete thesis manuscript](https://docs.google.com/document/d/1JbFwgAG1FIVaA3yitWxyMA_e9BprRa6AInvM5fab-eo/edit?usp=sharing)</small>

<br>

**Background:** <br>Pathogenic bacteria in the human oral microbiome (HOM) are associated with poor oral health and diseases beyond the oral cavity, like cardiovascular disease and Alzheimer's disease. Others have symbiotic relationships with human hosts. Thus, it is important to understand the complete biodiversity of the HOM. However, the HOM is dominated by six bacterial phyla that occupy 94% (Bacillota = 33.9%, Pseudomonadota = 18.0%, Bacteroidota = 15.9%, Actinomycetota = 15.1%, Spirochaetota = 6.4%, Fusobacteriota = 4.7%) of the  taxonomic composition. 
<br><br>Due to the limitations of current next generation sequencing technologies, the remaining 6% of bacteria are not detected or are detected in such low quantities, which makes it impossible or difficult to draw conclusions from. 

<br>![phyla_pie](docs/phyla_piechart.png)
<br><small>Adapted from data by (Escapa et al., 2018), the most recent publication of a Human Oral Microbiome Database update.</small>

<br>

**Purpose:** <br>The goal of this project is to validate CRISPR-Cas9 as a viable tool to diminish the highly abundant phyla of the HOM to enrich the rare, less abundant groups in the sequencing space. To achieve this I expanded on the [NanoASV 16S/18S SSU rRNA processing pipeline](https://github.com/ImagoXV/NanoASV)  specialized for Oxford Nanopore Technologies (ONT) long sequences to compare the  differences in biodiversity and efficiency enrichment amongst CRISPR-Cas9 treatments.

<br>

___

**Results:**
- *Krona pie chart* 
<br>See the [mulit-layered taxonomy pie chart for the experiment named Digest 7](https://gilmasev.github.io/MS_Project/results/krona_report.html).

- *Bubble plot*
<br>![Digest7_bubbleplot](results/bubbleplot.png)

- *Diversity*
<br>![Digest7_alpha-diversity](results/Digest7_diversity_profile.svg)
<br>![Digest7_beta-diversity](results/Digest7_beta_heatmap.svg)

- *Unknown Clusters Summary*
<br>![Digest7_unknown_clusters](results/unknown_clusters_barcode_summary.png)

<br>

___

**Conclusions:**
<br>The most successful CRISPR-Cas9 treatment in diminishing highly abundant phyla of the HOM was treatment04 (see bubble plot above). Treatment04 targeted the Bacillota, Pseudomonadota, and Bacteroidota phyla via guide RNAs in combination with the CRISPR-Cas9 system for targeted digestion. 
<br>
<br>The most abundant phylum in the HOM, Bacillota, takes up 64% of the sequencing space in the control (treatment01_full) of this experiment. In treatment04, Bacillota is reduced to 25% of the sequencing space, a 39% reduction. As a result, less common phyla are enriched in the sequencing space. 
<br>
<br>A novel phylum, Deinococcota, is treatment-specific, meaning it was only observed in this treatment04, and not in the control or in the other treatments. Species within the Deinococcota phylum,  such as *Deinococcus radiodurans*, is a beneficial bacterium on that lives on human skin and inhibits the colonization of the opportunistic and infectious pathogen, *Staphylococcus aureus*. 

Based on the biodiversity analysis, treatment04 also had the highest richness and alpha diversity. This means that at the class level more taxa were identified in treatment04 than any other treatment. Moreover, the high alpha diversity indicates the taxa are more evenly distributed than other treatments. For example, the control has a alpha diversity index of approximately 1.5 meanwhile treatment04 has an alpha index above 1.75. This means classes in the control dominate the sequencing space whereas in treatment04, they are more evenly distributed. In the beta diversity analysis, the control and treatment04 clustered together, but they showed a 0.6 Bray-Curtis distance, meaning the species composition is slightly different among the two treatments.

Finally, the unknown clusters were only observed in the control of this experiment but not in the CRISPR treatments. We hypothesize this is due to the higher number of large fragments isolated in this experiment as a result of using highly size-specific beads (BioDynami) during the library preparation step. 

<small>Note, the analysis was based on the large, or full-length, fragments isolated from each treatment because they provide the highest coverage for reference database alignment. See fastp data processing in Methods section.</small>

<br>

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
6. `run_krona.sh` - runs [Krona](https://github.com/marbl/Krona) and outputs an interactive .html file to view the taxonomy proportions in each sample.
7. `bubbleplot.py` - generates an interactive  .html and static .svg file to compare taxonomic abundance at the Class level within sample and across treatments.
8. `diversity.py` - generates .html and .svg files to visualize alpha and beta diversity differences among treatments.
9. `unknown_clusters_summary.py` - summarizes count and ASV characteristics from the unknown clusters output from NanoASV. Unknown clusters are those ASVs that did not have a match in the provided database ([SILVA 138.2 SSU Ref](https://www.arb-silva.de/arb-files)).

<br>

___

**Citations**
<br>

Cousson, A., Mahé, F., Guyet, U., Razafimahafaly, D., & Bernard, L. (2025). NanoASV: A snakemake workflow for reproducible field-based Nanopore full-length 16S metabarcoding amplicon data analysis. Bioinformatics, 41(3), btaf089. https://doi.org/10.1093/bioinformatics/btaf089 

Wick, R. R., Judd, L. M., Gorrie, C. L., & Holt, K. E. (2017). Completing bacterial genome assemblies with multiplex MinION sequencing. Microbial Genomics, 3(10), e000132. https://doi.org/10.1099/mgen.0.000132 

Chen, S., Zhou, Y., Chen, Y., & Gu, J. (2018). fastp: An ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884–i890. https://doi.org/10.1093/bioinformatics/bty560 

Ondov, B. D., Bergman, N. H., & Phillippy, A. M. (2011). Interactive metagenomic visualization in a Web browser. BMC Bioinformatics, 12(1), 385. https://doi.org/10.1186/1471-2105-12-385 

Quast, C., Pruesse, E., Yilmaz, P., Gerken, J., Schweer, T., Yarza, P., Peplies, J., & Glöckner, F. O. (2013). The SILVA ribosomal RNA gene database project: Improved data processing and web-based tools. https://dx.doi.org/10.1093/nar/gks1219 
