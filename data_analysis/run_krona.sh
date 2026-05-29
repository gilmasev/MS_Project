 #!/bin/bash

# this is a script to run Krona in one command


source /opt/Miniconda3/Miniconda3-py312_24.9.2-0-science/etc/profile.d/conda.sh

read -p 'Enter the DigestX/DigestX_analysis directory: ' base_dir


#1. define internal paths
input_dir="${base_dir}/krona_prepped"
output_dir="${base_dir}/Krona_result"
html_output="${output_dir}/krona_report.html"

#set experiment name 
exp_name=$(basename "$base_dir")


#2. run krona 
conda activate krona_env
if [ -d "$input_dir" ]; then
	mkdir -p "$output_dir"

	ktImportText "${input_dir}"/*.txt -o "$html_output" \
	-n "$exp_name" 
	
	echo "Krona done. Find results in $output_dir."

else 	
	echo "Error: Output directory $input_dir not found."

fi