# fasta and OTU ID abundance summary
'''fastqc doesnt work on fasta files (duh) so this gives a short summary of the 
unknown_clusters.fasta file per barcode:

number of reads, min/max read lengths, and read length distribution histogram

also, matches OTU ID (from fasta) with which barcodes they appear in (tsv), 
their abundance number, etc.
'''

import pandas as pd
import os
import matplotlib.pyplot as plt
import base64
from io import BytesIO


# set up experiment directories
input_dir = input('Provide path for "Consensus_seq_OTU.fasta" and "unknown_clusters.tsv": ').strip()
map_dir = input('Provide path for "map2.txt": ').strip()
map_dir = os.path.join(map_dir, "map2.txt")

output_dir = os.path.join(os.path.dirname(os.path.dirname(input_dir)), "unknown_clusters_summary")

if not os.path.exists(output_dir):
	os.makedirs(output_dir)

# mapping
name_map = {}
with open(map_dir, 'r') as m:
	for line in m:
		parts = line.strip().split()
		if len(parts) >= 2:
			name_map[parts[0]] = parts[1]

experiment_name = os.path.basename(os.path.dirname(os.path.dirname(input_dir)))


#1. load fasta and tsv file
fasta_file = os.path.join(input_dir, "Consensus_seq_OTU.fasta")
tsv_file = os.path.join(input_dir, "unknown_clusters.tsv")

df = pd.read_csv(tsv_file, sep = '\t')


#2. parse fasta file into dictionary
fasta_sequences = {}
current_id = None

with open(fasta_file, 'r') as f:
        for line in f:
                line = line.strip()
                
               	if line.startswith(">"):
                        current_id = line[1:].split()[0]
                        fasta_sequences[current_id] = ""
                elif current_id: #prevents crash on empty lines
                        fasta_sequences[current_id] += line


#3. process barcodes
barcodes = [c for c in df.columns if c.startswith('barcode')]
summary_data = []


#4. prepare html file
html_content = f"""
	<html>
	<head>
		<title>NanoASV {experiment_name} Unknown Consensus Clusters by Barcode Summary</title>
		<style>
			body {{
				font-family: "DejaVu Sans", Verdana, Arial, sans-serif;
				padding: 40px;
				line-height:1.6;
				color: #333;
			}}
			h1 {{ color: #2c3e50; border-bottom: 2px solid #eee; }}
			h2 {{ margin-top: 40px; color: #34495e; }}
			hr {{ border: 0; border-top: 1px solid #eee; margin: 20px 0; }}
		</style>
	</head>
	<body>
		<h1>Experiment: {experiment_name}</h1>
"""
		

for barcode in barcodes:
	display_name = name_map.get(barcode, barcode)
	
        # matches OTU ID (fasta) to # of OTU ID occurences per barcode (tsv)
	relevant_otus = df[df[barcode] > 0]['#OTU ID'].astype(str).tolist()
	barcode_lengths = []
	output_fasta = os.path.join(output_dir, f"{display_name}_Consensus_seq_OTU.fasta")
        
	with open(output_fasta, 'w') as out_f:
		for otu in relevant_otus :
			if otu in fasta_sequences: 
				seq = fasta_sequences[otu]
				out_f.write(f">{otu}\n{seq}\n")
				barcode_lengths.append(len(seq))
                                
	if barcode_lengths:
		num_reads = df[barcode].sum()
		min_len = min(barcode_lengths)
		max_len = max(barcode_lengths)
                
                #create read length distribution histogram
		plt.figure(figsize=(6,4))
		plt.hist(barcode_lengths, bins=20, color='skyblue', edgecolor='lightgrey', linewidth=0.5)
		plt.title(f"Read length distribution - {display_name}")
		plt.xlabel("Length (bp)")
		plt.ylabel("Frequency")
        
       	        #save plot to base64 for HTML embedding
		tmpfile = BytesIO()
		plt.savefig(tmpfile, format='png', bbox_inches='tight')
		encoded = base64.b64encode(tmpfile.getvalue()).decode('utf-8')
		plt.close()
                
                #add to html
		html_content += f"<h2>{display_name}</h2>"
		html_content += f"<ul><li><b>Number of Reads:</b> {num_reads}</li>"
		html_content += f"<li><b>Read Length Range: </b> {min_len} - {max_len} bp</li></ul>"
		html_content += f'<img src="data:image/png;base64,{encoded}"><br><hr>'
html_content += "</body></html>"


#5. execute html report
html_path = os.path.join(output_dir, "unknown_clusters_barcode_summary.html")
with open(html_path, "w") as f:
	f.write(html_content)


print(f'"Consensus_seq_OTU.fasta" has been summarized. Find output in {output_dir}')