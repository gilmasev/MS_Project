#modify HOMD reference fasta to be compatible with NanoASV

import os

tax_table = "/scratch/home/galvarez/NanoASV/resources/eHOMD/HOMD_taxon_table.txt"
fasta_input = "/scratch/home/galvarez/NanoASV/resources/eHOMD/HOMD_16S_rRNA_RefSeq_V15.23.p9.fasta"
fasta_output = "/scratch/home/galvarez/NanoASV/resources/eHOMD/NanoASV_HOMD_16S_rRNA_RefSeq_V15.23.p9.fasta"

def build_taxa_map(table_path):
	# parses taxa table like dictionary
	mapping = {}
	with open(table_path, 'r') as f:
		f.readline()
		f.readline()

		for line in f:
			cols = line.strip().split('\t')
			if len(cols) < 8: continue
		
			raw_id = cols[0].strip()
			hmt_id = raw_id if "HMT-" in raw_id else f"HMT-{raw_id}"
	
			tax_list = [c.replace(" ", "_") for c in cols[1:7]]
			species_clean = cols[7].strip().replace(" ", "_")
			tax_list.append(species_clean)	

			taxonomy_base = ';'.join(tax_list)

			while ";;" in taxonomy_base:
				taxonomy_base = taxonomy_base.replace(";;", ";Unclassified;")
		
			species_comment = cols[7].strip()
	
			lineage = f"{taxonomy_base} {species_comment}"
			
			mapping[hmt_id] = lineage
	return mapping


def fix_fasta(input_f, output_f, tax_map):
	with open(input_f, 'r') as f_in, open(output_f, 'w', newline='\n') as f_out:
		for line in f_in:
			clean_line = line.strip()
			if not clean_line: continue

			if line.startswith(">"):
				parts = clean_line.split('|')
				seq_id = parts[0].replace(">", "").strip()

				hmt_key = next((p.strip() for p in parts if "HMT-" in p), None)

				if hmt_key and hmt_key in tax_map:
					full_header = f">{seq_id} {tax_map[hmt_key]}"
				else:
					full_header = f">{seq_id} Unclassified_Bacteria"

				f_out.write(full_header + "\n")
			else:
				dna_seq = clean_line
				rna_seq = dna_seq.replace("T", "U").replace("t","u")
				f_out.write(rna_seq + "\n")


if __name__ == "__main__":
	print("Loading eHOMD Taxonomy Map...")
	taxonomy_map = build_taxa_map(tax_table)

	print("Converting FASTA to RNA-SILVA FASTA format")
	fix_fasta(fasta_input, fasta_output, taxonomy_map)

	print(f"Conversion finished. Fasta file is in: {fasta_output}")
	


