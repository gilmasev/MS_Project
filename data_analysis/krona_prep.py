# this python script modifies the Taxonomy-abundance_table.csv for Krona visualization 


import pandas as pd
import sys
import os


#1. set input and output paths
input_dir = input('Enter the DigestX/DigestX_analysis directory: ').strip()
mapping_dir = input('Enter the "map2.txt" directory: ').strip()

input_file = os.path.join(input_dir, "Results", "CSV", "Taxonomy-Abundance_table.csv")
mapping_file = os.path.join(mapping_dir, "map2.txt")
output_dir = os.path.join(input_dir, "krona_prepped")

# ensure output dir exists
if not os.path.exists(output_dir):
	os.makedirs(output_dir)

#ensure files exist is in the dir provided
if not os.path.isfile(input_file):
	print(f"Error: could not find {input_file}")
	exit(1)

if not os.path.isfile(mapping_file):
	print(f"Error: could not find {mapping_file}")
	exit(1)


#2. create dataframe 
df = pd.read_csv(input_file)
print(f"Loaded {len(df)} taxa. Keeping all entries (including unknowns).")

# load mapping 
mapping_df = pd.read_csv(mapping_file, sep=r'\s+', header=None, names=['barcode', 'treatment'])
barcode_dict = dict(zip(mapping_df['barcode'], mapping_df['treatment']))

# rename columns ('barcode' -> 'treatment')
df.rename(columns=barcode_dict, inplace=True)


#4. define taxonomy ranks
taxonomy_ranks = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]

#5. loop df to find columns that match 
treatment_names = list(barcode_dict.values())

for col in df.columns:
	if col in treatment_names:
		sample_df = df[df[col] > 0].copy()
		if not sample_df.empty:
			krona_prepped = sample_df[[col] + taxonomy_ranks]

			output_name = os.path.join(output_dir, f"{col}_krona.txt")
	
			krona_prepped.to_csv(output_name, sep="\t", header=False, index=False)
			print(f"Created {output_name} with {len(krona_prepped)} taxa.")
		else:
			print(f"Skipping {col}: No taxa found associated with this treatment.")


print("\nBarcode files are ready for Krona visualization.")