#alpha and beta diversity with scikit-bio

from pathlib import Path
import pandas as pd
import numpy as np
from skbio.diversity import alpha_diversity, beta_diversity
from scipy.stats import kruskal
from skbio.stats.distance import permanova
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import seaborn as sns


# WORKING DIRECTORIES
input_dir = Path(input('Provide the full path for the "Taxonomy-Abundance_table.csv": '))
input_file = input_dir / "Taxonomy-Abundance_table.csv"
digest_stem = input_file.parents[4].name

output_dir = input_dir.parent.parent / "Diversity" 
output_dir.mkdir(parents=True, exist_ok=True)

mapping_dir = Path(input('Provide the full path for the "map2.txt" file: '))
mapping_file = mapping_dir / "map2.txt"

#barcode / treatment mapping
mapping_df = pd.read_csv(mapping_file, sep=r'\s+', header=None, 
                         names=['barcode','treatment'])
name_map = dict(zip(mapping_df['barcode'], mapping_df['treatment']))


# 1. load nanoasv taxonomy abundance result
df =  pd.read_csv(input_file) 

#combine phylum and class for new taxonomy label
df['Taxa_Label'] = df['Phylum'].astype(str) + ";" + df['Class'].astype(str)

#filter out rows containing Unknown and XXX in taxonomy label; case-insensitive
#~ is the "NOT" operator in pandas; | is the "OR" operator
df=df[~df['Taxa_Label'].str.contains('XXX|Unknown', case=False, na=False)]

#group by label and sum abundances (no duplicate/multiple classes)
#groupby() automatically makes Taxa_Label the index of new df 
df_collapsed = df.groupby('Taxa_Label').sum(numeric_only=True)

#discards further tax. classification and restructure df to start at abundance
abundance_counts = df_collapsed.loc[:, 'barcode01':]

#rename barcode --> treatment with map file
abundance_counts.rename(columns=name_map, inplace=True)

#transposes df to put treatments as rows instead of columns  
df_samples = abundance_counts.T 

abundance = df_samples.values.astype(int) #ensures skbio preferred format of raw counts 
treatments  = df_samples.index.tolist()


# 2. ********** alpha diversity - within sample ********** 
#EVENNESS
shannon = alpha_diversity('shannon', abundance, treatments) # relative abundance of taxa
#RICHNESS
observed_features = alpha_diversity('observed_features', abundance, treatments) #total number unique taxa (now columns) observed within sample
#summary
diversity = pd.DataFrame({
    	'shannon_index': shannon,
		'observed_features': observed_features
        }, index=treatments)


# 3. ********** beta diversity - between samples ********** 
bray_curtis = beta_diversity('braycurtis', abundance, treatments) #bray-curtis for its abundance-based dissimilarity
#shows relationships between shared species shared between two treatments


# 4. STATISTICAL TESTING (distance from control)
control_id = [name for name in treatments if 'full' in name][0]

#calculate distance for every treatment from Control
beta_dist_list = []
for t in treatments:
	dist = bray_curtis[control_id, t]
	beta_dist_list.append(dist)

diversity['bray_curtis_distance_from_control'] = beta_dist_list


# 5. OUTPUT
#file1 - summary of alpha metrics and specific distance from control
diversity.to_csv(output_dir / f"{digest_stem}_diversity_summary.csv")

#file2 - full matrix; square grid to represent raw distance between every possible pair of samples
bc_matrix = pd.DataFrame(bray_curtis.data, 
						 index=treatments, columns=treatments)
bc_matrix.to_csv(output_dir / f"{digest_stem}_full_beta_matrix.csv")


# 6. FIGURES

#plots 1 to 3
fig, axes = plt.subplots(1, 3, figsize = (18, 6), sharey=False)
plt.subplots_adjust(wspace=0.4)

bar_color = "skyblue"
metrics = ['observed_features', 'shannon_index','bray_curtis_distance_from_control']
y_labels = ['Observed ASVs', 'Shannon Index', 'Bray-Curtis Distance']
titles = ['Sample Richness', '⍺-Diversity', 'Shift from Control (treatment01_full)']

for i, metric in enumerate(metrics):
	sns.barplot(x=diversity.index, y=metric, data=diversity,
			 ax=axes[i], color=bar_color)
	
	axes[i].set_xticks(range(len(diversity.index)))
	axes[i].set_xticklabels(diversity.index, rotation=45, ha='right')
	axes[i].set_ylabel(y_labels[i])
	axes[i].set_title(titles[i])
	axes[i].set_xlabel("") #prevents 'None' under plots

fig.suptitle(f'{digest_stem}: Class-Level Diversity Summary', 
			 fontsize=16, fontweight='bold', y=1.05)
plt.savefig(output_dir / f"{digest_stem}_diversity_profile.svg",
			format='svg', bbox_inches='tight')
plt.close()

#plot4 - HEATMAP
sns.set_theme(style='white')

# *** CREATE CLUSTER MAP ***

#alphabetically sorts axes tick labels 
bc_matrix_sorted = bc_matrix.sort_index(axis=0).sort_index(axis=1) 
# changes NaN values to 1 to bypass clustering/visualization errors
bc_matrix_sorted = bc_matrix_sorted.fillna(1)

g = sns.clustermap(bc_matrix_sorted, 
				   cmap="YlGnBu", 
				   annot=False,
				   fmt=".2f",
				   annot_kws={'size': 9}, # sets font size for numbers inside heatmap
				   linewidths=.5,
				   row_cluster=True, #True: y-axis labels clustered by similarity; dendrogram on left side; False: y-axis labels sorted
				   col_cluster=True, #True: x-axis labels clustered by similarity; dendrogram on top; False: x-axis labels sorted
				   cbar_pos=(0.02, 0.4, 0.03, 0.3),
				   cbar_kws={'label': 'Bray-Curtis Distance'})

#heatmap positioning 
g.ax_heatmap.set_position([0.15, 0.18, 0.75, 0.65])

#colorbar (cbar)
g.ax_cbar.set_ylabel('Bray-Curtis Distance', fontweight='bold', fontsize=12)
plt.setp(g.ax_cbar.get_yticklabels(), fontweight='bold')

# dendrogram modifications
g.ax_row_dendrogram.set_visible(False) #hides left dendrogram
g.ax_col_dendrogram.set_position([0.15, 0.84, 0.75, 0.08])
# dendrogram line widths
for ax in [g.ax_col_dendrogram]:
	for line in ax.collections:
		line.set_linewidth(2)

# axes labels
plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right', 
		 fontweight='bold', fontsize=12)
plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0, 
		 fontweight='bold', fontsize=12)

# plot title
g.fig.suptitle(f'{digest_stem}: Class-Level β-Diversity', 
			   y=1.02, fontsize=18, fontweight='bold')

g.savefig(output_dir / f"{digest_stem}_beta_heatmap.svg", 
		  format='svg', bbox_inches='tight')
plt.close()


print(f"Diversity analysis and statistical testing complete. \nFind results in {output_dir}")