from pathlib import Path
import pandas as pd 
import seaborn as sns
import matplotlib.pyplot as plt
import plotly.express as px


#************** dataframe **************
#1.  import taxonomy/abundance csv
input_dir = Path(input('Provide path for "Taxonomy-Abundance_table.csv": ').strip())
input_file = input_dir / "Taxonomy-Abundance_table.csv"

experiment_name = input_dir.parents[1].name #goes up two levels from CSV file location

mapping_path = Path(input('Provide path for "map2.txt": ').strip())
mapping_file = mapping_path / "map2.txt"

# define output path 
output_dir = input_dir.parent.parent / "bubbleplot"
output_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(input_file)


#2. create combined phylum/class label for y-axis; getting the values for these columns and combining them into one column called 'Taxa_label' 
df['Taxa_label'] = df['Phylum'].astype(str) + ";" + df['Class'].astype(str)


#3. define taxonomy ranks
taxonomy_ranks = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]


#4. drop the taxonomy rank columns
matrix_df = df.drop(columns=[col for col in taxonomy_ranks if col in df.columns]).set_index('Taxa_label')


#5. prepare heatmap matrix; sum abundances of unique phyla/class rows
matrix_df = matrix_df.fillna(0) #replace missing data with zeros
matrix_df = matrix_df.groupby(matrix_df.index).sum(numeric_only=True)


# standardization by relative abundance (prevents "blooming" taxa)
matrix_percentages = matrix_df.div(matrix_df.sum(axis=0), axis=1) * 100 # axis=0 sums total count for each column; .div ... axis=1 divides total sum by number of taxa


# apply z-score 
matrix_zscore = matrix_percentages.apply(lambda row: (row - row.mean()) / row.std() if row.std() > 0 else 0, axis=1)
        #apply. lambda allows modification of dataframes
        #axis=1 does this calculation across each row to compare treatments
        #calculating z score for each phyla;class per barcode
        #row.std() > 0 else 0 to account for divide by zero error


#************** bubble plot **************

#6. prepare data for bubbleplot to account for abundance within each treatment
#use relative abundance data and zscore data
percent_data = matrix_percentages.reset_index().melt(id_vars='Taxa_label', var_name='Barcode', value_name="Relative_Abundance_Percent")
bubble_data = matrix_zscore.reset_index().melt(id_vars='Taxa_label', var_name='Barcode', value_name='Z-score')


#7. add percentage column in bubble dataframe
bubble_data['Relative_Abundance_Percent'] = percent_data['Relative_Abundance_Percent']

#mapping to change column names; setup
mapping_df = pd.read_csv(mapping_file, sep=None, header=None, engine='python', names=['Barcode', 'Treatment'])
mapping_df['Barcode'] = mapping_df['Barcode'].astype(str).str.strip()
mapping_df['Treatment'] = mapping_df['Treatment'].astype(str).str.strip()
mapping_dict = dict(zip(mapping_df['Barcode'], mapping_df['Treatment']))

#renaming
bubble_data['Barcode'] = bubble_data['Barcode'].astype(str).str.strip().map(mapping_dict).fillna(bubble_data['Barcode'])

#account for NaN error
bubble_data['Relative_Abundance_Percent'] = bubble_data['Relative_Abundance_Percent'].fillna(0)
bubble_data['Z-score'] = bubble_data['Z-score'].fillna(0)

#save bubble plot to csv
bubble_data.to_csv(f"{output_dir}/bubbleplot.csv", index=False)


#8. create svg

#bubble_size_cap = 50
bubble_size_multiplier = 150 # for visibility; eg.  1% too small

def create_bubble_svg(data, filename):
	# define z-score max and limit for color center 
	current_v_limit = max(abs(data['Z-score'].min()), abs(data['Z-score'].max()))
	
	fig, ax = plt.subplots(figsize=(14,15))
	#capped_sizes = data['Relative_Abundance_Percent'].clip(upper=bubble_size_cap)
	
	scatter = ax.scatter(
		x=data['Barcode'], 
		y=data['Taxa_label'],
		s=data['Relative_Abundance_Percent'] * bubble_size_multiplier, 
		c=data['Z-score'],
		cmap="RdBu_r",
		vmin=-current_v_limit, #ensures 0 is center color
		vmax=current_v_limit,
		edgecolors='lightgray',
		linewidth=0.5
		)
	plt.xticks(rotation=45, ha='right')
	cb = plt.colorbar(scatter, label="Z-score")
	cb.outline.set_visible(False)

	plt.title(f"{experiment_name}: Taxonomy Abundance Bubble Heatmap\n", fontsize=18, 	fontweight='bold', pad=40) 
	plt.suptitle("z-score normalized (bubble color) and relative abundance (bubble size)", fontsize=11, y=0.91)

	plt.savefig(output_dir / filename, format="svg", bbox_inches="tight")
	plt.close()

#plot with unknown portion
create_bubble_svg(bubble_data, "bubbleplot_with_unknown.svg")

#plot WITHOUT unknown portion
exclude_labels = ["Unknown;Unknown", "XXX;XXX"]
bubble_data_filtered = bubble_data[~bubble_data['Taxa_label'].isin(exclude_labels)]
create_bubble_svg(bubble_data_filtered, "bubbleplot.svg")


#9. create html file
fig = px.scatter(
	bubble_data, 
	x="Barcode",
	y="Taxa_label",
	size="Relative_Abundance_Percent",
	color = "Z-score",
	color_continuous_scale="RdBu_r",
	color_continuous_midpoint=0,
	title=f"<b>{experiment_name} Taxonomy Abundance Bubble Heatmap</b><br><sup>z-score normalized and relative abundance</sup>",
	labels={'Z-score': 'Z-score', 'Relative_Abundance_Percent': 'Relative Abundance (%)', 'Barcode': 'Treatment'},
	height = 1000
	)
fig.update_layout(xaxis_tickangle=-45)
fig.write_html(f"{output_dir}/bubbleplot.html")


print(f"Find results in {output_dir}.")