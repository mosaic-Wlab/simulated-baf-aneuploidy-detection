###### packages ######
import pandas as pd
import numpy as np

###### params ######
infile = snakemake.input.infile
centromere_file = snakemake.input.centromere_file
simulation_ID = snakemake.wildcards.simulation_ID
outfile = snakemake.output.parquet

######  code  ######

# Set dataframes and rename columns

df = pd.read_csv(infile, sep=",", header=0)
col_to_rename = [c for c in df.columns if c.endswith('.B.Allele.Freq')]
if col_to_rename: # if exist at least one column to rename
    df = df.rename(columns={col_to_rename[0]: 'BAF' + simulation_ID})

df = df.loc[np.isfinite(df['BAF' + simulation_ID]), :] ##!
df= df.rename(columns={
   "Name":"rsid",
   "Chr":"Name",
   "Position":"Coor",
})
d = df[['Name', 'Coor', 'rsid', 'BAF' + simulation_ID]]
d['Name'] = d['Name'].astype(str)

c = pd.read_csv(centromere_file, sep=r'\s+', engine='python')
c['chrom'] = c['chrom'].astype(str)


# Merge d and c = dc
dc = pd.merge(d, c, left_on='Name', right_on='chrom', how='left')
dc = dc.sort_values(['Name', 'Coor']).reset_index(drop=True)
dc = dc.drop(columns=['chrom'])

# Split by arms and centromere
window_min_snp = 50
window_size = 1_000_000

conditions = [
    dc['Coor'] < dc['start'],
    dc['Coor'] > dc['end'],
    dc['Coor'].between(dc['start'], dc['end'])
]
choices = ['p', 'q', 'centromere']
dc['arm'] = np.select(conditions, choices, default='unknown')
dc = dc[dc['arm'] != 'centromere']

# Divide into windows
dc['window'] = np.where(
    dc['Name'] == '24',
    1,
    np.floor((dc['Coor'] - dc.groupby(['Name', 'arm'])['Coor'].transform('min')) / 1e6) + 1
)

# New columns
dc['nSNPxwindows'] = dc.groupby(['Name', 'arm', 'window']).transform('size')
dc['start_windows'] = dc.groupby(['Name', 'arm', 'window'])['Coor'].transform('min')
dc['end_windows']   = dc.groupby(['Name', 'arm', 'window'])['Coor'].transform('max')

# Filter windows with enough SNPs
dc = dc[dc['nSNPxwindows'] >= window_min_snp]

# Save parquet 
dc.to_parquet(outfile)

