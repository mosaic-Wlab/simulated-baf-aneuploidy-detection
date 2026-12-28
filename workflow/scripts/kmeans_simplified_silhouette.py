###### packages ######

#print("SCRIPT START", flush=True)

import pandas as pd
import numpy as np
from sklearn.metrics import silhouette_score
from sklearn.cluster import KMeans

#print("IMPORTS DONE", flush=True)

###### def #######
def simplified_silhouette(df, data_col, label_col):
    df = df.copy()
    centroids = df.groupby(label_col)[data_col].mean() # Group those that are in the same cluster and calculate the mean of their values

    df.loc[:, 'own_centroid'] = df.groupby(label_col)[data_col].transform('mean') # create a new column with the mean of the cluster to which each point belongs
    # a_i: distance to own centroid
    df.loc[:, 'a_i'] = np.abs(df[data_col] - df['own_centroid']) # create a new column with the absolute distance between the point and the mean of its cluster 
    

    # Create matrix of distances to all centroids
    centroid_values = centroids.values # array with centroid values (the means calculated before)
    centroid_labels = centroids.index.values # array with centroid labels (name of the cluster to which each centroid belongs)

    # For each point, calculate distance to all centroids
    distances = np.abs(df[data_col].values[:, np.newaxis] - centroid_values[np.newaxis, :]) 
    # Create boolean mask for own cluster
    own_cluster_mask = df[label_col].values[:, np.newaxis] == centroid_labels[np.newaxis, :] 

    # Set own cluster distance to infinity and find minimum
    distances_masked = np.where(own_cluster_mask, np.inf, distances) # distance to own centroid = infinity
    # b_i: distance to nearest other centroid
    df.loc[:, 'b_i'] = np.min(distances_masked, axis=1) 
    

    # Calculate silhouette scores
    ## If b_i > a_i --> the point is closer to its own cluster than to the nearest other cluster.
    ## This indicates accurate clustering, and the silhouette value will be close to 1.

    ## If a_i > b_i --> the point is closer to the nearest other cluster than to its own cluster.
    ## This indicates poor clustering, and the silhouette value will be negative.

    ## If a_i == b_i --> the point is equidistant from its own cluster and the nearest other cluster.
    ## In this case, the silhouette value is 0, meaning the point lies between clusters.

    max_ab = np.maximum(df['a_i'], df['b_i'])
    df.loc[:, 'silhouette'] = np.where(max_ab == 0, 0, (df['b_i'] - df['a_i']) / max_ab)

    return df['silhouette'].mean()

###### params ######
infile = snakemake.input.parquet
outfile = snakemake.output.outfile
simulation_ID= snakemake.wildcards.simulation_ID

###### Code ######

#print("READING PARQUET", flush=True)
dc = pd.read_parquet(infile)
#print("PARQUET READ", flush=True)

baf_col= 'BAF' + simulation_ID
df_list= list()

df = dc.copy()
chrom = int(df['Name'].iloc[0]) # Had to change to 'Name' from 'Chr'

for window_id, df_win in df.groupby('window'):
    arm = df_win['arm'].iloc[0]
    window = window_id
    nSNPxwindows = df_win['nSNPxwindows'].iloc[0]
    start_windows = df_win['start_windows'].iloc[0]
    end_windows = df_win['end_windows'].iloc[0]

    perc_edges = df_win.loc[((df_win[baf_col] > 0.9) | (df_win[baf_col] < 0.1))].shape[0] / df_win.shape[0]
    if perc_edges> 0.2:
        if chrom== 24:
            if perc_edges> 0.6:
                ploidy = 1
                best_k= 2
                best_silhouette= np.nan
            else:
                ploidy= 404
                best_k= 404
                best_silhouette= 404
        else:
            X= df_win[['BAF' + simulation_ID]]
            max_clusters = min(5,df_win[baf_col].nunique())
            K= range(2,max_clusters)
            silhouette_scores = list()

            for k in K:
                centroids= np.linspace(start=0, stop=1, num= k).reshape(k,1)
                kmeans = KMeans(n_clusters=k, random_state=0, init=centroids, n_init =1)
                df_win['labels'] = kmeans.fit_predict(X)
                score= simplified_silhouette(df_win, baf_col, 'labels')
                silhouette_scores.append(score)
            best_silhouette = np.max(silhouette_scores)
            best_k= K[np.argmax(silhouette_scores)]  # return the index of the maximum silhouette score, which corresponds to the best number of clusters
            ploidy= best_k - 1
    else:
        ploidy= 404
        best_k= 404
        best_silhouette= 404
 #   print(f'Chromosome {chrom}: best number of clusters = {best_k}, s = {best_silhouette}')
    best_k_df= pd.DataFrame({
        'simulation_ID': [simulation_ID], 
        'CHR': [chrom], 
        'arm': [arm], 
        'window': [window],
        'nSNPxwindows': [nSNPxwindows], 
        'start_windows':[start_windows],
        'end_windows': [end_windows],
        'peak_positions': [ploidy]})
    df_list.append(best_k_df)

all_data= pd.concat(df_list)
all_data['peak_positions'] = np.where(
    all_data.peak_positions == 1, 99, 
    np.where(all_data.peak_positions == 2, 66,
    np.where(all_data.peak_positions == 4, 44,
    np.where(all_data.peak_positions == 3, 0.33,
    np.where(all_data.peak_positions >= 5, 11, np.nan)))))  

all_data.to_csv(outfile, sep= '\t', header= True, index= False)

###### Meaning of codes ######
# 404 = noisy
# 99  = LOH
# 66  = disomy
# 44  = tetrasomy (het)
# 11  = complex
# 0.33 = trisomy
# tunable thresholds inside each condition



