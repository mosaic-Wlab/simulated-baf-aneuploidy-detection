rule simplified_silhouette:
    'Use k-means and simplified silhouette.'
    input:
        parquet='results/aneuploidy_calls_per_sim_setting/temp/parquet/{simulation_ID}.parquet'
    output:
        outfile=temp('results/aneuploidy_calls_per_sim_setting/temp/simplified_silhouette/windows/{simulation_ID}.txt')
    conda:
        "../envs/silhouette.yaml"
    resources:
        mem_mb=500,
        runtime=10
    benchmark:
        "benchmarks/aneuploidy_calling/{simulation_ID}.tsv"
    script:
        '../scripts/kmeans_simplified_silhouette.py'
