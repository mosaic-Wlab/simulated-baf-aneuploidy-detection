
rule transform_into_parquet:
    input:
        infile = 'results/generated_baf_files/{simulation_ID}.csv',
        centromere_file='resources/cen_hg18.txt'
    output:
        parquet = temp('results/aneuploidy_calls_per_sim_setting/temp/parquet/{simulation_ID}.parquet')
    conda:
        "../envs/aneuploidy_calling.yaml"
    resources:
        mem_mb=350,
        runtime=10,
    benchmark:
        "benchmarks/parquet/{simulation_ID}.tsv"
    script:
        '../scripts/transform_into_parquet.py'
