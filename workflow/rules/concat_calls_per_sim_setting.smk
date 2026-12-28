rule chr_summary:
    input:
        infile='results/aneuploidy_calls_per_sim_setting/temp/simplified_silhouette/windows/{simulation_ID}.txt',
        chrom_len_file='resources/cum_length_hg18.txt'
    output:
        outfile=temp('results/aneuploidy_calls_per_sim_setting/temp/per_sim_call/{simulation_ID}_per_sim_calls.txt')
    params:
        sample_name='{simulation_ID}',
        gold_standard = 'results/sim_design/gold_standard.csv'
    conda:
        "../envs/silhouette.yaml"
    resources:
        mem_mb=250,
        runtime=10
    benchmark:
        "benchmarks/chr_summary/{simulation_ID}.tsv"
    script:
        "../scripts/chr_level_summary.R"

rule simulation_setting_summary:
    """
    Combine all replicate files from the same simulation setting into a single one
    """
    input:
        lambda wildcards: expand(
            "results/aneuploidy_calls_per_sim_setting/temp/per_sim_call/{simulation_ID}_per_sim_calls.txt",
            simulation_ID=[
            s for s in simulation_ids
            if s.rsplit("_rep", 1)[0] == wildcards.setting_ID
        ]
        )
    output:
        "results/aneuploidy_calls_per_sim_setting/{setting_ID}_per_setting_calls.txt"
    conda:
        "../envs/silhouette.yaml"
    resources:
        runtime=10,
        mem_mb=750
    benchmark:
        "benchmarks/simulation_setting_summary/{setting_ID}.tsv"
    run:
        import pandas as pd #had to add this line

        dfs = [pd.read_csv(f, sep="\t") for f in input]
        df_all = pd.concat(dfs, ignore_index=True)
        df_all.to_csv(output[0], sep="\t", index=False)

