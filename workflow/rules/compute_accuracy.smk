rule compute_accuracy:
    #Generate confusion and comparative matrices and accuracy summary for each simulation setting
    input:
        simulation_summary="results/aneuploidy_calls_per_sim_setting/temp/simplified_silhouette/summaries/per_simulation/simulation_summary_{setting_ID}.txt",
        gold_standard='results/sim_design/gold_standard.csv'
    output:
        accuracy_summary = "results/accuracies/simplified_silhouette/accuracy_summary_{setting_ID}.csv"
    conda:
        "../envs/silhouette.yaml"
    resources:
        mem_mb=750,
        runtime=20
    benchmark:
        "benchmarks/compute_accuracy/{setting_ID}.tsv"
    script:
        '../scripts/calc_accuracy.R'
