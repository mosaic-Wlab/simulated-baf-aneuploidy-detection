rule create_gold_standard:
    input:
        sim_design="results/sim_design/sim_design.csv"
    output:
        'results/sim_design/gold_standard.csv'
    conda:
        "../envs/silhouette.yaml"
    resources:
        mem_mb=8000,
        runtime=40
    script:
        "../scripts/create_gold_standard.R"
