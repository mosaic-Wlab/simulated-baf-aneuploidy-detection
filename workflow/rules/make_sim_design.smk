checkpoint make_sim_design:
    output:
        sim_design = "results/sim_design/sim_design.csv"
    resources:
        runtime = 20,
        mem_mb = 8000
    conda: 
        "../envs/aneuploidy_calling.yaml"
    script:
        "../scripts/make_sim_design.py"
