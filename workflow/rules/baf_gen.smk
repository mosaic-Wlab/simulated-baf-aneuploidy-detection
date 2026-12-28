rule generate_baf:
    input:
        genotype="results/sample_genotype_generation/processed_data/chr22_HG00119_HG00120_genotypes_with_child_filtered.csv"
    output:
        "results/generated_baf_files/"
            "{sampling_method}_mcc{mcc_fraction}_mosaic_{mosaic_change_type}_{mosaic_fraction}_"
            "segmental_{segmental_change_type}_{segmental_length}Kb_"
            "sdhom{sd_hom}_sdhet{sd_het}_p{base_ploidy}_rep{replicate}.csv"
    resources:
        runtime = 10,
        mem_mb = 250
    benchmark:
        "benchmarks/generate_baf/"
        "{sampling_method}_mcc{mcc_fraction}_mosaic_{mosaic_change_type}_{mosaic_fraction}_"
        "segmental_{segmental_change_type}_{segmental_length}Kb_"
        "sdhom{sd_hom}_sdhet{sd_het}_p{base_ploidy}_rep{replicate}.tsv"
    params:
        simulation_id = lambda wildcards: f"{wildcards.sampling_method}_mcc{wildcards.mcc_fraction}_mosaic_{wildcards.mosaic_change_type}_{wildcards.mosaic_fraction}_segmental_{wildcards.segmental_change_type}_{wildcards.segmental_length}Kb_sdhom{wildcards.sd_hom}_sdhet{wildcards.sd_het}_p{wildcards.base_ploidy}_rep{wildcards.replicate}",
        fam="results/sample_genotype_generation/ped-sim_out/chr1-22_X_HG00119_HG00120_genotypes_with_child-everyone.fam"
    conda:
        "../envs/aneuploidy_calling.yaml"
    script:
        "../scripts/baf_gen.R"
