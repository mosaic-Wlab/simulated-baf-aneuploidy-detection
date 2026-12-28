rule concat_accuracies:
    input:
        accuracies = expand("results/accuracies/simplified_silhouette/accuracy_summary_{setting_ID}.csv", setting_ID = setting_ids)
    output:
        concat_accuracies = "results/accuracies/concat_accuracies.csv"
    conda:
        "../envs/silhouette.yaml"
    script:
        '../scripts/concat_accuracies.R'

rule cleanup_accuracies:
    input:
        concat_accuracies="results/accuracies/concat_accuracies.csv",
        accuracies=expand(
            "results/accuracies/simplified_silhouette/accuracy_summary_{setting_ID}.csv",
            setting_ID=setting_ids
        )
    output:
        touch("results/accuracies/.accuracies_cleaned")
    shell:
        """
        rm {input.accuracies}
        """
