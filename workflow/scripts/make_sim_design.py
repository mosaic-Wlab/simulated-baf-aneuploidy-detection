import pandas as pd
import numpy as np
from itertools import product
from scipy.stats import qmc

def make_factorial():
    # Parameters
    sampling_method = "factorial"

    mcc_fraction = np.linspace(0, 0.8, 10)
    mosaic_fraction = np.linspace(0, 0.5, 10)

    mosaic_change_type = ["loss", "gain"]
    base_ploidy = [1, 2, 3]
    segmental_length = np.linspace(0, 20, 10)
    segmental_change_type = ["loss", "gain"]
    replicates = 10

    sd_hom_values = np.linspace(0.01, 0.08, 10)

    noise_pairs = [
        (sd_hom, 2.5 * sd_hom)
        for sd_hom in sd_hom_values
    ]

    rows = []

    for (
        mcc,
        mosaic,
        seg_len,
        ploidy,
        mosaic_type,
        seg_type,
        (sd_hom, sd_het),
        rep
    ) in product(
        mcc_fraction,
        mosaic_fraction,
        segmental_length,
        base_ploidy,
        mosaic_change_type,
        segmental_change_type,
        noise_pairs,
        range(1, replicates + 1)
    ):

        simulation_id = (
            f"{sampling_method}_"
            f"mcc{mcc}"
            f"_mosaic_{mosaic_type}_{mosaic}"
            f"_segmental_{seg_type}_{seg_len}Kb"
            f"_sdhom{sd_hom:.3f}"
            f"_sdhet{sd_het:.3f}"
            f"_p{ploidy}"
            f"_rep{rep}"
        )

        setting_id = simulation_id.rsplit("_rep", 1)[0]

        rows.append({
            "simulation_ID": simulation_id,
            "setting_ID": setting_id,
            "mcc": mcc,
            "mosaic": mosaic,
            "mosaic_type": mosaic_type,
            "segmental_length": seg_len,
            "segmental_type": seg_type,
            "sd_hom": sd_hom,
            "sd_het": sd_het,
            "ploidy": ploidy,
            "rep": rep
        })

    return pd.DataFrame(rows)

def make_lhs():
    # sampling method
    sampling_method = "lhs"

    # Number of Latin Hypercube samples
    N = 1000

    # Fixed parameters
    mosaic_change_type = ["loss", "gain"]
    segmental_change_type = ["loss", "gain"]
    base_ploidy = [1, 2, 3]
    replicates = 10

    # Generate Latin Hypercube for the four continuous variables
    sampler = qmc.LatinHypercube(d=4, seed=42)
    lhs = sampler.random(N)

    rows = []

    for (
        row,
        ploidy,
        mosaic_type,
        seg_type,
        rep
    ) in product(
        lhs,
        base_ploidy,
        mosaic_change_type,
        segmental_change_type,
        range(1, replicates + 1)
    ):

        # Scale the LHS samples to parameter ranges
        mcc = row[0] * 0.8
        mosaic = row[1] * 0.5
        seg_len = row[2] * 20

        sd_hom = 0.01 + row[3] * (0.08 - 0.01)
        sd_het = 2.5 * sd_hom

        simulation_id = (
            f"{sampling_method}_"
            f"mcc{mcc:.3f}"
            f"_mosaic_{mosaic_type}_{mosaic:.3f}"
            f"_segmental_{seg_type}_{seg_len:.3f}Kb"
            f"_sdhom{sd_hom:.3f}"
            f"_sdhet{sd_het:.3f}"
            f"_p{ploidy}"
            f"_rep{rep}"
        )

        setting_id = simulation_id.rsplit("_rep", 1)[0]

        rows.append({
            "simulation_ID": simulation_id,
            "setting_ID": setting_id,
            "mcc": mcc,
            "mosaic": mosaic,
            "mosaic_type": mosaic_type,
            "segmental_length": seg_len,
            "segmental_type": seg_type,
            "sd_hom": sd_hom,
            "sd_het": sd_het,
            "ploidy": ploidy,
            "rep": rep
        })

    return pd.DataFrame(rows)

def make_ofat():
    # Sampling method
    sampling_method = "ofat"

    # Number of levels for each continuous parameter
    N = 10

    # Fixed parameters
    mosaic_change_type = ["loss", "gain"]
    segmental_change_type = ["loss", "gain"]
    base_ploidy = [1, 2, 3]
    replicates = 10

    # Generate evenly spaced parameter values
    mcc_values = np.linspace(0, 0.8, N)
    mosaic_values = np.linspace(0, 0.5, N)
    segmental_values = np.linspace(0, 20, N)
    sd_hom_values = np.linspace(0.01, 0.08, N)

    # Define the OFAT scenarios
    scenarios = []


    
    #Add baseline only once
    scenarios.append({
        "mcc": 0,
        "mosaic": 0,
        "mosaic_type": "gain",
        "segmental_length": 0,
        "segmental_type": "gain",
        "sd_hom": 0.01
    })

    # Vary MCC; keep all other parameters at minimum
    for mcc in mcc_values[1:]:
        scenarios.append({
            "mcc": mcc,
            "mosaic": 0,
            "mosaic_type": "gain",
            "segmental_length": 0,
            "segmental_type": "gain",
            "sd_hom": 0.01
        })

    # Vary mosaicism; keep all other parameters at minimum
    for mosaic_type in mosaic_change_type:
        for mosaic in mosaic_values[1:]:
            scenarios.append({
                "mcc": 0,
                "mosaic": mosaic,
                "mosaic_type": mosaic_type,
                "segmental_length": 0,
                "segmental_type": "gain",
                "sd_hom": 0.01
            })

    # Vary segmental change; keep all other parameters at minimum
    for seg_type in segmental_change_type:
        for seg_len in segmental_values[1:]:
            scenarios.append({
                "mcc": 0,
                "mosaic": 0,
                "mosaic_type": "gain",
                "segmental_length": seg_len,
                "segmental_type": seg_type,
                "sd_hom": 0.01
            })

    # Vary SD hom; keep all other parameters at minimum
    for sd_hom in sd_hom_values[1:]:
        scenarios.append({
            "mcc": 0,
            "mosaic": 0,
            "mosaic_type": "gain",
            "segmental_length": 0,
            "segmental_type": "gain",
            "sd_hom": sd_hom
        })

    rows = []

    for scenario, ploidy, rep in product(
        scenarios,
        base_ploidy,
        range(1, replicates + 1)
    ):

        mcc = scenario["mcc"]
        mosaic = scenario["mosaic"]
        mosaic_type = scenario["mosaic_type"]
        seg_len = scenario["segmental_length"]
        seg_type = scenario["segmental_type"]
        sd_hom = scenario["sd_hom"]

        sd_het = 2.5 * sd_hom

        simulation_id = (
            f"{sampling_method}_"
            f"mcc{mcc:.3f}"
            f"_mosaic_{mosaic_type}_{mosaic:.3f}"
            f"_segmental_{seg_type}_{seg_len:.3f}Kb"
            f"_sdhom{sd_hom:.3f}"
            f"_sdhet{sd_het:.3f}"
            f"_p{ploidy}"
            f"_rep{rep}"
        )

        setting_id = simulation_id.rsplit("_rep", 1)[0]

        rows.append({
            "simulation_ID": simulation_id,
            "setting_ID": setting_id,
            "mcc": mcc,
            "mosaic": mosaic,
            "mosaic_type": mosaic_type,
            "segmental_length": seg_len,
            "segmental_type": seg_type,
            "sd_hom": sd_hom,
            "sd_het": sd_het,
            "ploidy": ploidy,
            "rep": rep
        })

    return pd.DataFrame(rows)

factorial = make_factorial()
lhs = make_lhs()
ofat = make_ofat()

simulation_table = pd.concat([factorial, lhs, ofat], ignore_index=True)

# separate simulations into batches of 2000
batch_size = 2000

simulation_table["batch"] = (
    simulation_table.index // batch_size
)

simulation_table.to_csv(snakemake.output.sim_design)
