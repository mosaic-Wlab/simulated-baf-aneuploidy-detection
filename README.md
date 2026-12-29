# Simulated BAF Data for Aneuploidy Detection

## Overview

This repository contains a simulation workflow for generating B-allele frequency (BAF) profiles representative of miscarriage samples across a range of biological and technical parameters.

The simulated data are used to evaluate the performance of aneuploidy detection methods under different simulated conditions, providing a framework for benchmarking method sensitivity and robustness.

## Objectives

- Simulate BAF profiles reflecting characteristics of miscarriage samples.
- Explore the effects of different biological and technical parameters on BAF distributions.
- Generate simulated datasets for benchmarking aneuploidy detection.
- Evaluate method performance across a range of simulated conditions.

## Usage

The workflow is developed in Snakemake 9.14.5, make sure to have this before running the pipeline.

### External software
For simulation of genotype of an offspring using two founders, [Pedigree Simulator](https://github.com/williamslab/ped-sim) was used. Clone this repository and compile using the instructions in the [Compiling](https://github.com/williamslab/ped-sim#compiling) section.
A genetic map file is required, follow instructions under [Map file](https://github.com/williamslab/ped-sim#map-file)

To configure the software to the workflow, change the path for the executable for Pedigree Simulator and genetic map in the config file in **config/config.yaml**.

### Running the workflow
The workflow is run through a bash script with:

```bash
bash run_sim_batches.sh
```

### Analysis of pipeline results
Separate from the workflow there is a R Markdown file containing the code for analyzing simulation results, this is still a work in progress.

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.
