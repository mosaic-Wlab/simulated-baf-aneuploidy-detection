library(data.table)
library(digest)

make_seed <- function(x) {
	  hash <- digest(x, algo = "xxhash32", serialize = FALSE)
  value <- strtoi(hash, base = 16L)

    if (is.na(value)) {
	        value <- strtoi(substr(hash, 1, 7), base = 16L)
    }

    value
}

sample_baf_beta <- function(
    expected_hom_baf,
    expected_het_baf,
    w_hom,
    w_het,
    sd_hom,
    sd_het
) {
    n <- length(expected_hom_baf)

    observed_hom_baf <- rep(NA_real_, n)
    observed_het_baf <- rep(NA_real_, n)

    # sample homozygous BAF values from a beta distribution with the specified standard deviation ---------------------
    # Calculate alpha for the homozygous beta distribution
    var_hom <- sd_hom^2

    # solve for realroots of the cubic polynomial to find alpha_hom
    roots <- Re(polyroot(c(
        2 * var_hom,
        5 * var_hom - 1,
        4 * var_hom,
        var_hom
    )))

    # select the positive root as alpha_hom
    alpha_hom <- max(roots[roots > 0])

    is_hom <- !is.na(expected_hom_baf)

    # sample BAF values for homozygous genotypes from a beta distribution with the calculated alpha_hom
    observed_hom_baf[is_hom] <- rbeta(
        sum(is_hom),
        shape1 = 1,
        shape2 = alpha_hom
    )

    # sample heterozygous BAF values from a beta distribution with the specified standard deviation ---------------------
    var_het <- sd_het^2

    is_het <- !is.na(expected_het_baf)
    
    # calculate the scaling factor for the heterozygous beta distribution
    scaling_factor <- ((expected_het_baf[is_het] * (1 - expected_het_baf[is_het])) / var_het) - 1

    # calculate alpha and beta parameters for the heterozygous beta distribution
    alpha_het <- expected_het_baf[is_het] * scaling_factor
    beta_het <- (1 - expected_het_baf[is_het]) * scaling_factor

    # sample BAF values for heterozygous genotypes from a beta distribution with the calculated alpha_het and beta_het
    observed_het_baf[is_het] <- rbeta(
        sum(is_het),
        shape1 = alpha_het,
        shape2 = beta_het
    )

    # Combine the contributions from homozygous and heterozygous genotypes based on their weights ---------------------
    hom_contribution <- numeric(n)
    het_contribution <- numeric(n)

    use_hom <- !is.na(w_hom) & w_hom > 0
    use_het <- !is.na(w_het) & w_het > 0

    hom_contribution[use_hom] <-
        w_hom[use_hom] * observed_hom_baf[use_hom]

    het_contribution[use_het] <-
        w_het[use_het] * observed_het_baf[use_het]

    observed_baf <- hom_contribution + het_contribution

    no_contribution <- !use_hom & !use_het
    observed_baf[no_contribution] <- NA_real_

    observed_baf
}

prep_trio_data <- function(
    genotype_data,
    fam_file
) {
    # load .fam file
    trio_fam <- fread(fam_file)

    # assign standard .fam column names
    setnames(
        trio_fam,
        c("FID", "IID", "PID", "MID", "SEX", "PHENO")
    )

    # identify child
    child_row <- trio_fam[PID != "0" & MID != "0"]

    # get maternal and paternal IDs for the child
    maternal_id <- child_row$MID[1]
    paternal_id <- child_row$PID[1]

    # child genotype column names in genotype table
    child_id <- child_row$IID

    # construct output table
    output_dt <- genotype_data[, c(
        list(
            CHROM = CHROM,
            POS = POS,
            child_genotype = get(child_id),
            maternal_genotype = get(maternal_id),
            paternal_genotype = get(paternal_id)
        )
    )]
}

# simulate child genotypes based on user input
simulate_genotype <- function(
    trio_genotype_prep,
    base_ploidy,
    segmental_length,
    segmental_change_type
) {
    trio_adjusted_genotype_df <- copy(trio_genotype_prep)

    # initialize variable for kept haplotype for base_ploidy = 1 case
    keep_hap <- NA_integer_

    # adjust ploidy ----------------------------------------------------------------------------------
    if (base_ploidy == 1) {

        # all replicates keep the same haplotype
	set.seed(sim_setting_seed)
        # choose which haplotype to keep (1 = left, 2 = right)
        keep_hap <- sample(1:2, 1)

        # save original child genotype before altering child_genotype column
        trio_adjusted_genotype_df[, original_child_genotype := child_genotype]

        trio_adjusted_genotype_df[, child_genotype := sapply(child_genotype, function(gt) {
            alleles <- strsplit(gt, "\\|")[[1]]
            alleles[keep_hap]
        })]

    } else if (base_ploidy == 2) {

        # keep original, no change
        trio_adjusted_genotype_df[, child_genotype := child_genotype]

    } else if (base_ploidy == 3) {
        # sample one of the haplotypes and add to the diploid base to create a triploidy, all replicates gain same haplotype
        extra_hap <- sample(1:2, 1)

        trio_adjusted_genotype_df[, child_genotype := vapply(
            child_genotype,
            function(gt) {
                alleles <- strsplit(gt, "\\|")[[1]]
                paste(c(alleles, alleles[extra_hap]), collapse = "|")
            },
            character(1)
        )]
    }

    # include segmental change ------------------------------------------------------------------------
    segment_length_mp <- segmental_length * 1e6

    # randomize location of the segment, independent of SNP markers and purely by position, all replicated have same location of segmental change
    segment_start <- sample(
        seq(
            min(trio_adjusted_genotype_df$POS),
            max(trio_adjusted_genotype_df$POS) - segment_length_mp
        ),
        1
    )

    segment_end <- segment_start + segment_length_mp

    in_segment <-
        trio_adjusted_genotype_df$POS >= segment_start &
        trio_adjusted_genotype_df$POS <= segment_end

    # select affect haplotype, all replicates have same affected haplotype
    if (base_ploidy == 1) {
	affected_haplotype <- 1
    } else if (base_ploidy == 2) {
        affected_haplotype <- sample(c(1,2),1) 
    } else if (base_ploidy == 3) {
        affected_haplotype <- sample(c(1,2,3),1)
    }

    # handle segmental gain
    if (segmental_change_type == "gain") {
        trio_adjusted_genotype_df[in_segment,
            child_genotype := sapply(
                child_genotype,
                function(gt){

                    alleles <- strsplit(gt,"\\|")[[1]]

                    if (base_ploidy == 1) {
                        # Select the haplotype that was NOT retained, otherwise we get a copy-neutral loss of heterozygosity
                        affected_haplotype <- if (keep_hap == 1) 2 else 1

                        # select the haplotype that was lost when the base_ploidy = 1 was created
                        original_alleles <- strsplit(original_child_genotype, "\\|")[[1]]
                        gained_haplotype <- original_alleles[affected_haplotype]
                    } else {
                        gained_haplotype <- alleles[affected_haplotype]
                    }

                    paste(
                        c(
                            alleles,
                            gained_haplotype
                        ),
                        collapse="|"
                    )

                }
            )
        ]

    }     

    # handle segmental loss
    if (segmental_change_type == "loss") {
        trio_adjusted_genotype_df[in_segment,
            child_genotype := sapply(
                child_genotype,
                function(gt){

                    if (base_ploidy == 1) {
                        # if ploidy is 1, set NA to indicate absence of alleles
                        NA_character_

                    } else {
                        alleles <- strsplit(gt,"\\|")[[1]]

                        alleles <- alleles[-affected_haplotype]

                        paste(
                            alleles,
                            collapse="|"
                        )
                    }
                }
            )
        ]

    }

    # return generated gentype + the kept haplotype (for mosaic gain case when base_ploidy = 1, to regain heterozygosity)
    return(list(
        genotype_df = trio_adjusted_genotype_df,
        keep_hap = keep_hap
    ))
}

simulate_baf_from_genotype <- function(
    trio_genotype,
    keep_hap,
    base_ploidy,
    sd_het,
    sd_hom,
    mcc_fraction,
    mosaic_fraction,
    mosaic_change_type,
    simulation_id
) {
    trio_genotype <- copy(trio_genotype)

    # simulate BAF values based on child genotype, maternal cell contamination, and mosaicism
    trio_genotype_simulated_baf <- trio_genotype[, BAF := {
        # Calculate the expected BAF for the child based on the genotype and ploidy --------------------------

        # indexes for valid genotypes, can be NA when base_ploidy = 1 + segmental loss 
        valid_alleles <- !is.na(child_genotype)

        n <- length(child_genotype)

        # Full-length vectors
        expected_child_baf <- rep(NA_real_, n)
        child_num_b <- rep(NA_integer_, n)
        child_ploidy <- rep(0L, n)

        # Calculate only for valid genotypes, rest is NA
        child_alleles <- strsplit(
            child_genotype[valid_alleles],
            "\\|"
        )

        # calculate the number of "1" in the genotype for each position
        child_num_b[valid_alleles] <- vapply(
            child_alleles,
            function(a) sum(a == "1"),
            integer(1)
        )

        # count the length of the split alleles, so how many alleles are present for each position
        child_ploidy[valid_alleles] <- vapply(
            child_alleles,
            length,
            integer(1)
        )

        # calculate the B-allele frequency at each marker
        expected_child_baf[valid_alleles] <-
            child_num_b[valid_alleles] /
            child_ploidy[valid_alleles]

        # apply maternal cell contamination if selected -----------------------------------------------------
        if (mcc_fraction != 0) {

            maternal_alleles <- strsplit(maternal_genotype, "\\|")

            # calculate B-allele frequency for each marker in the mother (no missingness in maternal genotype -> no "valid alleles" needed)
            maternal_num_b <- vapply(
                maternal_alleles,
                function(a) sum(a == "1"),
                integer(1)
            )

            # calculate number of alleles -> maternal ploidy
            maternal_ploidy <- vapply(
                maternal_alleles,
                length,
                integer(1)
            )
            expected_maternal_baf <- maternal_num_b / maternal_ploidy

        } else {
            expected_maternal_baf <- rep(NA_real_, length(maternal_genotype))   # default to NA if no contamination, so it doesn't affect the final BAF when mixed
        }

        # apply mosaicism if selected --------------------------------------------------------
        if (mosaic_fraction != 0) {

            # create the mosaic genotype, either loss or gain of a haplotype
            mosaic_genotype <- sapply(child_genotype, function(gt) {
                # for case where base_ploidy = 1 + segmental loss, keep nullisomic region positions as NA  
                if (is.na(gt)) {
                    return(NA_character_)
                }

                alleles <- strsplit(gt, "\\|")[[1]]

                # sample affected haplotype for mosaic cell population, same for all replicates
                if (base_ploidy == 1) {
                    # if base ploidy is 1, we will always remove the only haplotype present, so affected_hap is always 1
                    affected_hap <- 1
                } else if (base_ploidy == 2) {
                    affected_hap <- sample(c(1,2),1)    
                } else if (base_ploidy == 3) {
                    affected_hap <- sample(c(1,2,3),1)
                } 

                # handle mosaic loss case, remove a haplotype. Nullisomic genotype if base_ploidy = 1 and mosaic loss -> genotype set to NA
                if (mosaic_change_type == "loss") {

                    if (base_ploidy == 1) {
                        # if base ploidy is 1, we will remove the only haplotype present, so the mosaic genotype will be NA
                        return(NA_character_)
                    } else {
                        # remove one chromosome
                        alleles <- alleles[-affected_hap]

                    }

                # handle mosaic gain case
                } else if (mosaic_change_type == "gain") {

                    # if base ploidy = 1, we will duplicate the other haplotype, which was removed from the original diploid genotype, to regain heterozygosity
                    if (base_ploidy == 1) {
                        affected_hap <- if (keep_hap == 1) 2 else 1

                        original_alleles <- strsplit(original_child_genotype, "\\|")[[1]]

                        gained_haplotype <- original_alleles[affected_hap]
                    } else {
                        gained_haplotype <- alleles[affected_hap]
                    }

                    # duplicate one chromosome
                    alleles <- c(alleles, gained_haplotype)
                }

                paste(alleles, collapse="|")
            })

            # define valid mosaic alleles, to handle base_ploidy = 1 and mosaic loss -> nullisomy in mosaic cells
            valid_mosaic_alleles <- !is.na(mosaic_genotype)

            # Full-length vectors
            expected_mosaic_baf <- rep(NA_real_, n)
            mosaic_num_b <- rep(NA_integer_, n)
            mosaic_ploidy <- rep(0L, n) # set to 0 if no genotypes in mosaic cells

            mosaic_alleles <- strsplit(
                mosaic_genotype[valid_mosaic_alleles],
                "\\|"
            )

            # calculate the number of "1" in the genotype for each position
            mosaic_num_b[valid_mosaic_alleles] <- vapply(
                mosaic_alleles,
                function(a) sum(a == "1"),
                integer(1)
            )

            # count the length of the split alleles, so how many alleles are present for each position -> ploidy
            mosaic_ploidy[valid_mosaic_alleles] <- vapply(
                mosaic_alleles,
                length,
                integer(1)
            )

            # calculate expected B-allele frequency for each position
            expected_mosaic_baf[valid_mosaic_alleles] <-
            mosaic_num_b[valid_mosaic_alleles] /
            mosaic_ploidy[valid_mosaic_alleles]

        } else {
            expected_mosaic_baf <- rep(NA_real_, n)   # default to NA if no mosaicism, so it doesn't affect the final BAF when mixed
        }

        # mix original and mosaic BAF based on mosaic fraction =====================================================================

        # no contribution from mosaisicm if nullisomic, at mosaic fraction 1 whole chromosome becomes nullisomic
        if (base_ploidy == 1 && mosaic_change_type == "loss" && mosaic_fraction != 1) {
            mosaic_fraction <- 0
        }

        # Initialise component classifications, in case either mosaicism or mcc is selected, these need to be defined
        mosaicism_is_het <- rep(FALSE, length(child_genotype))
        mosaicism_is_hom <- rep(FALSE, length(child_genotype))
        maternal_is_het <- rep(FALSE, length(child_genotype))
        maternal_is_hom <- rep(FALSE, length(child_genotype))

        # classify genotypes ---------------------------------------------------------------------------
        # classify child genotypes
        child_valid <- !is.na(child_genotype)

        child_is_hom <- child_valid & (
            child_num_b == 0 | child_num_b == child_ploidy
        )

        child_is_het <- child_valid &
            child_num_b > 0 &
            child_num_b < child_ploidy

        # classify maternal genotypes
        if (mcc_fraction != 0) {
            maternal_is_hom  <- maternal_num_b == 0 | maternal_num_b == maternal_ploidy
            maternal_is_het  <- maternal_num_b > 0 & maternal_num_b < maternal_ploidy
        }
        
        # classify mosaic genotypes
        if (mosaic_fraction != 0) {
            mosaic_valid <- !is.na(mosaic_genotype)

            mosaicism_is_hom <- mosaic_valid & (
                mosaic_num_b == 0 |
                mosaic_num_b == mosaic_ploidy
            )

            mosaicism_is_het <- mosaic_valid &
                mosaic_num_b > 0 &
                mosaic_num_b < mosaic_ploidy
        }

        # calculate weights --------------------------------------------------------------------------------

        # define weights for each cell population
        w_child  <- (1 - mcc_fraction) * (1 - mosaic_fraction)
        w_mosaic <- (1 - mcc_fraction) * mosaic_fraction
        w_mother <- mcc_fraction

        # define weights for the heterogegous and homogenous contributions at each genotype marker
        w_het <- w_child * as.numeric(child_is_het) +
            w_mosaic * as.numeric(mosaicism_is_het) +
            w_mother * as.numeric(maternal_is_het)

        w_hom <- w_child * as.numeric(child_is_hom) +
            w_mosaic * as.numeric(mosaicism_is_hom) +
            w_mother * as.numeric(maternal_is_hom)

        # calculate homozygous and heterozygous B-allele frequency contributions at each genotype marker ---------------------------

        # all vectors should have same length
        n <- length(child_genotype)

        # calculate expected heterozygous baf from all contributions -----------------------
        het_baf_child <- rep(NA_real_, n)
        het_baf_mosaic <- rep(NA_real_, n)
        het_baf_maternal <- rep(NA_real_, n)

        # flip expected B-allele frequencies across 0.5 to go from [0, 1] to [0, 0.5]. This in order to correctly merge
        # all homozygous and all heterozygous contributions into a combined BAF value for each of them
        het_baf_child[child_is_het] <- pmin(expected_child_baf[child_is_het], 1 - expected_child_baf[child_is_het])
        het_baf_mosaic[mosaicism_is_het] <- pmin(expected_mosaic_baf[mosaicism_is_het], 1 - expected_mosaic_baf[mosaicism_is_het])
        het_baf_maternal[maternal_is_het] <- pmin(expected_maternal_baf[maternal_is_het], 1 - expected_maternal_baf[maternal_is_het])
        
        # weighted sum of the expected BAF contributions from heterozygous components for each position
        weighted_het_baf_sum <-
            w_child * ifelse(is.na(het_baf_child), 0, het_baf_child) +
            w_mosaic * ifelse(is.na(het_baf_mosaic), 0, het_baf_mosaic) +
            w_mother * ifelse(is.na(het_baf_maternal), 0, het_baf_maternal)

        expected_avg_het_baf <- rep(NA_real_, n)

        # Only cell types with a heterozygous genotype contribute
        has_het_contribution <- w_het > 0

        # We need account that we can have both homozygous and heterozygous genotypes are a position. The total weight (w_child + w_mosaic + w_mother = 1)
        # needs to be scaled with w_het to get the part of the total weight represention the heterozygous genotypes
        expected_avg_het_baf[has_het_contribution] <-
            weighted_het_baf_sum[has_het_contribution] /
            w_het[has_het_contribution]

        # calculate the weighted expected homozygous BAF -----------------------------------
        hom_baf_child <- rep(NA_real_, n)
        hom_baf_mosaic <- rep(NA_real_, n)
        hom_baf_maternal <- rep(NA_real_, n)

        # flip expected B-allele frequencies across 0.5 to go from [0, 1] to [0, 0.5]. This in order to correctly merge
        # all homozygous and all heterozygous contributions into a combined BAF value for each of them
        hom_baf_child[child_is_hom] <- pmin(expected_child_baf[child_is_hom], 1 - expected_child_baf[child_is_hom])
        hom_baf_mosaic[mosaicism_is_hom] <- pmin(expected_mosaic_baf[mosaicism_is_hom], 1 - expected_mosaic_baf[mosaicism_is_hom])
        hom_baf_maternal[maternal_is_hom] <- pmin(expected_maternal_baf[maternal_is_hom], 1 - expected_maternal_baf[maternal_is_hom])

        # Folded BAF for homozygous genotypes is always 0
        expected_hom_baf <- rep(NA_real_, n)

        has_hom_contribution <- w_hom > 0

        expected_hom_baf[has_hom_contribution] <- 0

        # Edge cases --------------------------------------------------------------

        # Where child contribution is absent, maternal contamination
        # is the only BAF source
        maternal_only <-
            is.na(expected_child_baf) & is.na(expected_mosaic_baf) & w_mother > 0

        # Use maternal expected BAF
        expected_hom_baf[maternal_only] <-
            hom_baf_maternal[maternal_only]

        expected_avg_het_baf[maternal_only] <-
            het_baf_maternal[maternal_only]

        # Rescale maternal contribution to 100% in these regions
        w_hom[maternal_only] <- as.numeric(
            maternal_is_hom[maternal_only]
        )

        w_het[maternal_only] <- as.numeric(
            maternal_is_het[maternal_only]
        )

        # sample BAF values to have the specified standard deviation for heterozygous and homozygous -----------------------------------

	# seed different for each replicate -> beta distribution sampling different for each replicate, representing experimental error
        set.seed(replicate_seed)

	# add experimetnal error by sampling expected homozygous and heterozygous contributions from beta distributions and then adding
	# the contrubutions
        observed_baf <- sample_baf_beta(
            expected_hom_baf = expected_hom_baf,
            expected_het_baf = expected_avg_het_baf,
            w_hom = w_hom,
            w_het = w_het,
            sd_hom = sd_hom,
            sd_het = sd_het
        )

        # random allele flip ------------------------------------------------

	# seed same for all simulations, such that each genotype marker is consistant with what allele is B-allele for all simulation
	set.seed(all_sims_seed)

	# flip alleles
        flip_alleles <- rbinom(.N, 1, 0.5)
        observed_baf <- ifelse(flip_alleles == 1, observed_baf, 1 - observed_baf)
    }]

    return(trio_genotype_simulated_baf)
}

# load trio genotype data --------------------------------
trio_genotype <- fread(snakemake@input$genotype)

# fetch wildcard parameters
base_ploidy      <- as.numeric(snakemake@wildcards[["base_ploidy"]])
segmental_length <- as.numeric(snakemake@wildcards[["segmental_length"]])
sd_het          <- as.numeric(snakemake@wildcards[["sd_het"]])
sd_hom          <- as.numeric(snakemake@wildcards[["sd_hom"]])
mcc_fraction     <- as.numeric(snakemake@wildcards[["mcc_fraction"]])
mosaic_fraction  <- as.numeric(snakemake@wildcards[["mosaic_fraction"]])
replicate_id     <- as.numeric(snakemake@wildcards[["replicate"]])

mosaic_change_type <- snakemake@wildcards[["mosaic_change_type"]]
segmental_change_type <- snakemake@wildcards[["segmental_change_type"]]

# fetch params
simulation_id <- snakemake@params[["simulation_id"]]
fam_file <- snakemake@params[["fam"]]

# set seeds --------------------------------
# used by all simultions, for getting same flip on SNPs
all_sims_seed <- 42

# Unique for each simulation configuration
sim_setting_seed <- make_seed(
    paste("simulation", simulation_id, sep = "_")
)

# Unique for each replicate within each configuration
replicate_seed <- make_seed(
    paste("replicate", simulation_id, replicate_id, sep = "_")
)

trio_genotype_prep <- prep_trio_data(trio_genotype, fam_file)

# select current sample genotype and corresponding maternal genotype for BAF simulation
sample_mat_genotype <- trio_genotype_prep[, .(
    CHROM,
    POS,
    maternal_genotype,
    child_genotype
)]

sim_genotype_results <- simulate_genotype(sample_mat_genotype, base_ploidy, segmental_length, segmental_change_type)

sim_genotype <- sim_genotype_results$genotype_df

keep_hap <- sim_genotype_results$keep_hap

baf_simulation_dt <- simulate_baf_from_genotype(
    sim_genotype,
    keep_hap,
    base_ploidy,
    sd_het,
    sd_hom,
    mcc_fraction,
    mosaic_fraction,
    mosaic_change_type,
    replicate_id
)

# select and rename columns for output
simulated_baf_dt <- baf_simulation_dt[
, .(Name = snakemake@params$simulation_id,
    Chr = CHROM,
    Position = POS,
    Affected.B.Allele.Freq = BAF
)]

fwrite(
simulated_baf_dt,
file = file.path(snakemake@output[[1]])
)
