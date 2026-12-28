library(dplyr)

simulation_ids <- read.csv(
    snakemake@input[["sim_design"]]
)$simulation_ID

gold_standard <- data.frame(
    sample_name = simulation_ids,
    stringsAsFactors = FALSE
)

gold_standard <- gold_standard %>%
    mutate(
        goals_ploidy = case_when(
            grepl("_p1_", sample_name) ~ "LOH",
            grepl("_p2_", sample_name) ~ "disomy",
            grepl("_p3_", sample_name) ~ "trisomy",
            TRUE ~ "unknown"
        )
    )

write.table(
    gold_standard,
    file = snakemake@output[[1]],
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
