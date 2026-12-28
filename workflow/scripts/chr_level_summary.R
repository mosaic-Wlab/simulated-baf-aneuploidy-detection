###### packages ######
library(dplyr)
library(data.table)

###### params ######
infile <- snakemake@input[["infile"]]
outfile <- snakemake@output[["outfile"]]
gold_standard <- snakemake@params[["gold_standard"]]

###### code ######

# Read window-level predictions
df <- fread(infile)

# Ensure peak_positions is numeric
df$peak_positions <- as.numeric(df$peak_positions)

# Get simulation ID and chromosome
simulation_ID <- unique(df$simulation_ID)
CHR <- unique(df$CHR)

# Determine the dominant ploidy state
dominant_peak <- df %>%
    count(peak_positions, sort = TRUE) %>%
    slice(1) %>%
    pull(peak_positions)

# Translate numeric code into label
ploidy_label <- case_when(
    dominant_peak == 99   ~ "LOH",
    dominant_peak == 66   ~ "disomy",
    dominant_peak == 44   ~ "tetrasomy_het",
    dominant_peak == 0.33 ~ "trisomy",
    dominant_peak == 11   ~ "complex",
    dominant_peak == 404  ~ "noisy_baf",
    TRUE                  ~ "unknown"
)

gold_standard <- fread(gold_standard)

sim_gold_standard <- gold_standard$goals_ploidy[gold_standard$sample_name == simulation_ID]

is_correct_call <- ifelse(ploidy_label == sim_gold_standard, 1, 0)

# Final one-row output
summary_df <- data.frame(
    sample_name = simulation_ID,
    CHR = CHR,
    ploidy = ploidy_label,
    gold_standard = sim_gold_standard,
    is_correct_call = is_correct_call
)

# Save
write.table(
    summary_df,
    file = outfile,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
