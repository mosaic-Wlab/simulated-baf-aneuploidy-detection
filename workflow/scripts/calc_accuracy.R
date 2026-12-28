###### packages ######

library(dplyr)
library(data.table)
library(caret)
library(readr)
library(tidyr)

# params ----------------------------------------------------------------------------

simulation_summary <- snakemake@input[['simulation_summary']]
gold_standard <- snakemake@input[['gold_standard']]

accuracy_summary <- snakemake@output[['accuracy_summary']]

## read simulation and gold standard data --------------------------------------------
## simulation data
df_sim <- fread(simulation_summary, sep = "\t")

## gold_standard
df_gold <- fread(gold_standard, header = TRUE)

# ------ 1.Comparative matrix

# df_merged = gold standard + simulation
df_merged <- inner_join(df_sim, df_gold, by = "sample_name")

# ------ 2. Confusion matrix

ploidy_levels <- sort(unique(c(df_merged$goals_ploidy, df_sim$ploidy)))

df_merged$goals_ploidy <- factor(df_merged$goals_ploidy, levels = ploidy_levels)
df_merged$ploidy <- factor(df_merged$ploidy, levels = ploidy_levels)

# confusion matrix table
cm_table <- table(
  Predicted = df_merged$ploidy,
  Truth = df_merged$goals_ploidy
)

# ------ 3. Accuracy summary

n_total <- sum(cm_table)
n_correct <- sum(diag(cm_table))

accuracy <- n_correct / n_total

# Binomial confidence interval
ci <- binom.test(n_correct, n_total)$conf.int

accuracy_df <- data.frame(
  Accuracy = accuracy,
  Lower = ci[1],
  Upper = ci[2]
)

write.table(
  accuracy_df,
  file = accuracy_summary,
  sep = ",",
  row.names = FALSE,
  quote = FALSE
)