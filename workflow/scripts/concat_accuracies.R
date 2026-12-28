library(data.table)

accuracy_files <- snakemake@input[['accuracies']]
output_file <- snakemake@output[['concat_accuracies']]

all_dfs <- lapply(accuracy_files, function(f) {

  df <- fread(f)

  # Extract setting ID from filename
  setting_id <- sub(
    "^accuracy_summary_(.*)\\.csv$",
    "\\1",
    basename(f)
  )

  df[, setting_ID := setting_id]
  setcolorder(df, c("setting_ID", setdiff(names(df), "setting_ID")))

  df
})

DF <- rbindlist(all_dfs, fill = TRUE)

fwrite(DF, output_file)
