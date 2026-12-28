#!/bin/bash

# Step 1: create simulation design, saved as a .csv-file used in step 2
echo "Creating simulation design..."
snakemake --profile config/profile/ --config mode=make_design -j 10 

# Step 2: Run baf generation and infer ploidy to get an accuracy per simulation setting
# The simulations are divided into batches of 2000, which are run consecutively

# Choose simulation design
sampling_method="ofat"  # factorial, lhs or ofat

case "$sampling_method" in
    factorial)
        start_batch=0
	end_batch=599
        ;;
    lhs)
        start_batch=600
	end_batch=659
        ;;
    ofat)
        start_batch=660
	end_batch=660
        ;;
esac

log_file="batch_times.log"

for batch in $(seq "$start_batch" "$end_batch"); do

    start_epoch=$(date +%s)
    start_time=$(date '+%Y-%m-%d %H:%M:%S')

    echo "Starting batch ${batch} at ${start_time}"


    snakemake \
        --profile config/profile/ \
        --config mode=batch batch="$batch" \
	--resources mem_mb=40000 \
        -j 1000 \
	--cores 10

    end_epoch=$(date +%s)
    end_time=$(date '+%Y-%m-%d %H:%M:%S')

    elapsed=$((end_epoch - start_epoch))
    elapsed_time=$(printf '%02d:%02d:%02d' \
	$((elapsed / 3600)) \
        $((elapsed % 3600 / 60)) \
        $((elapsed % 60)))

    echo "${batch},${start_time},${end_time},${elapsed_time}" >> "$log_file"

    echo "Finished batch ${batch} in ${elapsed_time}"

done

echo "All batches finished."

echo "Pipeline completed successfully."
