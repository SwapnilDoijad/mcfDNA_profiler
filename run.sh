## snakemake ## Need 250GB RAM
    cd /vast/xa73pav/projects/p_redmed/mcfDNA_profiler
    source /vast/xa73pav/tools/miniconda3/etc/profile.d/conda.sh
    conda activate mcfDNA_profiler_v0.1

    # snakemake \
    # --configfile config.yaml \
    # --cores 24 \
    # --rerun-incomplete \
    # --quiet rules host \
    # --show-failed-logs \
    # --notemp

    # snakemake --delete-temp-output

    # snakemake \
    # --configfile config.yaml \
    # --rerun-incomplete \
    # --profile profiles/slurm \
    # --jobs 50 \
    # --latency-wait 60 \
    # --slurm-jobname-prefix mcfDNA_profiler \
    # --default-resources \
    #     runtime=120 \
    #     slurm_account=fsu-users \
    #     slurm_partition=short,interactive,standard,long,gpu,gpu-veo 

    # --resources kraken_slots=10 \
    # --set-resources \
    #     step_004_kraken2:kraken_slots=1 \
    #     step_004_kraken2:runtime=120 \
    #     step_004_kraken2:slurm_partition=short,interactive,standard,long,gpu,gpu-veo,fat

# for i in $(cat ../list.txt); do
    snakemake \
    --configfile config.yaml \
    --cores 1 --force \
    --rerun-incomplete \
    "../results/0801_mcfDNA_analysis_by_profiler/minimap2_results.tsv" \
    --allowed-rules step_024_minimap2_direct_long_sr_combine_summarise
# done

# mapfile -t targets < <(
#     awk 'NF { print "../results/0801_mcfDNA_analysis_by_profiler/raw_files/" $1 "/00_minimap2_genus.summary.tsv" }' ../list.txt
# )

# snakemake --configfile config.yaml \
#     --profile profiles/slurm --jobs 50 --latency-wait 60 --notemp --rerun-incomplete --force \
#     "${targets[@]}" \
#     --default-resources runtime=120 mem_mb=50000 \
#         slurm_account=fsu-users \
#         slurm_partition=short,interactive,standard,long,gpu,gpu-veo \
#     --allowed-rules step_011_kraken2_extract_reads \
#         step_013_minimap2_map_extracted_reads_to_genus

# snakemake --configfile config.yaml \
#   --profile profiles/slurm --jobs 10 --latency-wait 60 --notemp --rerun-incomplete --force \
#   direct_minimap2_mapping \
#   --default-resources runtime=120 mem_mb=50000 \
#     slurm_account=fsu-users \
#     slurm_partition=short,interactive,standard,long,gpu,gpu-veo

# snakemake --configfile config.yaml \
#   --profile profiles/slurm --jobs 10 --latency-wait 60 \
#   direct_bowtie2_sr_mapping \
#   --default-resources runtime=120 mem_mb=50000 \
#     slurm_account=fsu-users \
#     slurm_partition=short,interactive,standard,long,gpu,gpu-veo