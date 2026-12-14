# mcfDNA profiler

The workflow counts reads and read-length thresholds and classifies each
sample with Kraken2.

## Local execution

Activate the existing environment, adjust [config.yaml](config.yaml), and run
locally from this directory:

```bash
conda activate mcfDNA_profiler_v0.1
snakemake --configfile config.yaml --cores 24 --resources mem_mb=256000 --dry-run
snakemake --configfile config.yaml --cores 24 --resources mem_mb=256000
```

Each rule specifies its own `threads`. The `--cores` argument sets the total
limit for concurrent jobs and should match the cores allocated to the job.
A rule cannot use more threads than the total limit.

Kraken2 requests 24 threads and `mem_mb=256000` per sample by default. For local
execution, `--resources mem_mb=256000` limits scheduling to one Kraken2 job at
a time; adjust the limit to the memory allocated to your job. Snakemake's
resource limit controls scheduling, not actual memory use. Do not start a
job unless sufficient memory is allocated. Set `kraken2_mem_mb` according to
the database's requirements; the rule fails before starting Kraken2 if a global
memory limit would reduce its request below that setting.

### SLURM (optional)

To submit each executable rule as a separate SLURM job, install the optional
executor in the existing environment:

```bash
conda install -c conda-forge -c bioconda snakemake-executor-plugin-slurm
```

Then run from this directory, choosing a suitable maximum number of jobs:

```bash
snakemake --configfile config.yaml --profile profiles/slurm --jobs 10 --dry-run
snakemake --configfile config.yaml --profile profiles/slurm --jobs 10
```

The [SLURM profile](profiles/slurm/config.yaml) uses Snakemake's default
memory and disk estimates. Configure any required account, partition, time
limit and rule-specific resources for your cluster before submitting. The
Kraken2 rule explicitly requests `mem_mb=256000` per sample by default; the
SLURM executor translates this to a 250 GiB memory request. SLURM can schedule
multiple samples concurrently when the cluster has sufficient resources.
The Snakemake controller and compute jobs must be able to access the workflow,
inputs, outputs and active environment on a shared filesystem. Without the
profile, the local commands above are unchanged.

Paths in the configuration are relative to the working directory. `samples`
is a text file with one unique sample ID per line; each ID must correspond to
`fastq_dir/<ID>.fastq.gz`. IDs may contain letters, numbers, periods,
underscores and hyphens, and must start with a letter or number.
`pathogen_db` must point to a FASTA reference or minimap2 index file for the
`direct_minimap2_mapping` target. It produces a BED file per sample, retaining
only primary alignments with mapping quality at least 20. The intermediate
sorted BAM contains mapped alignments; Snakemake removes it and its index after
the job unless `--notemp` is used. The default `all` target includes the BEDs.
Direct-mapping benchmarks are written per sample under their respective
benchmark directories and collected in `017_minimap2_direct_mapping.tsv`,
`020_minimap2_direct_sr_mapping.tsv`, and `023_bowtie2_direct_sr_mapping.tsv`.
`minimap2.direct.read_length_distribution.tsv` summarizes direct-mapping BED
lengths by sample, counts each read once using its longest alignment, and adds
the unique FASTQ read count.
Each sample's `00_direct_minimap2_pathogen.summary.tsv` counts BED alignments
grouped by the cleaned first three underscore-delimited reference-name fields.
`00_direct_minimap2_long_sr_read_taxonomy.tsv` joins the map-ont and SR BEDs
by read ID and reports FASTQ read length plus `genus_species` labels from each
alignment in `minimap2_sr_genus_species` and `minimap2_genus_species` columns.
Genus is the first reference-name component; species is the first of the
second or third components with more than two characters.
`minimap2_results.tsv` reports non-duplicated read counts by sample and species.
It excludes reads assigned to multiple species and sorts species by descending
count within each sample; only counts greater than 10 are included.
The SR direct-mapping mode is available as `direct_minimap2_sr_mapping`; it
writes separate BEDs, `minimap2.direct_sr.read_length_distribution.tsv`, and
per-sample `00_direct_minimap2_sr_pathogen.summary.tsv` files.
The Bowtie2 SR mode is available as `direct_bowtie2_sr_mapping`, uses the
`pathogen_bowtie2_index` prefix, and writes separate BED and summary outputs.
Set `kraken2_db` to a Kraken2 database containing `hash.k2d`, `opts.k2d`
and `taxo.k2d`. The configured database must be accessible to compute nodes.

The workflow writes `reads.tsv`, `reads_length_distribution.tsv`,
`stacked_barplot.png`, `stacked_barplot_log.png` and `stacked_barplot_percent.png`
under `output_dir`, plus
each sample's table at `output_dir/raw_files/<sample>/00_read_lenght.summary.tsv`.
The length distribution table and plots use non-overlapping, inclusive bins:
0-20, 21-35, 36-50, 51-100, 101-250, 251-500 and 501+ bp.
The percentage plot divides each bin by that sample's total reads; samples
with no reads are labeled "No reads".
Existing `<sample>.reads.tsv` files are not renamed automatically.
Kraken2 writes `<sample>.kraken.out` and `<sample>.kreport` in the same sample
directory. `00_kraken_reads.summary.tsv` contains a header and one row per sample
with total, classified, unclassified, bacterial, human and other read counts, in
that order. The bacterial and human counts are the clade counts for taxa 2 and
9606 in the Kraken report and are empty if the corresponding row is absent.
The total counts all records in the Kraken output; it does not itself exclude
human reads. The other classified count is classified reads minus bacterial and
human counts; missing bacterial or human counts are treated as zero for this
calculation.
`kraken_reads.classification_summary.tsv` combines these summaries with a sample
ID column, in the order of the configured sample list.
Minimap2 mapping summaries are written per sample as
`00_minimap2_genus.summary.tsv` and `00_minimap2_species.summary.tsv`. Existing
summaries with the old names are not renamed or deleted.
`00_kraken_reads.classified.tsv` and `00_kraken_reads.unclassified.tsv` (step 011)
give `total_reads` and the same inclusive length bins as step 001 for Kraken `C`
and `U` records, using column 4 (paired lengths such as `150|150` are summed).
The read-length summary is unchanged. Kraken2 uses minimum hit groups
6, confidence 0.05 and minimizer data in its report, as in the original step.
Counts are calculated independently, so multiple samples can run concurrently.
Snakemake reruns affected samples when their FASTQ files change and rebuilds
the summary tables when the sample list changes. Use a new output directory
instead of pointing at existing results that should be preserved.

Extracted FASTA files and the `<sample>.extracted_G.tsv` manifest are temporary:
Snakemake removes them once the scheduled mapping jobs that need them have
finished. If mapping needs to run again, Snakemake regenerates them. Previously
generated FASTA files in the sample directory and existing manifests from
completed runs are not removed automatically.

Genus-mapping BED files in `genus_bed` are temporary. Use `--notemp` to retain
them; empty BED files are removed by the mapping helper.
`minimap2.genus.read_length_distribution.tsv` bins aligned interval lengths
from these BED files, counting each read once using its longest aligned interval
within each sample.
`minimap2.species.read_length_distribution.tsv` applies the same calculation to the
species BED files in `species_beds`.
Both tables include `total_number_of_reads`, the number of unique FASTA header
IDs across the sample's extracted reads, including reads without a mapped BED.

Species-mapping BED files and the `00_Species.beds.tsv` manifest are temporary:
Snakemake removes them after the sample's Circos step succeeds. If Circos needs
to run again, Snakemake regenerates them. Previously generated BED files outside
`species_beds` and existing manifests from completed runs are not removed
automatically.
Use `--notemp` to retain all Snakemake temporary outputs.

Tool logs for successful jobs are also temporary outputs. During a job, its
log is written as `<sample>.<tool>.log.incomplete`; this file is retained if
the job fails. With `--notemp`, successful logs are retained as
`<sample>.<tool>.log`. Existing logs from completed runs are not cleaned up
unless their jobs rerun.

Rules are named `step_001_count_reads`, `step_002_summarize_reads`,
`step_003_plot_read_lengths` and `step_004_kraken2`. The numbers identify
steps; Kraken2 does not depend on the read-counting steps and can run in
parallel with them.

Resource benchmarks are written to `output_dir/benchmark/`: one report per
sample in `001_count_reads/` and `004_kraken2/`, plus
`002_summarize_reads.tsv` and `003_plot_read_lengths.tsv`. Existing benchmark
files in `benchmarks/` are not moved. The reports include elapsed time, peak
RAM (`max_rss`, in MiB) and CPU time (`cpu_time`, in seconds). Measurements are sampled, so short
jobs may report `NA` if they finish before a sample is collected. Existing
up-to-date outputs are not rerun just to create benchmark files. To benchmark
them, force the rules to rerun:

```bash
snakemake --configfile config.yaml --cores 24 --forcerun step_001_count_reads step_002_summarize_reads step_003_plot_read_lengths
```

This recalculates the outputs and plots.
