import csv
import glob
import os
import re
import subprocess
import sys
import tempfile


for key in ("samples", "fastq_dir", "output_dir", "kraken2_db", "gtdbtk_db", "pathogen_bowtie2_index"):
    if not isinstance(config.get(key), str) or not config[key]:
        raise ValueError(f"Configure a non-empty '{key}' in the config file")

if type(config.get("kraken2_mem_mb")) is not int or config["kraken2_mem_mb"] <= 0:
    raise ValueError("Configure a positive integer 'kraken2_mem_mb'")

with open(config["samples"]) as sample_file:
    SAMPLES = [line.strip() for line in sample_file if line.strip()]

if not SAMPLES:
    raise ValueError("The sample list is empty")
if len(SAMPLES) != len(set(SAMPLES)):
    raise ValueError("The sample list contains duplicate IDs")
if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample) for sample in SAMPLES):
    raise ValueError("Sample IDs must contain only letters, numbers, '.', '_' or '-'")

OUTPUT_DIR = config["output_dir"]
SAMPLE_STATS = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_read_lenght.summary.tsv")
READS = os.path.join(OUTPUT_DIR, "reads.tsv")
LENGTHS = os.path.join(OUTPUT_DIR, "reads_length_distribution.tsv")
PLOT = os.path.join(OUTPUT_DIR, "stacked_barplot.png")
PLOT_LOG = os.path.join(OUTPUT_DIR, "stacked_barplot_log.png")
PLOT_PERCENT = os.path.join(OUTPUT_DIR, "stacked_barplot_percent.png")
KRAKEN_OUTPUT = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.kraken.out")
KRAKEN_REPORT = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.kreport")
KRAKEN_READS_SUMMARY = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_kraken_reads.summary.tsv")
KRAKEN_READS_SUMMARY_COMBINED = os.path.join(OUTPUT_DIR, "kraken_reads.classification_summary.tsv")
KRAKEN_CLASSIFIED_LENGTHS = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_kraken_reads.classified.tsv")
KRAKEN_UNCLASSIFIED_LENGTHS = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_kraken_reads.unclassified.tsv")
KRAKEN_CLASSIFIED_COMBINED = os.path.join(OUTPUT_DIR, "kraken_reads.classified.tsv")
KRAKEN_UNCLASSIFIED_COMBINED = os.path.join(OUTPUT_DIR, "kraken_reads.unclassified.tsv")
BENCHMARK_DIR = os.path.join(OUTPUT_DIR, "benchmark")
COUNT_BENCHMARK = os.path.join(BENCHMARK_DIR, "001_count_reads", "{sample}.tsv")
KRAKEN_BENCHMARK = os.path.join(BENCHMARK_DIR, "004_kraken2", "{sample}.tsv")
DIRECT_MINIMAP2_BENCHMARK = os.path.join(BENCHMARK_DIR, "017_minimap2_direct_mapping", "{sample}.tsv")
DIRECT_SR_MINIMAP2_BENCHMARK = os.path.join(BENCHMARK_DIR, "020_minimap2_direct_sr_mapping", "{sample}.tsv")
BOWTIE2_DIRECT_SR_BENCHMARK = os.path.join(BENCHMARK_DIR, "023_bowtie2_direct_sr_mapping", "{sample}.tsv")
COUNT_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "001_count_reads.tsv")
KRAKEN_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "004_kraken2.tsv")
DIRECT_MINIMAP2_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "017_minimap2_direct_mapping.tsv")
DIRECT_SR_MINIMAP2_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "020_minimap2_direct_sr_mapping.tsv")
BOWTIE2_DIRECT_SR_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "023_bowtie2_direct_sr_mapping.tsv")
BRACKEN_BENCHMARK = os.path.join(BENCHMARK_DIR, "005_bracken", "{sample}.tsv")
BRACKEN_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "005_bracken.tsv")
KRONA_BENCHMARK = os.path.join(BENCHMARK_DIR, "006_krona", "{sample}.tsv")
KRONA_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "006_krona.tsv")
EXTRACT_READS_BENCHMARK = os.path.join(BENCHMARK_DIR, "007_extract_reads", "{sample}.tsv")
EXTRACT_READS_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "007_extract_reads.tsv")
GENUS_MAPPING_BENCHMARK = os.path.join(BENCHMARK_DIR, "008_map_reads_to_genus", "{sample}.tsv")
GENUS_MAPPING_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "008_map_reads_to_genus.tsv")
SPECIES_MAPPING_BENCHMARK = os.path.join(BENCHMARK_DIR, "009_map_reads_to_species", "{sample}.tsv")
SPECIES_MAPPING_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "009_map_reads_to_species.tsv")
CIRCOS_BENCHMARK = os.path.join(BENCHMARK_DIR, "011_circos", "{sample}.tsv")
CIRCOS_BENCHMARK_SUMMARY = os.path.join(BENCHMARK_DIR, "011_circos.tsv")
BRACKEN_GENUS = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}_G.bracken")
BRACKEN_GENUS_REPORT = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}_G.breport")
BRACKEN_SPECIES = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}_S.bracken")
BRACKEN_SPECIES_REPORT = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}_S.breport")
KRONA_TEXT = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.b.krona.txt")
KRONA_HTML = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.krona.html")
EXTRACT_READS_MANIFEST = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.extracted_G.tsv")
EXTRACT_READS_DIR = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "extracted_reads")
MINIMAP2_GENUS_MAPPING_SUMMARY = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_minimap2_genus.summary.tsv")
MINIMAP2_SPECIES_MAPPING_SUMMARY = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_minimap2_species.summary.tsv")
GENUS_BED_DIR = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "genus_bed")
MINIMAP2_SPECIES_READ_LENGTHS = os.path.join(OUTPUT_DIR, "minimap2.species.read_length_distribution.tsv")
MINIMAP2_GENUS_READ_LENGTHS = os.path.join(OUTPUT_DIR, "minimap2.genus.read_length_distribution.tsv")
DIRECT_MINIMAP2_BAM = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.direct_minimap2.sorted.bam")
DIRECT_MINIMAP2_BAI = DIRECT_MINIMAP2_BAM + ".bai"
DIRECT_MINIMAP2_BED = DIRECT_MINIMAP2_BAM + ".bed"
DIRECT_MINIMAP2_PATHOGEN_SUMMARY = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_direct_minimap2_pathogen.summary.tsv")
DIRECT_MINIMAP2_READ_LENGTHS = os.path.join(OUTPUT_DIR, "minimap2.direct.species.read_length_distribution.tsv")
DIRECT_SR_MINIMAP2_BAM = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.direct_minimap2_sr.sorted.bam")
DIRECT_SR_MINIMAP2_BAI = DIRECT_SR_MINIMAP2_BAM + ".bai"
DIRECT_SR_MINIMAP2_BED = DIRECT_SR_MINIMAP2_BAM + ".bed"
DIRECT_SR_MINIMAP2_PATHOGEN_SUMMARY = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_direct_minimap2_sr_pathogen.summary.tsv")
DIRECT_SR_MINIMAP2_READ_LENGTHS = os.path.join(OUTPUT_DIR, "minimap2.direct_sr.read_length_distribution.tsv")
DIRECT_LONG_SR_READ_MATRIX = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_direct_minimap2_long_sr_read_taxonomy.tsv")
MINIMAP2_RESULTS = os.path.join(OUTPUT_DIR, "minimap2_results.tsv")
BOWTIE2_DIRECT_SR_BAM = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.direct_bowtie2_sr.sorted.bam")
BOWTIE2_DIRECT_SR_BAI = BOWTIE2_DIRECT_SR_BAM + ".bai"
BOWTIE2_DIRECT_SR_BED = BOWTIE2_DIRECT_SR_BAM + ".bed"
BOWTIE2_DIRECT_SR_PATHOGEN_SUMMARY = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_direct_bowtie2_sr_pathogen.summary.tsv")
BOWTIE2_DIRECT_SR_READ_LENGTHS = os.path.join(OUTPUT_DIR, "bowtie2.direct_sr.read_length_distribution.tsv")
SPECIES_BED_MANIFEST = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_species.beds.tsv")
SPECIES_BED_DIR = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "species_beds")
SAMPLE_MAPPED_READS = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "00_genus_counts.summary.tsv")
MAPPED_READS_SUMMARY = os.path.join(OUTPUT_DIR, "summary.tsv")
CIRCOS_OUTPUT_DIR = os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "circos")
GENUS_REFERENCE_DIR = os.path.join(config["gtdbtk_db"], "mcfDNA_databases", "genus")
SPECIES_REFERENCE_DIR = os.path.join(config["gtdbtk_db"], "mcfDNA_databases", "species")
GENBANK_DIR = os.path.join(config["gtdbtk_db"], "mcfDNA_databases", "gbk")
CIRCOS_SCRIPT = os.path.abspath(os.path.join(workflow.basedir, "scripts", "plot_genome.py"))
CIRCOS_CONFIG = os.path.abspath(os.path.join(workflow.basedir, "config", "circos.conf"))


def _align_and_count(reference, reads, sample_dir, threads, log_file, bed_path=None):
    tool_threads = max(1, threads // 3)
    with tempfile.TemporaryDirectory(dir=sample_dir) as temp_dir:
        bam_path = os.path.join(temp_dir, "mapped.sorted.bam")
        minimap = subprocess.Popen(
            ["minimap2", "-ax", "map-ont", "-t", str(tool_threads), reference, reads],
            stdout=subprocess.PIPE,
            stderr=log_file,
        )
        view = subprocess.Popen(
            ["samtools", "view", "-bhS", "-q", "60", "-@", str(tool_threads)],
            stdin=minimap.stdout,
            stdout=subprocess.PIPE,
            stderr=log_file,
        )
        minimap.stdout.close()
        sort = subprocess.Popen(
            ["samtools", "sort", "-@", str(tool_threads), "-o", bam_path, "-"],
            stdin=view.stdout,
            stderr=log_file,
        )
        view.stdout.close()
        sort_status = sort.wait()
        view_status = view.wait()
        minimap_status = minimap.wait()
        if any(status != 0 for status in (minimap_status, view_status, sort_status)):
            raise subprocess.CalledProcessError(
                next(status for status in (minimap_status, view_status, sort_status) if status),
                "minimap2 | samtools view | samtools sort",
            )

        count = subprocess.run(
            ["samtools", "view", "-c", "-F", "2308", bam_path],
            check=True,
            stdout=subprocess.PIPE,
            text=True,
            stderr=log_file,
        )
        if bed_path:
            with open(bed_path, "w") as bed_output:
                bed_view = subprocess.Popen(
                    ["samtools", "view", "-b", "-F", "2308", bam_path],
                    stdout=subprocess.PIPE,
                    stderr=log_file,
                )
                bamtobed = subprocess.Popen(
                    ["bedtools", "bamtobed", "-i", "stdin"],
                    stdin=bed_view.stdout,
                    stdout=bed_output,
                    stderr=log_file,
                )
                bed_view.stdout.close()
                bedtools_status = bamtobed.wait()
                bed_view_status = bed_view.wait()
                if bedtools_status != 0 or bed_view_status != 0:
                    raise subprocess.CalledProcessError(
                        bedtools_status or bed_view_status,
                        "samtools view | bedtools bamtobed",
                    )
            if os.path.getsize(bed_path) == 0:
                os.remove(bed_path)
        return int(count.stdout.strip())

rule direct_minimap2_mapping:
    input:
        expand(DIRECT_MINIMAP2_BED, sample=SAMPLES),
        DIRECT_MINIMAP2_READ_LENGTHS,
        expand(DIRECT_MINIMAP2_PATHOGEN_SUMMARY, sample=SAMPLES),
rule direct_minimap2_sr_mapping:
    input:
        expand(DIRECT_SR_MINIMAP2_BED, sample=SAMPLES),
        DIRECT_SR_MINIMAP2_READ_LENGTHS,
        expand(DIRECT_SR_MINIMAP2_PATHOGEN_SUMMARY, sample=SAMPLES),

rule direct_minimap2_long_sr_combine:
    input:
        minimap2=expand(DIRECT_MINIMAP2_BED, sample=SAMPLES),
        minimap2_sr=expand(DIRECT_SR_MINIMAP2_BED, sample=SAMPLES),
        matrices=expand(DIRECT_LONG_SR_READ_MATRIX, sample=SAMPLES),
        summary=MINIMAP2_RESULTS,

rule direct_bowtie2_sr_mapping:
    input:
        expand(BOWTIE2_DIRECT_SR_BED, sample=SAMPLES),
        BOWTIE2_DIRECT_SR_READ_LENGTHS,
        expand(BOWTIE2_DIRECT_SR_PATHOGEN_SUMMARY, sample=SAMPLES),

rule all:
    default_target: True
    input:
        READS,
        LENGTHS,
        PLOT,
        PLOT_LOG,
        PLOT_PERCENT,
        COUNT_BENCHMARK_SUMMARY,
        KRAKEN_BENCHMARK_SUMMARY,
        BRACKEN_BENCHMARK_SUMMARY,
        KRONA_BENCHMARK_SUMMARY,
        EXTRACT_READS_BENCHMARK_SUMMARY,
        GENUS_MAPPING_BENCHMARK_SUMMARY,
        SPECIES_MAPPING_BENCHMARK_SUMMARY,
        CIRCOS_BENCHMARK_SUMMARY,
        DIRECT_MINIMAP2_BENCHMARK_SUMMARY,
        DIRECT_SR_MINIMAP2_BENCHMARK_SUMMARY,
        BOWTIE2_DIRECT_SR_BENCHMARK_SUMMARY,
        MAPPED_READS_SUMMARY,
        expand(KRAKEN_OUTPUT, sample=SAMPLES),
        expand(KRAKEN_REPORT, sample=SAMPLES),
        expand(KRAKEN_READS_SUMMARY, sample=SAMPLES),
        KRAKEN_READS_SUMMARY_COMBINED,
        expand(KRAKEN_CLASSIFIED_LENGTHS, sample=SAMPLES),
        expand(KRAKEN_UNCLASSIFIED_LENGTHS, sample=SAMPLES),
        KRAKEN_CLASSIFIED_COMBINED,
        KRAKEN_UNCLASSIFIED_COMBINED,
        expand(BRACKEN_GENUS, sample=SAMPLES),
        expand(BRACKEN_GENUS_REPORT, sample=SAMPLES),
        expand(BRACKEN_SPECIES, sample=SAMPLES),
        expand(BRACKEN_SPECIES_REPORT, sample=SAMPLES),
        expand(KRONA_HTML, sample=SAMPLES),
        expand(MINIMAP2_GENUS_MAPPING_SUMMARY, sample=SAMPLES),
        expand(MINIMAP2_SPECIES_MAPPING_SUMMARY, sample=SAMPLES),
        MINIMAP2_SPECIES_READ_LENGTHS,
        MINIMAP2_GENUS_READ_LENGTHS,
        expand(DIRECT_MINIMAP2_BED, sample=SAMPLES),
        DIRECT_MINIMAP2_READ_LENGTHS,
        expand(DIRECT_MINIMAP2_PATHOGEN_SUMMARY, sample=SAMPLES),
        expand(DIRECT_SR_MINIMAP2_BED, sample=SAMPLES),
        DIRECT_SR_MINIMAP2_READ_LENGTHS,
        expand(DIRECT_SR_MINIMAP2_PATHOGEN_SUMMARY, sample=SAMPLES),
        expand(DIRECT_LONG_SR_READ_MATRIX, sample=SAMPLES),
        MINIMAP2_RESULTS,
        expand(BOWTIE2_DIRECT_SR_BED, sample=SAMPLES),
        BOWTIE2_DIRECT_SR_READ_LENGTHS,
        expand(BOWTIE2_DIRECT_SR_PATHOGEN_SUMMARY, sample=SAMPLES),
        expand(SAMPLE_MAPPED_READS, sample=SAMPLES),
        expand(CIRCOS_OUTPUT_DIR, sample=SAMPLES),


rule step_001_count_reads:
    input:
        os.path.join(config["fastq_dir"], "{sample}.fastq.gz"),
    output:
        SAMPLE_STATS,
    benchmark:
        os.path.join(OUTPUT_DIR, "benchmark", "001_count_reads", "{sample}.tsv")
    threads: 1
    shell:
        r"""
        seqkit fx2tab -j {threads} -n -l {input:q} |
        awk -F '\t' -v sample={wildcards.sample:q} '
            BEGIN {{
                OFS = "\t"
                print "sample", "total_reads", "reads_0-20bp", "reads_21-35bp", \
                    "reads_36-50bp", "reads_51-100bp", "reads_101-250bp", \
                    "reads_251-500bp", "reads_501+bp"
            }}
            {{
                bp = $NF + 0
                n++
                if (bp <= 20) bin1++
                else if (bp <= 35) bin2++
                else if (bp <= 50) bin3++
                else if (bp <= 100) bin4++
                else if (bp <= 250) bin5++
                else if (bp <= 500) bin6++
                else bin7++
            }}
            END {{
                print sample, n + 0, bin1 + 0, bin2 + 0, bin3 + 0, bin4 + 0, \
                    bin5 + 0, bin6 + 0, bin7 + 0
            }}
        ' > {output:q}
        """

rule step_002_summarize_reads:
    input:
        samples=config["samples"],
        counts=expand(SAMPLE_STATS, sample=SAMPLES),
    output:
        reads=READS,
        lengths=LENGTHS,
    benchmark:
        os.path.join(OUTPUT_DIR, "benchmark", "002_summarize_reads.tsv")
    threads: 1
    shell:
        r"""
        python - {output.reads:q} {output.lengths:q} {input.counts:q} <<-'PY'
	import csv
	import sys

	reads_path, lengths_path, *count_paths = sys.argv[1:]
	fields = ("sample", "total_reads", "reads_0-20bp", "reads_21-35bp",
	          "reads_36-50bp", "reads_51-100bp", "reads_101-250bp",
	          "reads_251-500bp", "reads_501+bp")
	with open(reads_path, "w", newline="") as reads, open(lengths_path, "w", newline="") as lengths:
	    reads_writer = csv.writer(reads, delimiter="\t", lineterminator="\n")
	    lengths_writer = csv.writer(lengths, delimiter="\t", lineterminator="\n")
	    reads_writer.writerow(("ID", "Reads"))
	    lengths_writer.writerow(fields)
	    for path in count_paths:
	        with open(path, newline="") as stats:
	            reader = csv.DictReader(stats, delimiter="\t")
	            if not reader.fieldnames or not set(fields).issubset(reader.fieldnames):
	                raise ValueError("Missing required read-count columns in %s" % path)
	            row = next(reader, None)
	            if row is None or any(not row[field] for field in fields) or next(reader, None) is not None:
	                raise ValueError("Expected one complete read-count row in %s" % path)
	            reads_writer.writerow((row["sample"], row["total_reads"]))
	            lengths_writer.writerow([row[field] for field in fields])
	PY
        """

rule step_003_plot_read_lengths:
    input:
        lengths=LENGTHS,
        script=os.path.join(workflow.basedir, "scripts", "stacked_barplot.py"),
    output:
        PLOT,
        PLOT_LOG,
        PLOT_PERCENT,
    benchmark:
        os.path.join(OUTPUT_DIR, "benchmark", "003_plot_read_lengths.tsv")
    params:
        output_dir=OUTPUT_DIR,
    threads: 1
    shell:
        "MPLBACKEND=Agg python {input.script:q} -i {input.lengths:q} -o {params.output_dir:q}"


rule step_004_kraken2:
    input:
        fastq=os.path.join(config["fastq_dir"], "{sample}.fastq.gz"),
        database=expand(
            os.path.join(config["kraken2_db"], "{file}.k2d"),
            file=["hash", "opts", "taxo"],
        ),
    output:
        classified=KRAKEN_OUTPUT,
        report=KRAKEN_REPORT,
        tool_log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.kraken.log")),
    params:
        database=config["kraken2_db"],
        required_mem=config["kraken2_mem_mb"],
        tool_log=os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.kraken.log.incomplete"),
    benchmark:
        os.path.join(OUTPUT_DIR, "benchmark", "004_kraken2", "{sample}.tsv")
    threads: 8
    resources:
        mem_mb=config["kraken2_mem_mb"],
    shell:
        r"""
        echo "Tool log: " {params.tool_log:q} >&2
        if [ {resources.mem_mb} -lt {params.required_mem} ]; then
            echo "Kraken2 needs mem_mb={params.required_mem}; the global resource limit reduced it to {resources.mem_mb}." | tee {params.tool_log:q} >&2
            exit 1
        fi
        kraken2 \
            --db {params.database:q} \
            --report-minimizer-data \
            --minimum-hit-groups 6 \
            --threads {threads} \
            --output {output.classified:q} \
            --report {output.report:q} \
            --confidence 0.05 \
            {input.fastq:q} 2> {params.tool_log:q}
        mv {params.tool_log:q} {output.tool_log:q}
        """
rule step_005_kraken2_reads_summarise:
    input:
        kraken=KRAKEN_OUTPUT,
        report=KRAKEN_REPORT,
    output:
        KRAKEN_READS_SUMMARY,
    threads: 1
    shell:
        r"""
        bacterial_reads=$(awk -F '\t' '$6 == "D" && $7 == "2" {{ print $2 }}' {input.report:q})
        human_reads=$(awk -F '\t' '$6 == "S" && $7 == "9606" {{ print $2 }}' {input.report:q})
        awk -F '\t' -v bacterial_reads="$bacterial_reads" -v human_reads="$human_reads" '
            BEGIN {{ print "Total_non-human_reads\tKraken_classified_reads\tKraken_unclassified_reads\tKraken_bacterial_reads\thuman_reads\tother_classified_reads" }}
            $1 == "C" {{ classified++ }}
            $1 == "U" {{ unclassified++ }}
            END {{ printf "%d\t%d\t%d\t%s\t%s\t%d\n", NR, classified + 0, unclassified + 0, bacterial_reads, human_reads, classified - bacterial_reads - human_reads }}
        ' {input.kraken:q} > {output:q}
        """
rule step_006_kraken2_reads_summarise_combine:
    input:
        samples=config["samples"],
        summaries=expand(KRAKEN_READS_SUMMARY, sample=SAMPLES),
    output:
        KRAKEN_READS_SUMMARY_COMBINED,
    params:
        samples=SAMPLES,
    threads: 1
    run:
        with open(output[0], "w") as combined:
            expected_header = None
            for sample, path in zip(params.samples, input.summaries):
                with open(path) as source:
                    header, row = source.read().splitlines()
                # Write one header and ensure every sample has the same columns.
                if expected_header is None:
                    expected_header = header
                    combined.write(f"sample\t{header}\n")
                elif header != expected_header:
                    raise ValueError(f"Summary columns differ in {path}")
                # Label the data row so it remains identifiable after combining.
                combined.write(f"{sample}\t{row}\n")

rule step_007_kraken2_reads_length_summarise:
    input:
        KRAKEN_OUTPUT,
    output:
        classified=KRAKEN_CLASSIFIED_LENGTHS,
        unclassified=KRAKEN_UNCLASSIFIED_LENGTHS,
    threads: 1
    shell:
        r"""
        awk -F '\t' -v classified={output.classified:q} -v unclassified={output.unclassified:q} '
            function add(prefix, bp) {{
                n[prefix]++
                if (bp <= 20) bin[prefix, 1]++
                else if (bp <= 35) bin[prefix, 2]++
                else if (bp <= 50) bin[prefix, 3]++
                else if (bp <= 100) bin[prefix, 4]++
                else if (bp <= 250) bin[prefix, 5]++
                else if (bp <= 500) bin[prefix, 6]++
                else bin[prefix, 7]++
            }}
            function report(prefix, path,    i, line) {{
                print "total_reads\treads_0-20bp\treads_21-35bp\treads_36-50bp\treads_51-100bp\treads_101-250bp\treads_251-500bp\treads_501+bp" > path
                line = n[prefix] + 0
                for (i = 1; i <= 7; i++) line = line "\t" (bin[prefix, i] + 0)
                print line > path
                close(path)
            }}
            $1 == "C" || $1 == "U" {{
                parts = split($4, lengths, "|")
                bp = 0
                for (i = 1; i <= parts; i++) bp += lengths[i]
                add($1, bp)
            }}
            END {{
                report("C", classified)
                report("U", unclassified)
            }}
        ' {input:q}
        """

rule step_008_kraken2_reads_length_summarise_combine:
    input:
        classified=expand(KRAKEN_CLASSIFIED_LENGTHS, sample=SAMPLES),
        unclassified=expand(KRAKEN_UNCLASSIFIED_LENGTHS, sample=SAMPLES),
    output:
        classified=KRAKEN_CLASSIFIED_COMBINED,
        unclassified=KRAKEN_UNCLASSIFIED_COMBINED,
    params:
        samples=SAMPLES,
    threads: 1
    run:
        for inputs, out in ((input.classified, output.classified), (input.unclassified, output.unclassified)):
            with open(out, "w") as handle:
                for index, (sample, path) in enumerate(zip(params.samples, inputs)):
                    with open(path) as source:
                        header, row = source.read().splitlines()
                    if index == 0:
                        handle.write(f"sample\t{header}\n")
                    handle.write(f"{sample}\t{row}\n")

rule step_009_kraken2_to_bracken:
    input:
        report=KRAKEN_REPORT,
        database=os.path.join(config["kraken2_db"], "database150mers.kmer_distrib"),
    output:
        genus=BRACKEN_GENUS,
        genus_report=BRACKEN_GENUS_REPORT,
        species=BRACKEN_SPECIES,
        species_report=BRACKEN_SPECIES_REPORT,
        tool_log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.bracken.log")),
    params:
        database=config["kraken2_db"],
        read_length=150,
        tool_log=os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.bracken.log.incomplete"),
    threads: 1
    benchmark:
        BRACKEN_BENCHMARK
    shell:
        r"""
        echo "Tool log: " {params.tool_log:q} >&2
        bracken \
            -d {params.database:q} \
            -i {input.report:q} \
            -r {params.read_length} \
            -l G \
            -o {output.genus:q} \
            -w {output.genus_report:q} \
            -t 0 > {params.tool_log:q} 2>&1
        if awk -F '\t' '$6 == "S" || $6 ~ /^S[0-9]+$/ {{ found=1 }} END {{ exit !found }}' {input.report:q}; then
            bracken \
                -d {params.database:q} \
                -i {input.report:q} \
                -r {params.read_length} \
                -l S \
                -o {output.species:q} \
                -w {output.species_report:q} \
                -t 0 >> {params.tool_log:q} 2>&1
        else
            printf 'name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n' > {output.species:q}
            : > {output.species_report:q}
            printf 'No species-rank rows in Kraken report; species-level Bracken skipped.\n' >> {params.tool_log:q}
        fi
        mv {params.tool_log:q} {output.tool_log:q}
        """
rule step_010_kraken2_to_krona:
    input:
        report=BRACKEN_SPECIES_REPORT,
    output:
        text=KRONA_TEXT,
        html=KRONA_HTML,
        tool_log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.krona.log")),
    params:
        tool_log=os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.krona.log.incomplete"),
    threads: 1
    benchmark:
        KRONA_BENCHMARK
    shell:
        r"""
        echo "Tool log: " {params.tool_log:q} >&2
        kreport2krona.py \
            -r {input.report:q} \
            -o {output.text:q} \
            --no-intermediate-ranks > {params.tool_log:q} 2>&1
        ktImportText {output.text:q} -o {output.html:q} >> {params.tool_log:q} 2>&1
        mv {params.tool_log:q} {output.tool_log:q}
        """

rule step_011_kraken2_extract_reads:
    input:
        fastq=os.path.join(config["fastq_dir"], "{sample}.fastq.gz"),
        kraken=KRAKEN_OUTPUT,
        report=KRAKEN_REPORT,
        genus=BRACKEN_GENUS,
        krona=KRONA_HTML,
    output:
        manifest=temp(EXTRACT_READS_MANIFEST),
        reads_dir=temp(directory(EXTRACT_READS_DIR)),
        tool_log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.extract_reads.log")),
    params:
        tool_log=os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.extract_reads.log.incomplete"),
    threads: 1
    benchmark:
        EXTRACT_READS_BENCHMARK
    run:
        import csv
        import subprocess

        sample_dir = os.path.dirname(output.manifest)
        os.makedirs(sample_dir, exist_ok=True)
        os.makedirs(output.reads_dir, exist_ok=True)
        extracted = []

        print(f"Tool log: {params.tool_log}", file=sys.stderr)
        with open(params.tool_log, "w") as log_file:
            with open(input.genus, newline="") as genus_file:
                reader = csv.DictReader(genus_file, delimiter="\t")
                if not reader.fieldnames or "taxonomy_id" not in reader.fieldnames:
                    raise ValueError(f"Missing taxonomy_id column in {input.genus}")

                for row in reader:
                    taxon_id = row["taxonomy_id"]
                    if not taxon_id or taxon_id == "9605":
                        continue

                    fasta_path = os.path.join(
                        output.reads_dir,
                        f"{wildcards.sample}_extracted_G_{taxon_id}.fa",
                    )
                    subprocess.run(
                        [
                            "extract_kraken_reads.py",
                            "-k",
                            input.kraken,
                            "--include-children",
                            "--include-parents",
                            "-s",
                            input.fastq,
                            "-t",
                            taxon_id,
                            "-r",
                            input.report,
                            "-o",
                            fasta_path,
                        ],
                        check=True,
                        stdout=log_file,
                        stderr=subprocess.STDOUT,
                    )
                    extracted.append((wildcards.sample, taxon_id, fasta_path))

        with open(output.manifest, "w", newline="") as manifest:
            writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", "taxon_id", "fasta_path"])
            writer.writerows(extracted)
        os.replace(params.tool_log, output.tool_log)
rule step_012_kraken2_to_bracken_summarise_mapped_reads:
    input:
        genus=expand(MINIMAP2_GENUS_MAPPING_SUMMARY, sample=SAMPLES),
        species=expand(MINIMAP2_SPECIES_MAPPING_SUMMARY, sample=SAMPLES),
        bracken=expand(BRACKEN_GENUS, sample=SAMPLES),
        script=os.path.abspath(os.path.join(workflow.basedir, "..", "analyze_genus_counts.py")),
    output:
        sample_summaries=expand(SAMPLE_MAPPED_READS, sample=SAMPLES),
        summary=MAPPED_READS_SUMMARY,
    run:
        combined_fields = []
        combined_rows = []
        for sample_id, genus_summary, species_summary, bracken, sample_output in zip(
            SAMPLES,
            input.genus,
            input.species,
            input.bracken,
            output.sample_summaries,
        ):
            subprocess.run(
                [
                    sys.executable,
                    input.script,
                    "-s",
                    species_summary,
                    "-g",
                    genus_summary,
                    "-k",
                    bracken,
                    "-o",
                    sample_output,
                    "--detailed",
                    "--top-only",
                ],
                check=True,
            )
            with open(sample_output, newline="") as sample_file:
                reader = csv.DictReader(sample_file, delimiter="\t")
                for field in reader.fieldnames or []:
                    if field not in combined_fields:
                        combined_fields.append(field)
                combined_rows.extend((sample_id, row) for row in reader)

        with open(output.summary, "w", newline="") as summary:
            writer = csv.writer(summary, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", *combined_fields])
            for sample_id, row in combined_rows:
                writer.writerow([sample_id, *(row.get(field, "") for field in combined_fields)])

rule step_013_minimap2_map_extracted_reads_to_genus:
    input:
        genus=BRACKEN_GENUS,
        manifest=EXTRACT_READS_MANIFEST,
        reads_dir=EXTRACT_READS_DIR,
    output:
        summary=MINIMAP2_GENUS_MAPPING_SUMMARY,
        bed_dir=temp(directory(GENUS_BED_DIR)),
        tool_log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.map_genus.log")),
    params:
        reference_dir=GENUS_REFERENCE_DIR,
        tool_log=os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.map_genus.log.incomplete"),
    threads: 24
    benchmark:
        GENUS_MAPPING_BENCHMARK
    run:
        sample_dir = os.path.dirname(output.summary)
        os.makedirs(sample_dir, exist_ok=True)
        os.makedirs(output.bed_dir, exist_ok=True)
        genus_by_taxid = {}
        with open(input.genus, newline="") as genus_file:
            reader = csv.DictReader(genus_file, delimiter="\t")
            if not reader.fieldnames or not {"name", "taxonomy_id"}.issubset(reader.fieldnames):
                raise ValueError(f"Missing name or taxonomy_id column in {input.genus}")
            genus_by_taxid = {row["taxonomy_id"]: row["name"] for row in reader}

        print(f"Tool log: {params.tool_log}", file=sys.stderr)
        with open(params.tool_log, "w") as log_file, open(output.summary, "w", newline="") as summary:
            writer = csv.writer(summary, delimiter="\t", lineterminator="\n")
            writer.writerow(["Sample", "Genus", "Primary_mapped_reads"])
            with open(input.manifest, newline="") as manifest:
                reader = csv.DictReader(manifest, delimiter="\t")
                if not reader.fieldnames or not {"taxon_id", "fasta_path"}.issubset(reader.fieldnames):
                    raise ValueError(f"Missing taxon_id or fasta_path column in {input.manifest}")
                with tempfile.TemporaryDirectory(dir=sample_dir) as temp_dir:
                    for row in reader:
                        taxon_id = row["taxon_id"]
                        genus = genus_by_taxid.get(taxon_id)
                        reads = row["fasta_path"]
                        if not genus or genus in {"Homo", "Pan"}:
                            continue
                        reference = os.path.join(params.reference_dir, f"{genus}.fasta")
                        if not os.path.isfile(reference):
                            log_file.write(f"Skipping {genus} ({taxon_id}): reference not found: {reference}\n")
                            continue
                        if not os.path.isfile(reads):
                            log_file.write(f"Skipping {genus} ({taxon_id}): extracted reads not found: {reads}\n")
                            continue
                        bed_path = os.path.join(
                            output.bed_dir,
                            f"{wildcards.sample}_extracted_{genus}_{taxon_id}.bam.bed",
                        )
                        mapped_reads = _align_and_count(
                            reference,
                            reads,
                            temp_dir,
                            threads,
                            log_file,
                            bed_path=bed_path,
                        )
                        if mapped_reads > 5:
                            writer.writerow([wildcards.sample, genus, mapped_reads])
        os.replace(params.tool_log, output.tool_log)

rule step_014_minimap2_map_extracted_reads_to_species:
    input:
        manifest=EXTRACT_READS_MANIFEST,
        reads_dir=EXTRACT_READS_DIR,
        genus=BRACKEN_GENUS,
        genus_summary=MINIMAP2_GENUS_MAPPING_SUMMARY,
    output:
        summary=MINIMAP2_SPECIES_MAPPING_SUMMARY,
        bed_manifest=temp(SPECIES_BED_MANIFEST),
        bed_dir=temp(directory(SPECIES_BED_DIR)),
        tool_log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.map_species.log")),
    params:
        reference_dir=SPECIES_REFERENCE_DIR,
        tool_log=os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.map_species.log.incomplete"),
    threads: 24
    benchmark:
        SPECIES_MAPPING_BENCHMARK
    run:
        sample_dir = os.path.dirname(output.summary)
        os.makedirs(sample_dir, exist_ok=True)
        os.makedirs(output.bed_dir, exist_ok=True)
        genus_by_taxid = {}
        with open(input.genus, newline="") as genus_file:
            reader = csv.DictReader(genus_file, delimiter="\t")
            if not reader.fieldnames or not {"name", "taxonomy_id"}.issubset(reader.fieldnames):
                raise ValueError(f"Missing name or taxonomy_id column in {input.genus}")
            genus_by_taxid = {row["taxonomy_id"]: row["name"] for row in reader}

        print(f"Tool log: {params.tool_log}", file=sys.stderr)
        with open(params.tool_log, "w") as log_file, open(output.summary, "w", newline="") as summary, open(output.bed_manifest, "w", newline="") as bed_manifest:
            summary_writer = csv.writer(summary, delimiter="\t", lineterminator="\n")
            summary_writer.writerow(["Sample", "Species", "Primary_mapped_reads"])
            bed_writer = csv.writer(bed_manifest, delimiter="\t", lineterminator="\n")
            bed_writer.writerow(["sample_id", "genus", "genus_taxon_id", "species", "bed_path"])
            with open(input.manifest, newline="") as manifest:
                reader = csv.DictReader(manifest, delimiter="\t")
                if not reader.fieldnames or not {"taxon_id", "fasta_path"}.issubset(reader.fieldnames):
                    raise ValueError(f"Missing taxon_id or fasta_path column in {input.manifest}")
                with tempfile.TemporaryDirectory(dir=sample_dir) as temp_dir:
                    for row in reader:
                        taxon_id = row["taxon_id"]
                        genus = genus_by_taxid.get(taxon_id)
                        reads = row["fasta_path"]
                        if not genus or genus in {"Homo", "Pan"}:
                            continue
                        if not os.path.isfile(reads):
                            log_file.write(f"Skipping {genus} ({taxon_id}): extracted reads not found: {reads}\n")
                            continue
                        references = sorted(glob.glob(os.path.join(params.reference_dir, f"{genus}*.fasta")))
                        if not references:
                            log_file.write(f"Skipping {genus} ({taxon_id}): no species references found\n")
                            continue
                        for reference in references:
                            species = os.path.basename(reference)[:-len(".fasta")]
                            bed_path = os.path.join(
                                output.bed_dir,
                                f"{wildcards.sample}_extracted_{species}_{taxon_id}.bam.bed",
                            )
                            mapped_reads = _align_and_count(
                                reference,
                                reads,
                                temp_dir,
                                threads,
                                log_file,
                                bed_path=bed_path,
                            )
                            bed_writer.writerow([wildcards.sample, genus, taxon_id, species, bed_path])
                            if mapped_reads > 5:
                                summary_writer.writerow([wildcards.sample, species, mapped_reads])
        os.replace(params.tool_log, output.tool_log)
rule step_015_minimap2_map_extracted_reads_to_genus_read_length:
    input:
        samples=config["samples"],
        beds=expand(GENUS_BED_DIR, sample=SAMPLES),
        reads=expand(EXTRACT_READS_DIR, sample=SAMPLES),
    output:
        MINIMAP2_GENUS_READ_LENGTHS,
    threads: 1
    shell:
        r"""
        shopt -s nullglob
        printf 'Sample\ttotal_number_of_reads\treads_0-20bp\treads_21-35bp\treads_36-50bp\treads_51-100bp\treads_101-250bp\treads_251-500bp\treads_501+bp\n' > {output:q}
        for bed_dir in {input.beds:q}; do
            sample_dir=$(dirname "$bed_dir")
            sample=$(basename "$sample_dir")
            bed_files=("$bed_dir"/*.bam.bed)
            read_files=("$sample_dir"/extracted_reads/*.fa)
            total_reads=$(awk '/^>/ {{ sub(/^>/, "", $1); print $1 }}' "${{read_files[@]}}" /dev/null | LC_ALL=C sort -u | awk 'END {{ print NR + 0 }}')
            awk '{{ print $4, $3 - $2 }}' "${{bed_files[@]}}" /dev/null |
            LC_ALL=C sort -k1,1 -k2,2nr |
            awk -v sample="$sample" -v total_reads="$total_reads" '
                BEGIN {{ OFS = "\t" }}
                $2 ~ /^[0-9]+$/ && !seen[$1]++ {{
                    length_bp = $2 + 0
                    if (length_bp <= 20) count[1]++
                    else if (length_bp <= 35) count[2]++
                    else if (length_bp <= 50) count[3]++
                    else if (length_bp <= 100) count[4]++
                    else if (length_bp <= 250) count[5]++
                    else if (length_bp <= 500) count[6]++
                    else count[7]++
                }}
                END {{
                    print sample, total_reads, count[1]+0, count[2]+0, count[3]+0, count[4]+0, \
                        count[5]+0, count[6]+0, count[7]+0
                }}
            ' >> {output:q}
        done
        """
rule step_016_minimap2_map_extracted_reads_to_species_read_length:
    input:
        samples=config["samples"],
        beds=expand(SPECIES_BED_DIR, sample=SAMPLES),
        reads=expand(EXTRACT_READS_DIR, sample=SAMPLES),
    output:
        MINIMAP2_SPECIES_READ_LENGTHS,
    threads: 1
    shell:
        r"""
        shopt -s nullglob
        printf 'Sample\ttotal_number_of_reads\treads_0-20bp\treads_21-35bp\treads_36-50bp\treads_51-100bp\treads_101-250bp\treads_251-500bp\treads_501+bp\n' > {output:q}
        for bed_dir in {input.beds:q}; do
            sample_dir=$(dirname "$bed_dir")
            sample=$(basename "$sample_dir")
            bed_files=("$bed_dir"/*.bam.bed)
            read_files=("$sample_dir"/extracted_reads/*.fa)
            total_reads=$(awk '/^>/ {{ sub(/^>/, "", $1); print $1 }}' "${{read_files[@]}}" /dev/null | LC_ALL=C sort -u | awk 'END {{ print NR + 0 }}')
            awk '{{ print $4, $3 - $2 }}' "${{bed_files[@]}}" /dev/null |
            LC_ALL=C sort -k1,1 -k2,2nr |
            awk -v sample="$sample" -v total_reads="$total_reads" '
                BEGIN {{ OFS = "\t" }}
                $2 ~ /^[0-9]+$/ && !seen[$1]++ {{
                    length_bp = $2 + 0
                    if (length_bp <= 20) count[1]++
                    else if (length_bp <= 35) count[2]++
                    else if (length_bp <= 50) count[3]++
                    else if (length_bp <= 100) count[4]++
                    else if (length_bp <= 250) count[5]++
                    else if (length_bp <= 500) count[6]++
                    else count[7]++
                }}
                END {{
                    print sample, total_reads, count[1]+0, count[2]+0, count[3]+0, count[4]+0, \
                        count[5]+0, count[6]+0, count[7]+0
                }}
            ' >> {output:q}
        done
        """

rule step_017_minimap2_direct_mapping_against_pathogen_db:
    input:
        fastq=os.path.join(config["fastq_dir"], "{sample}.fastq.gz"),
        reference=config["pathogen_db"],
    output:
        bam=temp(DIRECT_MINIMAP2_BAM),
        bai=temp(DIRECT_MINIMAP2_BAI),
        bed=DIRECT_MINIMAP2_BED,
        log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.direct_minimap2.log")),
    benchmark:
        DIRECT_MINIMAP2_BENCHMARK
    threads: 24
    params:
        map_threads=lambda wildcards, threads: max(1, threads - 2),
    shell:
        r"""
        minimap2 -ax map-ont -t {params.map_threads} \
            {input.reference:q} {input.fastq:q} 2> {output.log:q} |
        samtools view -u -F 4 - 2>> {output.log:q} |
        samtools sort -o {output.bam:q} - 2>> {output.log:q}
        samtools index {output.bam:q} {output.bai:q} 2>> {output.log:q}
        samtools view -u -q 20 -F 2308 {output.bam:q} 2>> {output.log:q} |
        bedtools bamtobed -i stdin > {output.bed:q} 2>> {output.log:q}
        """

rule step_018_minimap2_direct_mapping_against_pathogen_db_read_length:
    input:
        samples=config["samples"],
        beds=expand(DIRECT_MINIMAP2_BED, sample=SAMPLES),
        fastqs=expand(os.path.join(config["fastq_dir"], "{sample}.fastq.gz"), sample=SAMPLES),
    output:
        DIRECT_MINIMAP2_READ_LENGTHS,
    params:
        fastq_dir=config["fastq_dir"],
    threads: 1
    shell:
        r"""
        shopt -s nullglob
        printf 'Sample\ttotal_number_of_reads\treads_0-20bp\treads_21-35bp\treads_36-50bp\treads_51-100bp\treads_101-250bp\treads_251-500bp\treads_501+bp\n' > {output:q}
        for bed in {input.beds:q}; do
            sample_dir=$(dirname "$bed")
            sample=$(basename "$sample_dir")
            fastq={params.fastq_dir:q}/"$sample".fastq.gz
            total_reads=$(gzip -cd "$fastq" | awk 'NR % 4 == 1 {{ sub(/^@/, "", $1); print $1 }}' | LC_ALL=C sort -u | awk 'END {{ print NR + 0 }}')
            awk '{{ print $4, $3 - $2 }}' "$bed" /dev/null |
            LC_ALL=C sort -k1,1 -k2,2nr |
            awk -v sample="$sample" -v total_reads="$total_reads" '
                BEGIN {{ OFS = "\t" }}
                $2 ~ /^[0-9]+$/ && !seen[$1]++ {{
                    length_bp = $2 + 0
                    if (length_bp <= 20) count[1]++
                    else if (length_bp <= 35) count[2]++
                    else if (length_bp <= 50) count[3]++
                    else if (length_bp <= 100) count[4]++
                    else if (length_bp <= 250) count[5]++
                    else if (length_bp <= 500) count[6]++
                    else count[7]++
                }}
                END {{
                    print sample, total_reads, count[1]+0, count[2]+0, count[3]+0, count[4]+0, \
                        count[5]+0, count[6]+0, count[7]+0
                }}
            ' >> {output:q}
        done
        """
rule step_019_minimap2_direct_mapping_against_pathogen_db_summarise:
    input:
        DIRECT_MINIMAP2_BED,
    output:
        DIRECT_MINIMAP2_PATHOGEN_SUMMARY,
    threads: 1
    shell:
        r"""
        awk -F '_' '{{ print $1, $2, $3 }}' {input:q} |
        sed -e 's/ GCF//g' -e 's/ GCA//g' |
        awk '
            BEGIN {{ OFS = " " }}
            {{
                sep = ""
                for (i = 1; i <= NF; i++) {{
                    if (length($i) > 2) {{
                        printf "%s%s", sep, $i
                        sep = " "
                    }}
                }}
                print ""
            }}
        ' |
        LC_ALL=C sort |
        uniq -c |
        awk -v sample={wildcards.sample:q} '
            BEGIN {{ OFS = "\t"; print "Sample", "read_count", "pathogen" }}
            {{
                count = $1
                sub(/^[[:space:]]*[0-9]+[[:space:]]+/, "", $0)
                print sample, count, $0
            }}
        ' > {output:q}
        """


rule step_020_minimap2_direct_sr_mapping_against_pathogen_db:
    input:
        fastq=os.path.join(config["fastq_dir"], "{sample}.fastq.gz"),
        reference=config["pathogen_db"],
    output:
        bam=temp(DIRECT_SR_MINIMAP2_BAM),
        bai=temp(DIRECT_SR_MINIMAP2_BAI),
        bed=DIRECT_SR_MINIMAP2_BED,
        log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.direct_minimap2_sr.log")),
    benchmark:
        DIRECT_SR_MINIMAP2_BENCHMARK
    threads: 24
    params:
        map_threads=lambda wildcards, threads: max(1, threads - 2),
    shell:
        r"""
        minimap2 -ax sr -k 15 -w 3 -m 15 -s 25 -t {params.map_threads} \
            {input.reference:q} {input.fastq:q} 2> {output.log:q} |
        samtools view -u -F 4 - 2>> {output.log:q} |
        samtools sort -o {output.bam:q} - 2>> {output.log:q}
        samtools index {output.bam:q} {output.bai:q} 2>> {output.log:q}
        samtools view -u -q 20 -F 2308 {output.bam:q} 2>> {output.log:q} |
        bedtools bamtobed -i stdin > {output.bed:q} 2>> {output.log:q}
        """

rule step_021_minimap2_direct_sr_mapping_against_pathogen_db_read_length:
    input:
        samples=config["samples"],
        beds=expand(DIRECT_SR_MINIMAP2_BED, sample=SAMPLES),
        fastqs=expand(os.path.join(config["fastq_dir"], "{sample}.fastq.gz"), sample=SAMPLES),
    output:
        DIRECT_SR_MINIMAP2_READ_LENGTHS,
    params:
        fastq_dir=config["fastq_dir"],
    threads: 1
    shell:
        r"""
        shopt -s nullglob
        printf 'Sample\ttotal_number_of_reads\treads_0-20bp\treads_21-35bp\treads_36-50bp\treads_51-100bp\treads_101-250bp\treads_251-500bp\treads_501+bp\n' > {output:q}
        for bed in {input.beds:q}; do
            sample_dir=$(dirname "$bed")
            sample=$(basename "$sample_dir")
            fastq={params.fastq_dir:q}/"$sample".fastq.gz
            total_reads=$(gzip -cd "$fastq" | awk 'NR % 4 == 1 {{ sub(/^@/, "", $1); print $1 }}' | LC_ALL=C sort -u | awk 'END {{ print NR + 0 }}')
            awk '{{ print $4, $3 - $2 }}' "$bed" /dev/null |
            LC_ALL=C sort -k1,1 -k2,2nr |
            awk -v sample="$sample" -v total_reads="$total_reads" '
                BEGIN {{ OFS = "\t" }}
                $2 ~ /^[0-9]+$/ && !seen[$1]++ {{
                    length_bp = $2 + 0
                    if (length_bp <= 20) count[1]++
                    else if (length_bp <= 35) count[2]++
                    else if (length_bp <= 50) count[3]++
                    else if (length_bp <= 100) count[4]++
                    else if (length_bp <= 250) count[5]++
                    else if (length_bp <= 500) count[6]++
                    else count[7]++
                }}
                END {{
                    print sample, total_reads, count[1]+0, count[2]+0, count[3]+0, count[4]+0, \
                        count[5]+0, count[6]+0, count[7]+0
                }}
            ' >> {output:q}
        done
        """

rule step_022_minimap2_direct_sr_mapping_against_pathogen_db_summarise:
    input:
        DIRECT_SR_MINIMAP2_BED,
    output:
        DIRECT_SR_MINIMAP2_PATHOGEN_SUMMARY,
    threads: 1
    shell:
        r"""
        awk -F '_' '{{ print $1, $2, $3 }}' {input:q} |
        sed -e 's/ GCF//g' -e 's/ GCA//g' |
        awk '
            BEGIN {{ OFS = " " }}
            {{
                sep = ""
                for (i = 1; i <= NF; i++) {{
                    if (length($i) > 2) {{
                        printf "%s%s", sep, $i
                        sep = " "
                    }}
                }}
                print ""
            }}
        ' |
        LC_ALL=C sort |
        uniq -c |
        awk -v sample={wildcards.sample:q} '
            BEGIN {{ OFS = "\t"; print "Sample", "read_count", "pathogen" }}
            {{
                count = $1
                sub(/^[[:space:]]*[0-9]+[[:space:]]+/, "", $0)
                print sample, count, $0
            }}
        ' > {output:q}
        """

rule step_023_minimap2_direct_long_sr_combine:
    input:
        minimap2=DIRECT_MINIMAP2_BED,
        minimap2_sr=DIRECT_SR_MINIMAP2_BED,
        fastq=os.path.join(config["fastq_dir"], "{sample}.fastq.gz"),
    output:
        DIRECT_LONG_SR_READ_MATRIX,
    run:
        import gzip
        from Bio import SeqIO

        def read_assignments(bed_path):
            assignments = {}
            with open(bed_path) as bed_file:
                for line in bed_file:
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 4:
                        continue
                    name_parts = fields[0].split("_")
                    if len(name_parts) < 2:
                        continue
                    genus = name_parts[0]
                    species = next((part for part in name_parts[1:3] if len(part) > 2), None)
                    if species is None:
                        continue
                    assignments.setdefault(fields[3], set()).add((genus, species))
            return assignments

        minimap2_assignments = read_assignments(input.minimap2)
        minimap2_sr_assignments = read_assignments(input.minimap2_sr)
        read_ids = sorted(set(minimap2_assignments) | set(minimap2_sr_assignments))
        read_id_set = set(read_ids)
        read_lengths = {}
        with gzip.open(input.fastq, "rt") as fastq_file:
            for record in SeqIO.parse(fastq_file, "fastq"):
                if record.id in read_id_set:
                    read_lengths[record.id] = len(record.seq)
        missing_read_lengths = read_id_set - read_lengths.keys()
        if missing_read_lengths:
            raise ValueError(
                f"Missing FASTQ lengths for {len(missing_read_lengths)} mapped reads, "
                f"including {next(iter(missing_read_lengths))}"
            )

        with open(output[0], "w") as matrix:
            matrix.write(
                "sample_id\tread_id\tread_length_bp\tminimap2_sr_genus_species"
                "\tminimap2_genus_species\n"
            )
            for read_id in read_ids:
                minimap2_taxa = sorted(minimap2_assignments.get(read_id, set()))
                minimap2_sr_taxa = sorted(minimap2_sr_assignments.get(read_id, set()))
                minimap2_genus_species = ";".join(
                    sorted({f"{genus}_{species}" for genus, species in minimap2_taxa})
                )
                minimap2_sr_genus_species = ";".join(
                    sorted({f"{genus}_{species}" for genus, species in minimap2_sr_taxa})
                )
                matrix.write(
                    f"{wildcards.sample}\t{read_id}\t{read_lengths[read_id]}"
                    f"\t{minimap2_sr_genus_species}\t{minimap2_genus_species}\n"
                )

rule step_024_minimap2_direct_long_sr_combine_summarise:
    input:
        matrices=expand(DIRECT_LONG_SR_READ_MATRIX, sample=SAMPLES),
    output:
        MINIMAP2_RESULTS,
    run:
        required_fields = {
            "sample_id",
            "read_id",
            "minimap2_sr_genus_species",
            "minimap2_genus_species",
        }
        read_species = {}
        for path in input.matrices:
            with open(path, newline="") as matrix:
                reader = csv.DictReader(matrix, delimiter="\t")
                if not reader.fieldnames or not required_fields.issubset(reader.fieldnames):
                    raise ValueError(f"Missing required matrix columns in {path}")
                for row in reader:
                    sample_id = (row["sample_id"] or "").strip()
                    read_id = (row["read_id"] or "").strip()
                    if not sample_id or not read_id:
                        continue
                    species = set()
                    for field in ("minimap2_sr_genus_species", "minimap2_genus_species"):
                        species.update(
                            value.strip()
                            for value in (row[field] or "").split(";")
                            if value.strip()
                        )
                    if species:
                        read_species.setdefault((sample_id, read_id), set()).update(species)

        species_reads = {}
        for read_key, assignments in read_species.items():
            if len(assignments) == 1:
                sample_id = read_key[0]
                species = next(iter(assignments))
                species_reads.setdefault((sample_id, species), set()).add(read_key)

        with open(output[0], "w", newline="") as summary:
            writer = csv.writer(summary, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "genus_species", "non_duplicated_read_count"])
            for (sample_id, species), read_keys in sorted(
                species_reads.items(),
                key=lambda item: (item[0][0], -len(item[1]), item[0][1]),
            ):
                if len(read_keys) > 10:
                    writer.writerow([sample_id, species, len(read_keys)])

rule step_025_bowtie2_direct_sr_mapping_against_pathogen_db:
    input:
        fastq=os.path.join(config["fastq_dir"], "{sample}.fastq.gz"),
        index=expand(
            config["pathogen_bowtie2_index"] + ".{suffix}.bt2l",
            suffix=["1", "2", "3", "4", "rev.1", "rev.2"],
        ),
    output:
        bam=temp(BOWTIE2_DIRECT_SR_BAM),
        bai=temp(BOWTIE2_DIRECT_SR_BAI),
        bed=BOWTIE2_DIRECT_SR_BED,
        log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.direct_bowtie2_sr.log")),
    benchmark:
        BOWTIE2_DIRECT_SR_BENCHMARK
    threads: 24
    shell:
        r"""
        bowtie2 --end-to-end --very-sensitive -L 15 -N 1 \
            -p {threads} \
            -x {config[pathogen_bowtie2_index]:q} \
            -U {input.fastq:q} 2> {output.log:q} |
        samtools view -u -F 4 -q 20 - 2>> {output.log:q} |
        samtools sort -o {output.bam:q} - 2>> {output.log:q}
        samtools index {output.bam:q} {output.bai:q} 2>> {output.log:q}
        samtools view -b -F 2308 {output.bam:q} 2>> {output.log:q} |
        bedtools bamtobed -i stdin > {output.bed:q} 2>> {output.log:q}
        """

rule step_026_bowtie2_direct_sr_mapping_against_pathogen_db_read_length:
    input:
        samples=config["samples"],
        beds=expand(BOWTIE2_DIRECT_SR_BED, sample=SAMPLES),
        fastqs=expand(os.path.join(config["fastq_dir"], "{sample}.fastq.gz"), sample=SAMPLES),
    output:
        BOWTIE2_DIRECT_SR_READ_LENGTHS,
    params:
        fastq_dir=config["fastq_dir"],
    threads: 1
    shell:
        r"""
        shopt -s nullglob
        printf 'Sample\ttotal_number_of_reads\treads_0-20bp\treads_21-35bp\treads_36-50bp\treads_51-100bp\treads_101-250bp\treads_251-500bp\treads_501+bp\n' > {output:q}
        for bed in {input.beds:q}; do
            sample_dir=$(dirname "$bed")
            sample=$(basename "$sample_dir")
            fastq={params.fastq_dir:q}/"$sample".fastq.gz
            total_reads=$(gzip -cd "$fastq" | awk 'NR % 4 == 1 {{ sub(/^@/, "", $1); print $1 }}' | LC_ALL=C sort -u | awk 'END {{ print NR + 0 }}')
            awk '{{ print $4, $3 - $2 }}' "$bed" /dev/null |
            LC_ALL=C sort -k1,1 -k2,2nr |
            awk -v sample="$sample" -v total_reads="$total_reads" '
                BEGIN {{ OFS = "\t" }}
                $2 ~ /^[0-9]+$/ && !seen[$1]++ {{
                    length_bp = $2 + 0
                    if (length_bp <= 20) count[1]++
                    else if (length_bp <= 35) count[2]++
                    else if (length_bp <= 50) count[3]++
                    else if (length_bp <= 100) count[4]++
                    else if (length_bp <= 250) count[5]++
                    else if (length_bp <= 500) count[6]++
                    else count[7]++
                }}
                END {{
                    print sample, total_reads, count[1]+0, count[2]+0, count[3]+0, count[4]+0, \
                        count[5]+0, count[6]+0, count[7]+0
                }}
            ' >> {output:q}
        done
        """

rule step_027_bowtie2_direct_sr_mapping_against_pathogen_db_summarise:
    input:
        BOWTIE2_DIRECT_SR_BED,
    output:
        BOWTIE2_DIRECT_SR_PATHOGEN_SUMMARY,
    threads: 1
    shell:
        r"""
        awk -F '_' '{{ print $1, $2, $3 }}' {input:q} |
        sed -e 's/ GCF//g' -e 's/ GCA//g' |
        awk '
            BEGIN {{ OFS = " " }}
            {{
                sep = ""
                for (i = 1; i <= NF; i++) {{
                    if (length($i) > 2) {{
                        printf "%s%s", sep, $i
                        sep = " "
                    }}
                }}
                print ""
            }}
        ' |
        LC_ALL=C sort |
        uniq -c |
        awk -v sample={wildcards.sample:q} '
            BEGIN {{ OFS = "\t"; print "Sample", "read_count", "pathogen" }}
            {{
                count = $1
                sub(/^[[:space:]]*[0-9]+[[:space:]]+/, "", $0)
                print sample, count, $0
            }}
        ' > {output:q}
        """

rule step_028_circos:
    input:
        summary=MINIMAP2_SPECIES_MAPPING_SUMMARY,
        beds=SPECIES_BED_MANIFEST,
        bed_dir=SPECIES_BED_DIR,
        script=CIRCOS_SCRIPT,
        config=CIRCOS_CONFIG,
    output:
        plots=directory(CIRCOS_OUTPUT_DIR),
        tool_log=temp(os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.circos.log")),
    params:
        genbank_dir=GENBANK_DIR,
        tool_log=os.path.join(OUTPUT_DIR, "raw_files", "{sample}", "{sample}.circos.log.incomplete"),
    threads: 1
    benchmark:
        CIRCOS_BENCHMARK
    run:
        os.makedirs(output[0], exist_ok=True)
        mapped_species = set()
        with open(input.summary, newline="") as summary:
            reader = csv.DictReader(summary, delimiter="\t")
            required = {"Species", "Primary_mapped_reads"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError(f"Missing required columns in {input.summary}")
            for row in reader:
                if int(row["Primary_mapped_reads"]) > 0:
                    mapped_species.add(row["Species"])

        print(f"Tool log: {params.tool_log}", file=sys.stderr)
        with open(input.beds, newline="") as beds, open(params.tool_log, "w") as log_file:
            reader = csv.DictReader(beds, delimiter="\t")
            required = {"sample_id", "genus_taxon_id", "species", "bed_path"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError(f"Missing required columns in {input.beds}")
            plotted = set()
            for row in reader:
                species = row["species"]
                taxon_id = row["genus_taxon_id"]
                bed_path = row["bed_path"]
                plot_key = (species, taxon_id)
                if species not in mapped_species or plot_key in plotted:
                    continue
                genbank = os.path.join(params.genbank_dir, f"{species}.gbk")
                if not os.path.isfile(genbank):
                    log_file.write(f"Skipping {species} ({taxon_id}): GenBank file not found: {genbank}\n")
                    continue
                if not os.path.isfile(bed_path):
                    log_file.write(f"Skipping {species} ({taxon_id}): BED file not found: {bed_path}\n")
                    continue
                plot_dir = os.path.join(output[0], f"{species}_{taxon_id}")
                subprocess.run(
                    [
                        sys.executable,
                        input.script,
                        genbank,
                        "--bed",
                        bed_path,
                        "--config",
                        input.config,
                        "--output-dir",
                        plot_dir,
                    ],
                    check=True,
                    stdout=log_file,
                    stderr=subprocess.STDOUT,
                )
                plotted.add(plot_key)
        os.replace(params.tool_log, output.tool_log)



rule step_100_collect_benchmarks:
    input:
        counts=expand(COUNT_BENCHMARK, sample=SAMPLES),
        kraken=expand(KRAKEN_BENCHMARK, sample=SAMPLES),
        bracken=expand(BRACKEN_BENCHMARK, sample=SAMPLES),
        krona=expand(KRONA_BENCHMARK, sample=SAMPLES),
        extract=expand(EXTRACT_READS_BENCHMARK, sample=SAMPLES),
        genus_mapping=expand(GENUS_MAPPING_BENCHMARK, sample=SAMPLES),
        species_mapping=expand(SPECIES_MAPPING_BENCHMARK, sample=SAMPLES),
        direct_minimap2=expand(DIRECT_MINIMAP2_BENCHMARK, sample=SAMPLES),
        direct_sr_minimap2=expand(DIRECT_SR_MINIMAP2_BENCHMARK, sample=SAMPLES),
        bowtie2_direct=expand(BOWTIE2_DIRECT_SR_BENCHMARK, sample=SAMPLES),
        circos=expand(CIRCOS_BENCHMARK, sample=SAMPLES),
    output:
        counts=COUNT_BENCHMARK_SUMMARY,
        kraken=KRAKEN_BENCHMARK_SUMMARY,
        bracken=BRACKEN_BENCHMARK_SUMMARY,
        krona=KRONA_BENCHMARK_SUMMARY,
        extract=EXTRACT_READS_BENCHMARK_SUMMARY,
        genus_mapping=GENUS_MAPPING_BENCHMARK_SUMMARY,
        species_mapping=SPECIES_MAPPING_BENCHMARK_SUMMARY,
        direct_minimap2=DIRECT_MINIMAP2_BENCHMARK_SUMMARY,
        direct_sr_minimap2=DIRECT_SR_MINIMAP2_BENCHMARK_SUMMARY,
        bowtie2_direct=BOWTIE2_DIRECT_SR_BENCHMARK_SUMMARY,
        circos=CIRCOS_BENCHMARK_SUMMARY,
    run:
        import csv

        sources = (
            ("step_001_count_reads", input.counts, output.counts),
            ("step_004_kraken2", input.kraken, output.kraken),
            ("step_005_bracken", input.bracken, output.bracken),
            ("step_006_krona", input.krona, output.krona),
            ("step_007_extract_reads", input.extract, output.extract),
            ("step_008_map_reads_to_genus", input.genus_mapping, output.genus_mapping),
            ("step_009_map_reads_to_species", input.species_mapping, output.species_mapping),
            ("step_017_minimap2_direct_mapping_against_pathogen_db", input.direct_minimap2, output.direct_minimap2),
            ("step_020_minimap2_direct_sr_mapping_against_pathogen_db", input.direct_sr_minimap2, output.direct_sr_minimap2),
            ("step_023_bowtie2_direct_sr_mapping_against_pathogen_db", input.bowtie2_direct, output.bowtie2_direct),
            ("step_011_circos", input.circos, output.circos),
        )

        for rule_name, paths, summary_path in sources:
            with open(summary_path, "w", newline="") as summary:
                writer = csv.writer(summary, delimiter="\t", lineterminator="\n")
                benchmark_header = None

                for sample_id, path in zip(SAMPLES, paths):
                    with open(path, newline="") as benchmark:
                        reader = csv.reader(benchmark, delimiter="\t")
                        header = next(reader, None)
                        if not header:
                            raise ValueError(f"Empty benchmark file: {path}")
                        if benchmark_header is None:
                            benchmark_header = header
                            writer.writerow(["sample_id", "rule", *header])
                        elif header != benchmark_header:
                            raise ValueError(f"Benchmark columns differ in {path}")

                        for row in reader:
                            writer.writerow([sample_id, rule_name, *row])

##
