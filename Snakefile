# The main entry point of your workflow.
# After configuring, running snakemake -n in a clone of this repository should successfully execute a dry-run of the workflow.


import glob
import pandas as pd
from snakemake.utils import validate, min_version




##### load config and sample sheets #####


configfile: "config.yaml"
# report: "report/workflow.rst"

validate(config, schema="schemas/config.schema.yaml")

samples = pd.read_csv(config['samplesheet']).set_index("Sample", drop=False)
validate(samples, schema="schemas/samples.schema.yaml")

SAMPLES = list(samples["Sample"])
NAMES = list(samples["ID"])
INDICES1 = list(samples["Index1"])
INDICES2 = list(samples["Index2"])

LIBRARY_FASTA = config['library_fasta']
LIBRARY_BASENAME = "bowtie/" + os.path.splitext(os.path.basename(LIBRARY_FASTA))[0]
LIBRARY_INDEX_DONEFILE = LIBRARY_BASENAME + ".done"

THREADS = config['threads']

# Allow users to fix the underlying OS via singularity.
#singularity: "docker://continuumio/miniconda3"


# include: "rules/other.smk"


wildcard_constraints:
    directory=".+\/",
    sample="[^\/]+",
    fqsuffix="_[RI]\d_\d{3}"


rule all:
    input:
        expand("results/mpra_count_table.{method}.csv", method=config['dedup_methods']),
        "mpra_reads_stats.csv"
    run:
        print("hello world! we did it!")



rule get_process_stats:
    input:
        alns=expand("reads/alns/{sample}.bam", sample=SAMPLES),
        dedeup=expand("results/counts/{sample}.{method}.txt", sample=SAMPLES, method=config['dedup_methods'])
    output:
        "mpra_reads_stats.csv"
    params:
        names = ','.join(NAMES),
        samples = ','.join(SAMPLES)
    shell:
        "python scripts/mpra_process_stats.py "
        "{output} {params.samples} --names {params.names}"

rule combine_counts:
    input:
        expand("results/counts/{sample}.{{method}}.txt",sample=SAMPLES)
    output:
        combined_csv = "results/mpra_count_table.{method}.csv"
    params:
        library_fasta = config['library_fasta'],
        names = ','.join(NAMES),
        samples = ','.join(SAMPLES)
    run:
        input_string = ','.join(input)
        shell("python scripts/combine_barcode_counts.py {params.library_fasta} "
              "{input_string} {output} --names {params.names}")
        

rule trim_reads:
    input:
        reads = "reads/umi/{sample}.fastq.gz"
    output:
        reads = temp("reads/trim/{sample}.fastq.gz")
    threads: THREADS
    params:
        barcode_len = config['barcode']['length']
    shell:
        "cutadapt -l {params.barcode_len} -j {threads} "
        "-o {output.reads} {input.reads}"

# rule extract_umi:
#     input:
#         "demux/{sample}.fastq.gz"
#     output:
#         "umi/{sample}.fastq.gz"
#     params:
#         umi_len = config['umi_len'],
#         umi_idx = config['umi_idx'],
#         umi_end = config['umi_end']
#     shell:
#         "python3 ~/Projects/MPRA/extract_umi.py "
#         "--length {params.umi_len} --end {params.umi_end} --index {params.umi_idx} "
#         "{input} {output}"

def get_fqs(wildcards):


    fq_prefix = os.path.join("reads/", wildcards.sample)
    suffix = glob_wildcards(fq_prefix + "{suffix, .*R1.*}.fastq.gz")
    if len(suffix.suffix) == 0:
        print("no files found")
        return {'read1': fq_prefix + "_R1.fastq.gz",
                'index1': fq_prefix + "_I1.fastq.gz",
                'index2': fq_prefix + "_I2.fastq.gz"}
    else :
        print("files found")
        return {'read1': fq_prefix + suffix.suffix[0] + ".fastq.gz",
                'index1': fq_prefix + re.sub("R1", "I1", suffix.suffix[0]) + ".fastq.gz",
                'index2': fq_prefix + re.sub("R1", "I2", suffix.suffix[0]) + ".fastq.gz"}


#     suffix_match = ".*_" + wildcards.suffix + ".*\.fastq\.gz"
#     print(suffix_match)
#     fq_file = glob(fq_prefix + "{suffix, *_suf*.fastq.gz}".format(suff )).suffix[0]
#     print(fq_suffix)
#     return fq_prefix + fq_suffix


rule extract_umi_from_index:
    input: unpack(get_fqs)
    output:
        temp("reads/umi/{sample}.fastq.gz")
    params:
        umi_len = config['umi']['length'],
        umi_end = config['umi']['position']
    shell:
        "python3 scripts/extract_umi.py "
        "--length {params.umi_len} --end 3 --index_file {input.index2} "
        "{input.read1} {output}"

rule bowtie_build:
    input:
        fasta = config['library_fasta']
    output:
        touch(LIBRARY_INDEX_DONEFILE)
    params:
        basename = LIBRARY_BASENAME
    shell:
        "ml load bowtie; "
        "bowtie-build {input.fasta} {params.basename}"

rule bowtie_align:
    input:
        donefile = LIBRARY_INDEX_DONEFILE,
        fastq = "reads/trim/{sample}.fastq.gz"
    output:
        sam = temp("reads/alns/{sample}.sam")
    threads: THREADS
    params:
        index = LIBRARY_BASENAME
    shell:
        "ml load bowtie; "
        "bowtie --sam -v 1 -y --best --nofw -t -p {threads} {params.index} {input.fastq} {output.sam}"

# rule dedup_umis:
#     input:
#         bam="alns/{sample}.bam",
#         bamidx="alns/{sample}.bam.bai"
#     output:
#         bam="dedup/{sample}.bam",
#         log="dedup/{sample}.log"

#     shell:
#         "umi_tools dedup --method=cluster  --stdin={input.bam} --stdout={output.bam} "
#         "--log={output.log} --output-stats=./dedup/{wildcards.sample}"

# rule get_barcode_counts:
#     input:
#         bam="dedup/{sample}.bam",
#         bamidx="dedup/{sample}.bam.bai"
#     output:
#         "counts/{sample}.txt"
#     shell:
#         "ml load samtools; "
#         "samtools idxstats {input.bam} > {output}"

rule count_barcodes:
    input:
        bam="reads/alns/{sample}.bam",
        bamidx="reads/alns/{sample}.bam.bai"
    output:
        counts="results/counts/{sample}.{method}.txt",
        log="reads/dedup/{sample}.{method}.log"
    shell:
        "umi_tools count --per-contig --method={wildcards.method} "
        "--log={output.log} " #--output-stats=./dedup/{wildcards.sample}.{wildcards.method} "
        "--stdin={input.bam} --stdout={output.counts}"

rule sam_to_bam_sort:
    input:
        "{directory}{sample}.sam"
    output:
        "{directory}{sample}.bam"
    threads: THREADS
    shell:
        "ml load samtools; "
        "samtools view -b --threads {threads} {input} | "
        "samtools sort -@ {threads}  -o {output}"


rule samtools_index:
    input:
        "{directory}{sample}.bam"
    output:
        "{directory}{sample}.bam.bai"
    threads: THREADS
    shell:
        "ml load samtools; "
        "samtools index -@ {threads} {input}"


rule demulitplex:
    input:
        fastq=config['undemux']
    output:
        protected(expand("reads/{sample}_{suffix}.fastq.gz",
        	suffix=['R1', 'I1', 'I2'],
            sample=[s for s,i1,i2 in zip(SAMPLES, INDICES1, INDICES2) if not pd.isna(i1) and not pd.isna(i2)]))
    params:
        sample_file=config['samplesheet']
    shell:
        "python scripts/demultiplex.py --rc2 --3p2 --outdir reads/ {input.fastq} {params.sample_file}"



# def get_fq(wildcards):
#     fq_prefix = os.path.join("raw/", wildcards.sample)
#     suffix_match = ".*_" + wildcards.suffix + ".*\.fastq\.gz"
#     print(suffix_match)
#     fq_file = glob(fq_prefix + "{suffix, *_suf*.fastq.gz}".format(suff )).suffix[0]
#     print(fq_suffix)
#     return fq_prefix + fq_suffix


# rule already_demuxed:
#     input:
#         read1=lambda wildcards: glob.glob("reads/" + wildcards.sample + "*_R1*.fastq.gz"),
#         index1=lambda wildcards: glob.glob("reads/" + wildcards.sample + "*_I1*.fastq.gz"),
#         index2=lambda wildcards: glob.glob("reads/" + wildcards.sample + "*_I2*.fastq.gz")
#     output:
#         read1="reads/demux/{sample}_R1.fastq.gz",
#         index1="reads/demux/{sample}_I1.fastq.gz",
#         index2="reads/demux/{sample}_I2.fastq.gz"
#     shell:
#         "cp {input.read1} {output.read1}; "
#         "cp {input.index1} {output.index1}; "
#         "cp {input.index2} {output.index2}"

# bowtie --sam -v 1 -y -a --best -t -p 16 bowtie/skin_mpra_lib_v2 umi/mpra_skin_v2_kc_sc_rep1_501_701.fastq.gz alns/mpra_skin_v2_kc_sc_rep1_501_701.sam



