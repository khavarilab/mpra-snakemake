# The main entry point of your workflow.
# After configuring, running snakemake -n in a clone of this repository should successfully execute a dry-run of the workflow.


import glob
import pandas as pd
from snakemake.utils import validate, min_version
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq



##### load config and sample sheets #####


configfile: "config.yaml"
# report: "report/workflow.rst"

validate(config, schema="schemas/config.schema.yaml")

samples = pd.read_csv(config['samplesheet']).set_index("Sample", drop=False)
validate(samples, schema="schemas/samples.schema.yaml")

SAMPLES = list(samples["Sample"])
NAMES = list(samples["ID"])
INDICES1 = list(samples["Index1"]) if "Index1" in samples else []
INDICES2 = list(samples["Index2"]) if "Index2" in samples else []

LIBRARY_BASENAME = "ref/barcodes"
LIBRARY_INDEX_DONEFILE = LIBRARY_BASENAME + ".done"

THREADS = config['threads']

# Allow users to fix the underlying OS via singularity.
singularity: "docker://continuumio/miniconda3"


# include: "rules/other.smk"


wildcard_constraints:
    directory=".+\/",
    sample="[^\/]+",
    fqsuffix="_[RI]\d_\d{3}"


rule all:
    input:
        expand("results/mpra_count_table.{method}.csv", method=config['dedup_methods']),
        "results/mpra_reads_stats.csv",
        "results/mpra-qc-report.html"
    run:
        print("hello world! we did it!")

rule create_report:
    input:
        stats = "results/mpra_reads_stats.csv",
        counts = expand("results/mpra_count_table.{method}.csv", method = config['dedup_methods'])
    output:
        "results/mpra-qc-report.html"
    script:
        "reports/mpra-qc-report.Rmd"


rule get_process_stats:
    input:
        alns=expand("reads/alns/{sample}.bam", sample=SAMPLES),
        dedup=expand("results/counts/{sample}.{method}.txt", sample=SAMPLES, method=config['dedup_methods'])
    output:
        "results/mpra_reads_stats.csv"
    params:
        names = ','.join(NAMES),
        samples = ','.join(SAMPLES)
    conda: "envs/mpra_env.yaml"
    shell:
        "python scripts/mpra_process_stats.py "
        "{output} {params.samples} --names {params.names}"

rule combine_counts:
    input:
        expand("results/counts/{sample}.{{method}}.txt",sample=SAMPLES)
    output:
        combined_csv = "results/mpra_count_table.{method}.csv"
    params:
        library_fasta = "ref/barcodes.fa",
        names = ','.join(NAMES),
        input_string = ','.join(expand("results/counts/{sample}.{{method}}.txt",sample=SAMPLES))
    conda: "envs/mpra_env.yaml"
    shell:
        "python scripts/combine_barcode_counts.py {params.library_fasta} "
        "{params.input_string} {output} --names {params.names}"
        

rule trim_reads:
    input:
        reads = "reads/umi/{sample}.fastq.gz"
    output:
        reads = temp("reads/trim/{sample}.fastq.gz")
    threads: THREADS
    params:
        barcode_len = config['barcode']['length']
    conda: "envs/mpra_env.yaml"
    shell:
        "cutadapt -l {params.barcode_len} -j {threads} "
        "-o {output.reads} {input.reads}"


def get_fqs(wildcards):


    fq_prefix = os.path.join("reads/", wildcards.sample)
    suffix = glob_wildcards(fq_prefix + "{suffix, .*R1.*}.fastq.gz")
    if len(suffix.suffix) == 0:
        return {'read1': fq_prefix + "_R1.fastq.gz",
                'index1': fq_prefix + "_I1.fastq.gz",
                'index2': fq_prefix + "_I2.fastq.gz"}
    else :
        return {'read1': fq_prefix + suffix.suffix[0] + ".fastq.gz",
                'index1': fq_prefix + re.sub("R1", "I1", suffix.suffix[0]) + ".fastq.gz",
                'index2': fq_prefix + re.sub("R1", "I2", suffix.suffix[0]) + ".fastq.gz"}



def get_umi_end(wildcards):
    if 'UMI_End' in samples and not pd.isnull(samples.UMI_End[wildcards.sample]):
        return samples.UMI_End[wildcards.sample]
    else:
        return config['umi']['end']

rule extract_umi_from_index:
    input: unpack(get_fqs)
    output:
        temp("reads/umi/{sample}.fastq.gz")
    params:
        umi_len=config['umi']['length'],
        umi_end=get_umi_end
    conda: "envs/mpra_env.yaml"
    shell:
        "python3 scripts/extract_umi.py "
        "--length {params.umi_len} --end {params.umi_end} --index_file {input.index2} "
        "{input.read1} {output}"



rule make_library_fasta:
    input:
        barcode_csv = config['barcode_csv']
    output:
        fasta = "ref/barcodes.fa"
    run:
        feature_ref = pd.read_csv(input.barcode_csv).set_index("id", drop=False)
        feature_seqs = [SeqRecord(Seq(s), id=i, description='')
            for s, i in zip(feature_ref['barcode'], feature_ref['id'])]
        with open (output.fasta, 'w') as fa:
            SeqIO.write(feature_seqs, fa, "fasta")

rule bowtie_build:
    input:
        fasta = "ref/barcodes.fa"
    output:
        touch(LIBRARY_INDEX_DONEFILE)
    params:
        basename = LIBRARY_BASENAME
    conda: "envs/mpra_env.yaml"
    shell:
        "bowtie-build {input.fasta} {params.basename}"

def get_bc_orientation(wildcards):
    if 'BC_Orientation' in samples and not pd.isnull(samples.BC_Orientation[wildcards.sample]):
        orientation = samples.BC_Orientation[wildcards.sample]
    else:
        orientation = config['barcode']['orientation']

    if orientation == "for":
        return "--norc"
    else:
        return "--nofw"


rule bowtie_align:
    input:
        donefile = LIBRARY_INDEX_DONEFILE,
        fastq = "reads/trim/{sample}.fastq.gz"
    output:
        sam = temp("reads/alns/{sample}.sam")
    threads: THREADS
    params:
        index = LIBRARY_BASENAME,
        orientation = get_bc_orientation,
        mismatches = config['barcode']['mismatches']
    conda: "envs/mpra_env.yaml"
    shell:
        "bowtie --sam -v {params.mismatches} -y --best {params.orientation} -t -p {threads} {params.index} {input.fastq} {output.sam}"

rule count_barcodes:
    input:
        bam="reads/alns/{sample}.bam",
        bamidx="reads/alns/{sample}.bam.bai"
    output:
        counts="results/counts/{sample}.{method}.txt",
        log="reads/dedup/{sample}.{method}.log"
    conda: "envs/mpra_env.yaml"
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
    conda: "envs/mpra_env.yaml"
    shell:
        "samtools view -b --threads {threads} {input} | "
        "samtools sort -@ {threads}  -o {output}"


rule samtools_index:
    input:
        "{directory}{sample}.bam"
    output:
        "{directory}{sample}.bam.bai"
    threads: THREADS
    conda: "envs/mpra_env.yaml"
    shell:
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
    conda: "envs/mpra_env.yaml"
    shell:
        "python scripts/demultiplex.py --outdir reads/ {input.fastq} {params.sample_file}"



