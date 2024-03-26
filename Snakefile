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
IDS = list(samples["ID"])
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

localrules: all, install_mpranalyze

def pca_files(wildcards):
    if 'pca' in config.keys():
        f = expand("results/pca/{method}_{scale}/pca.rds", method=config['dedup_methods'], scale = ['linear', 'log'])
    else:
        f = []
    return(f)

def mpranalyze_files(wildcards):
    if 'mpranalyze' in config.keys():
        f = expand("results/mpranalyze/{analysis}_mpra_results.csv", analysis=config['mpranalyze'])
    else:
        f = []
    return(f)

rule all:
    input:
        expand("results/counts/mpra_count_table.{method}.csv", method=config['dedup_methods']),
        "results/mpra_reads_stats.csv",
        "results/mpra-qc-report.html",
        mpranalyze_files,
        pca_files
    run:
        print("hello world! we did it!")


rule all_mpranalyze:
    input:
        mpranalyze_files
    run:
        print("hello world! we did it!")

rule all_pca:
    input:
        pca_files
    run:
        print("hello world! we did it!")

rule install_mpranalyze:
    output: "results/mpranalyze/installed.done"
    conda: "envs/mpranalyze.yaml"
    shell:
        """
        R --vanilla -e 'devtools::install_github("robinmeyers/MPRAnalyze", ref = "random-effects")'
        if [ $? == 0 ]; then
            touch {output}
        else
            exit 1
        fi
        """

rule pca:
    input:
        activity = "results/counts/mpra_activity_table.{method}.csv"
    output:
        rds = "results/pca/{method}_{scale}/pca.rds"
    params:
        out_dir = "results/pca/{method}_{scale}"
    conda: "envs/pca.yaml"
    script: "scripts/mpra_pca.R"

rule activity_table:
    input:
        counts = "results/counts/mpra_count_table.{method}.csv"
    output:
        activity = "results/counts/mpra_activity_table.{method}.csv",
        activity_vst = "results/counts/mpra_activity_table.vst.{method}.csv"
    conda: "envs/pca.yaml"
    script: "scripts/activity_table.R"

rule mpranaylze:
    input:
        mpranalyze = "results/mpranalyze/installed.done",
        counts = lambda wildcards: "results/counts/mpra_count_table." + config['mpranalyze'][wildcards.analysis]['umi_method'] + ".csv"
    output:
        results = "results/mpranalyze/{analysis}_mpra_results.csv"
    params:
        out_dir = "results/mpranalyze/{analysis}"
    threads: lambda wildcards: config['mpranalyze'][wildcards.analysis]['threads'] if "threads" in config['mpranalyze'][wildcards.analysis].keys() else config['threads']
    conda: "envs/mpranalyze.yaml"
    log: "results/mpranalyze/{analysis}_mpra_results.log"
    resources:
        mem_mb = lambda wildcards, threads: 2000*threads
    script: "scripts/mpranalyze_wrapper.R"

rule create_report:
    input:
        stats = "results/mpra_reads_stats.csv",
        counts = expand("results/counts/mpra_count_table.{method}.csv", method = config['dedup_methods'])
    output:
        "results/mpra-qc-report.html"
    script:
        "reports/mpra-qc-report.Rmd"


rule get_process_stats:
    input:
        alns=expand("reads/alns/{sample}.bam", sample=SAMPLES),
        dedup=expand("results/counts/{method}/{sample}.txt", sample=SAMPLES, method=config['dedup_methods'])
    output:
        "results/mpra_reads_stats.csv"
    # params:
    #     # ids = ','.join(IDS),
    #     samples = ','.join(SAMPLES)
    shell:
        "python scripts/mpra_process_stats.py "
        "{output} {config[samplesheet]}"

rule combine_counts:
    input:
        expand("results/counts/{{method}}/{sample}.txt",sample=SAMPLES)
    output:
        combined_csv = "results/counts/mpra_count_table.{method}.csv"
    params:
        library_fasta = "ref/barcodes.fa",
        samples = ','.join(SAMPLES),
        input_string = ','.join(expand("results/counts/{{method}}/{sample}.txt",sample=SAMPLES))
    log: "results/counts/mpra_count_table.{method}.log"
    resources:
        mem_mb= 4000
    shell:
        "python scripts/combine_barcode_counts.py {params.library_fasta} "
        "{params.input_string} {output.combined_csv} > {log} 2>&1"
        

# rule trim_reads:
#     input:
#         reads = "reads/umi/{sample}.fastq.gz"
#     output:
#         reads = temp("reads/trim/{sample}.fastq.gz")
#     threads: THREADS
#     params:
#         barcode_len = config['barcode']['length']
#     conda: "envs/mpra_env.yaml"
#     shell:
#         "cutadapt -l {params.barcode_len} -j {threads} "
#         "-o {output.reads} {input.reads}"


# def get_fqs(wildcards):


#     fq_prefix = os.path.join("reads/", wildcards.sample)
#     suffix = glob_wildcards(fq_prefix + "{suffix, .*R1.*}.fastq.gz")
#     if len(suffix.suffix) == 0:
#         return {'read1': fq_prefix + "_R1.fastq.gz",
#                 # 'index1': fq_prefix + "_I1.fastq.gz",
#                 'index2': fq_prefix + "_I2.fastq.gz"}
#     else :
#         return {'read1': fq_prefix + suffix.suffix[0] + ".fastq.gz",
#                 # 'index1': fq_prefix + re.sub("R1", "I1", suffix.suffix[0]) + ".fastq.gz",
#                 'index2': fq_prefix + re.sub("R1", "I2", suffix.suffix[0]) + ".fastq.gz"}



# def get_umi_end(wildcards):
#     if 'UMI_End' in samples and not pd.isnull(samples.UMI_End[wildcards.sample]):
#         return samples.UMI_End[wildcards.sample]
#     else:
#         return config['umi']['end']

# rule extract_umi_from_index:
#     input: unpack(get_fqs)
#     output:
#         temp("reads/umi/{sample}.fastq.gz")
#     params:
#         umi_len=config['umi']['length'],
#         umi_end=get_umi_end
#     conda: "envs/mpra_env.yaml"
#     shell:
#         "python3 scripts/extract_umi.py "
#         "--length {params.umi_len} --end {params.umi_end} --index_file {input.index2} "
#         "{input.read1} {output}"


def get_umi_unit(wildcards):
    if ("umi_unit" in samples and not pd.isna(samples[(samples.Sample == wildcards.sample)].umi_unit.iat[0])):
        umi_unit = samples[(samples.Sample == wildcards.sample)].umi_unit.iat[0]
    else:
        umi_unit = config['umi']['unit']
    return(umi_unit)


def get_fastq_for_index(wildcards):

    fastq_id = samples[(samples.Sample == wildcards.sample)].ID.iat[0]
    
    umi_unit = get_umi_unit(wildcards)
    read_unit = re.search(r"(R[12])(I[12])", umi_unit).group(1)

    fq = list(filter(re.compile("^" + config['fastqs'] + "/" + fastq_id + "(_S[0-9]+)?(_L[0-9]+)?_" + read_unit + "(_001)?\.fastq\.gz$").search, 
        glob.glob(os.path.join(config['fastqs'], "*.fastq.gz"), recursive=True)))
    
    if len(fq) == 0:
        raise ValueError(fastq_id + " has no matching input fastq file")

    return (fq)


rule extract_index:
    input: get_fastq_for_index
    output: "reads/index/{sample}_{unit}.fastq.gz"
    params:
        umi_unit = get_umi_unit
    run:
        import gzip
        from Bio import SeqIO

        def make_index_fastq(input_file, output_file, index):
            
            with gzip.open(input_file, "rt") as input_handle, gzip.open(output_file, "wt") as output_handle:
                for record in SeqIO.parse(input_handle, "fastq"):
                
                    index_match = re.search(r"([ACGTN]+)(?:\+([ACGTN]+))?$", record.description)
                    
                    if index == "I1":
                        index_seq = index_match.group(1)
                    if index == "I2":
                        index_seq = index_match.group(2)

                    index_quality_scores = [40] * len(index_seq)

                    # Create a new SeqRecord with the sequence and quality scores
                    index_record = SeqRecord(Seq(index_seq), id=record.id, name=record.name, description=record.description)

                    # Set the quality scores in the letter_annotations dictionary
                    index_record.letter_annotations["phred_quality"] = index_quality_scores

                    SeqIO.write(index_record, output_handle, "fastq")

        index = re.search(r"(R[12])(I[12])", params.umi_unit).group(2)
        
        make_index_fastq(str(input), str(output), index)


def get_fastqs(wildcards):
    fastq_id = samples[(samples.Sample == wildcards.sample)].ID.iat[0]
    

    r1 = list(filter(re.compile("^" + config['fastqs'] + "/" + fastq_id + "(_S[0-9]+)?(_L[0-9]+)?_" + config['barcode']['unit'] + "(_001)?\.fastq\.gz$").search, 
        glob.glob(os.path.join(config['fastqs'], "*.fastq.gz"), recursive=True)))
    
    umi_unit = get_umi_unit(wildcards)

    if re.match(r"R[12]I[12]", umi_unit):
        r2 = [os.path.join("reads/index/", wildcards.sample + "_" + umi_unit + ".fastq.gz")]
    else:
        r2 = list(filter(re.compile("^" + config['fastqs'] + "/" + fastq_id + "(_S[0-9]+)?(_L[0-9]+)?_" + umi_unit + "(_001)?\.fastq\.gz$").search, 
            glob.glob(os.path.join(config['fastqs'], "*.fastq.gz"), recursive=True)))

    if len(r1) == 0:
        raise ValueError(fastq_id + " has no matching input fastq file")
    if len(r1) != len(r2):
        raise ValueError(fastq_id + " has different numbers of R1 and R2 fastq files")
    return {"read1": sorted(r1), "read2": sorted(r2)}


rule extract_umi_and_trim:
    input: unpack(get_fastqs)
    output:
        "reads/trim/{sample}.fastq.gz"
    params:
        bc_pattern = lambda wildcards: config['barcode']['pattern'],
        umi_pattern = lambda wildcards: config['umi']['pattern']
    log: "reads/trim/{sample}.log"
    shell: 
        "umi_tools extract --extract-method regex "
        "--bc-pattern {params.bc_pattern} "
        "--bc-pattern2 {params.umi_pattern} "
        "--stdin {input.read1} --read2-in {input.read2} --stdout {output} --log {log}"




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
    params:
        index = LIBRARY_BASENAME,
        orientation = get_bc_orientation,
        mismatches = config['barcode']['mismatches']
    log: "reads/alns/{sample}.log"
    threads: THREADS
    resources:
        mem_mb = 4000
    shell:
        "bowtie --sam -v {params.mismatches} -y --best {params.orientation} "
        "-t -p {threads} {params.index} {input.fastq} {output.sam} > {log} 2>&1"

rule count_barcodes:
    input:
        bam="reads/alns/{sample}.bam",
        bamidx="reads/alns/{sample}.bam.bai"
    output:
        counts="results/counts/{method}/{sample}.txt",
    log: "results/counts/{method}/{sample}.log"
    resources:
        mem_mb = config['umi']['mem'] if 'mem' in config['umi'].keys() else 4000 #8000
    shell:
        "umi_tools count --per-contig --method={wildcards.method} "
        "--log={log} " #--output-stats=./dedup/{wildcards.sample}.{wildcards.method} "
        "--stdin={input.bam} --stdout={output.counts}"

rule sam_to_bam_sort:
    input:
        "{directory}{sample}.sam"
    output:
        "{directory}{sample}.bam"
    threads: THREADS
    shell:
        "samtools view -b --threads {threads} {input} | "
        "samtools sort -@ {threads}  -o {output}"


rule samtools_index:
    input:
        "{directory}{sample}.bam"
    output:
        "{directory}{sample}.bam.bai"
    threads: THREADS
    shell:
        "samtools index -@ {threads} {input}"



