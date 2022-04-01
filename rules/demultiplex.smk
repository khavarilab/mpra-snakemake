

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



