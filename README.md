# MPRA: snakemake workflow

[![Snakemake](https://img.shields.io/badge/snakemake-≥3.12.0-brightgreen.svg)](https://snakemake.bitbucket.io)
[![Build Status](https://travis-ci.org/snakemake-workflows/mpra-snakemake.svg?branch=master)](https://travis-ci.org/snakemake-workflows/mpra-snakemake)

This is a workflow built in snakemake to process sequencing reads from an MPRA experiment. Starting from raw sequencing reads, the pipeline will map against a reference file of barcodes, remove PCR duplicates, and provide summarized count tables.

## Authors

* Robin Meyers (@robinmeyers)

## Usage

### Step 1: Install workflow

Clone the repo with

```
git clone <repo> <directory>
```

Install the conda environment with conda (or mamba if installed)

```
conda env create -f envs/conda.yaml -n mpra-snakemake
```

and activate

```
conda activate mpra-snakemake
```


### Step 2: Configure workflow

Configure the workflow according to your needs via editing the file `config.yaml`.

#### Samplesheet

The pipeline expects a `csv` file path in the `samples:` section of the config. This file must have the following columns:

- `Sample`: sample name to be used in all output files
- `ID`: fastq file prefix of the sample

`Samples` beginning with `pDNA` will be treated as measurements of the plasmid DNA barcode abundances.

#### Barcode/UMI positions

The positions of the MPRA barcode and UMI on the sequencing reads are specified in the config file. There are two components to this specification. The first is the sequencing `unit` (e.g. R1, I2), and the second is the position on that unit described using `pattern` following the `umi-tools` documentation. Lastly the `orientation` of the barcode must be specified as `for` or `rev`.

If the UMI is on an index read, and you do not have a separate fastq file for the index reads (for example if you are using fastqs generated automatically by BaseSpace), you can instead extract the UMI from read header of another fastq file. For example if the UMI is on I2, and the index is listed in the header of R1, you can use `unit:R1I2` in the UMI section of the config file. This words for any combination of `R[12]I[12]`.


Example of the index reads listed in the header of `R1`:
```
@M02357:602:000000000-CDJPH:1:1101:20977:1920 1:N:0:ATTACTCG+TATAGCCTGTACCTGTGGAC
CCAGAGTGAGTGCAGCTAGCGGGCGTAGCGCTTCATGGCTTTGTGCAGCT
+
-8,--CE9,9E<FC,FFA<C@++++8@:C@FF@@,6,9CC@E@F8<,6CC
```

If you have samples for which the UMI unit differs from what is specified in the config file, you may include a `umi_unit` column in the samplesheet to override the config file for those specific samples.


#### MPRAnalyze


Comment out the `pca` and `mpranalyze` config blocks if only running pDNA cloning QC samples.

```
mpranalyze:
  interaction: # used to name the output directory. Add additional config blocks to run more tests.
    threads: 8 # cpus used to run MPRAnalyze
    umi_method: directional # which UMI deduplication method to use for counts
    min_barcodes: 5 # minimum number of barcodes with non-zero counts that must be present to analyze group
    sample_csv: samples.csv # sample metadata file with sample variables
    element_csv: elements.csv # element metadata sheet with element variables
    element_group: element_group # which element variable should be used to group barcodes (one test is run per group)
    element_variables: # list of element variables used in test design
      - allele
    sample_id: Sample # column name in samples_csv listing the sample ID
    sample_variables: $ list of sample variables used in test design
      - timepoint
    variable_levels: # lists of factor levels (first will be used as reference level) per variable
      allele:
        - ref
        - alt
      timepoint:
        - D0
        - D3
        - D6
    dna_design: "~ barcode" # dna design formula
    rna_design: "~ timepoint + allele + timepoint:allele" # rna design formula
    reduced_design: "~ timepoint + allele" # formula of reduced rna design
    force_nested: True # use caution if False
```


### Step 3: Commit changes (optional)


Check out a new branch, set it to track a remote branch, and commit changes.

```
git checkout -b config
git branch -u origin/main
git add config.yaml samples.csv
git commit -m "update config"

```

Future changes can be ammended to this commit with `git add` and `git commit --ammend`.

Following this workflow allows you to easily pull updates from the remote repo with 

```
git pull --rebase
```

### Step 4: Execute workflow

Test your configuration by performing a dry-run via

    snakemake --use-conda --conda-frontend mamba -npr

Execute the workflow locally via

    snakemake --use-conda --conda-frontend mamba -pr --cores <N>

using `N` cores (pick a number) or run it in a cluster environment using snakemake profiles via

    snakemake --use-conda --conda-frontend mamba --profile slurm -pr --jobs 100


## Testing

Tests cases are in the subfolder `.test`.
