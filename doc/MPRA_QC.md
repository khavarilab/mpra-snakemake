## QCing an MPRA miseq library

Pre-reqs:
Install basespace CLI
Install bcl2fastq2 (or you can use the module on SCG with `ml load bcl2fastq2`)
Install a conda distribution (recommend miniconda, and preferably install mamba)
Some knowledge of how to configure and run a snakemake pipeline for your compute environment

1. Download miseq run using the run ID from basespace:

```
cd /oak/stanford/groups/khavari/users/rmmeyers/data/basespace
mkdir 20230310_MHC_pDNA_Rd1_QC
cd 20230310_MHC_pDNA_Rd1_QC

bs download run -i 254154935 -o .
```

2. Convert bcl to fastq files including index reads

```
bcl2fastq --create-fastq-for-index-reads
```

This generates the fastq files under `Data/Intensities/BaseCalls`

3. Clone snakemake into separate directory

```
cd ~/projects/mpra-experiments
git clone git@github.com:robinmeyers/mpra-snakemake.git MHC_20230309
cd MHC_20230309
```


4. Copy fastq files to this location

```
mkdir fastqs
cp /oak/stanford/groups/khavari/users/rmmeyers/data/basespace/20230310_MHC_pDNA_Rd1_QC/Data/Intensities/BaseCalls/*fastq.gz fastqs/
```

5. Edit a sample sheet with the following format. The Sample name must start with "pDNA"

samples.csv
```
Sample,ID
pDNA_Rd1_QC,Undetermined
```

6. Edit the barcode element metadata file with the following format

elements.csv
```
id,barcode
main_rs114184367_ref_01,ACTGGTTAGCGGTCTT
main_rs114184367_ref_02,ATATTCAAGTCTCCTC
main_rs114184367_ref_03,AGATCCAAGGTGACGG
main_rs114184367_ref_04,AGAGTGAGATACATGA
main_rs114184367_ref_05,TCTCCGCAACGCAGTA
main_rs114184367_ref_06,CTGGTAGTGTGAGCTT
...
```

7. Edit the config file. Comment out the pca and mpranalyze blocks, if they are in your config.

config.yaml
```
# path to samplesheet
samplesheet: samples.csv

barcode_csv: elements.csv

fastqs: fastqs

threads: 4

# parameters for element barcode
barcode:
  unit: R1
  pattern: "'.{16}(?P<discard_1>.*)'"
  orientation: rev # relative to the read is the barcode in forward or reverse orientation
  mismatches: 1 # error rate/maximum number of mismatches

# parameters for transcript UMI
umi:
  unit: I2 # *S1_L001_<unit>_001.fastq.gz
  pattern: "'(?P<discard_1>.*)(?P<umi_1>.{12})'"
  # mem: 8000

dedup_methods: # unique/percentile/cluster/adjacency/directional
  - unique
  # - percentile
  # - cluster
  # - adjacency
  - directional
  ```

8. Install the conda environment

Replace the conda command with mamba if it is installed (recommended)
```
conda env create -n mpra-snakemake -f envs/conda.yaml
```

Activate
```
conda activate mpra-snakemake
```

9. Dry-run the pipeline

```
snakemake --use-conda -npr
```


10. Optional, but recommended. Check out a new branch for the configuration.

```
git checkout -b config
git branch -u origin/main
git add config.yaml
git commit -m "update config"
```

For future changes, repeat the `git add` and `git commit` steps. Use the `--amend` flag when commiting to amend the previous commit.


11. Execute the pipeline

Note you should have minimal knowledge of how run snakemake in your computing environment.

```
snakemake --use-conda --cores 1 -pr
```


If you collect additional pDNA sequencing data, simply copy the fastqs into the project directory, update the sample sheet, and re-execute the snakemake commands.



