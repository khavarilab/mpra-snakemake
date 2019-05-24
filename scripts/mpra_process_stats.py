

import os
import sys
import warnings
import re
import gzip
import glob
import subprocess


def create_sample_dict(samples, names):
    sample_dict = {}

    samples = samples.split(',')
    if names is None:
        names = samples
    else:
        names = names.split(',')

    for sample, name in zip(samples, names):
        
        sample_dict[sample] = {'name': name}

    return sample_dict

def collect_dedup_count(counts_file):

    n_deduped = 0
    
    with open(counts_file, 'r') as c:
        header = c.readline()
        for ref in c:
            n_deduped += int(ref.rstrip().split('\t')[1])

    c.close()

    return n_deduped

def collect_alns_count(alns_file):
    
    flagstat_output = subprocess.run('samtools flagstat ' + alns_file,
        stdout=subprocess.PIPE, shell=True)

    n_mapped = int(re.search("(\d+) \+ \d+ mapped", flagstat_output.stdout.decode()).group(1))

    return n_mapped

def collect_fastq_count(fastq_file):

    n_lines = subprocess.run('zcat ' + fastq_file + ' | wc -l',
        stdout=subprocess.PIPE, shell=True)

    n_reads = int(int(n_lines.stdout)/4)
    
    return n_reads


def write_counts_to_output(samples_stats, out_file, dedup_keys):


    with open(out_file, 'w') as o:

        print('sample', 'name', 'reads', 'mapped', *dedup_keys, sep=',', file=o)

        for sample in samples_stats.keys():

            sample_stats = samples_stats[sample]

            print(sample, sample_stats['name'], sample_stats['reads'], sample_stats['mapped'],
                *[sample_stats[d] if not sample_stats.get(d) is None else "" for d in dedup_keys],
                sep=',', file=o)

    o.close()




def process_stats(samples, fastq_dir, alns_dir, counts_dir, out_file, names):

    samples_stats = create_sample_dict(samples, names)

    dedup_keys = []

    for sample in samples_stats.keys():

        fastq_file = os.path.join(fastq_dir, sample + "_R1.fastq.gz")
        # if not os.path.isfile(fastq_file):
        #     fastq_file = glob.glob(os.path.join(fastq_dir, sample + "*R1*.fastq.gz"))[0]
        alns_file = os.path.join(alns_dir, sample + ".bam")
        counts_files = glob.glob(os.path.join(counts_dir, sample + "*.txt"))
        

        samples_stats[sample]['reads'] = collect_fastq_count(fastq_file)
        samples_stats[sample]['mapped'] = collect_alns_count(alns_file)
        

        for count_file in counts_files:
            dedup_method = re.search(sample + "\.?(.*).txt", count_file).group(1)
            dedup_key = "dedup"
            if dedup_method != "":
                dedup_key += "_" + dedup_method
            if not dedup_key in dedup_keys: dedup_keys.append(dedup_key)
            samples_stats[sample][dedup_key] = collect_dedup_count(count_file)

        print(samples_stats)


    
    write_counts_to_output(samples_stats, out_file, dedup_keys)


if __name__ == "__main__":

##############################################################################
    # Initiates argument parser
    import argparse

    parser = argparse.ArgumentParser(description='Collapse multiple files containing barcode counts')


    parser.add_argument('out_file', help = 'Where to write output', type=str)

    parser.add_argument('samples', help='Comma-separated list of samples', type=str)

    # Optional arguments

    parser.add_argument('fastq_dir', help = 'Where to find demultiplexed fastqs',
                        default="reads/demux/", type=str)

    parser.add_argument('alns_dir', help = 'Where to find aligned bam files'
                        default="reads/alns/", type=str)

    parser.add_argument('counts_dir', help = 'Where to find deduped count files',
                        default="results/counts/", type=str)

    parser.add_argument('--names', help='Comma-separated list of sample names',
                        default=None, type=str)

    args = parser.parse_args()


##############################################################################


    process_stats(args.samples, args.fastq_dir, args.alns_dir, args.counts_dir,
        args.out_file, args.names)






