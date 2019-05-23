

import os
import sys
import warnings
import re
import gzip

from Bio import SeqIO


def parse_sample_files(sample_files, names):
    sample_file_dict = {}

    sample_files = sample_files.split(',')
    if names is None:
        names = [ os.path.splitext(os.path.basename(sample_file))[0]
                                for sample_file in sample_files ]
    else:
        names = names.split(',')

    for sample_file, name in zip(sample_files, names):
        if not os.path.isfile(sample_file):
            sys.exit("Error: sample file " + sample_file + " not found")
        sample_file_dict[name] = sample_file

    return sample_file_dict

def build_ref_dict(ref_file):
    
    ref_dict = {}

    if not os.path.isfile(ref_file):
        sys.exit("Error: reference file " + ref_file + " not found")

    with open(ref_file, 'r') as ref:
        for r in SeqIO.parse(ref, 'fasta'):
            ref_dict[r.name] = 0

    return ref_dict

def collect_sample_counts(sample_file_dict, ref_dict):

    sample_count_dict = {}

    for sample in sample_file_dict.keys():
        sample_count_dict[sample] = ref_dict.copy()
        with open(sample_file_dict[sample], 'r') as i:
            header = i.readline().split('\t')
            for line in i:
                split_line = line.rstrip().split('\t')
                sample_count_dict[sample][split_line[0]] = split_line[1]
    

    return sample_count_dict


def write_counts_to_output(ref_dict, sample_count_dict, out_file):

    samples = sample_count_dict.keys()

    with open(out_file, 'w') as o:
        print("Element", *samples, sep=",", file=o)
        for r in ref_dict.keys():
            counts = [sample_count_dict[sample][r] for sample in samples]
            print(r, *counts, sep=",", file=o)

    o.close()




def collapse_barcode_counts(ref_file, sample_files, out_file, names):


    sample_file_dict = parse_sample_files(sample_files, names)

    ref_dict = build_ref_dict(ref_file)

    sample_count_dict = collect_sample_counts(sample_file_dict, ref_dict)

    write_counts_to_output(ref_dict, sample_count_dict, out_file)


if __name__ == "__main__":

##############################################################################
    # Initiates argument parser
    import argparse

    parser = argparse.ArgumentParser(description='Collapse multiple files containing barcode counts')

    parser.add_argument('ref_file', help='Fasta containing library of reference barcode names and sequences', type=str)

    parser.add_argument('sample_files', help='Comma-separated list of sample count files', type=str)

    parser.add_argument('out_file', help = 'Where to write the CSV output file', type=str)

    # Optional arguments

    parser.add_argument('--names', help='Comma-separated list of sample names',
                        default=None, type=str)

    args = parser.parse_args()


##############################################################################


    collapse_barcode_counts(args.ref_file, args.sample_files, args.out_file, args.names)






