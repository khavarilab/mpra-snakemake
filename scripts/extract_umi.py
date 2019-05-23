"""
barcode_splitter.py
Barcode splitter for fastq sequencing files, that matches using Levenshtein
distance.
USAGE:
python barcode_splitter.py reads.fastq index_reads.fastq barcodes.txt
Takes three files: a raw reads file, a barcode index reads file, where each
barcode corresponds to a read in the raw file, and an catalog file in a
format similar to:
group1	TGACCA
group2	GCCAAT
group3	CAGATC
This program matches each index to the closest barcode, including mutations,
insertions, and deletions. It then splits the file according to those indices-
in this case, into group1.fastq, group2.fastq, and group3.fastq.
"""

import os
import sys
import warnings
import re
import gzip
import HTSeq
from readfq import readfq

from Bio import SeqIO


def find_umi(barcode, end, length):
    if end == '5':
        umi = barcode[:length]
    elif end == '3':
        umi = barcode[len(barcode)-length:]
    return umi

def extract_umi_htseq(in_file, out_file, index_file, index=2, length=12, end='5'):


    o = gzip.open(out_file, 'wt')
      
    with gzip.open(in_file, 'rt') as i:
        reads = HTSeq.FastqReader(i)

        if index_file is None:

            for read in reads:
                barcode1, barcode2 = re.search("([ACGTN]+)\+([ACGTN]+)", read.name).groups() #for i in (1,2))
                if index == 2:
                    barcode = barcode2
                elif barcode == 1:
                    barcode = barcode1
                umi = find_umi(barcode, end, length)
                read.name = read.name.split(" ")[0] + "_" + umi
                read.write_to_fastq_file(o)

        else:

            idx_f = gzip.open(index_file, 'rt')
            idxs = HTSeq.FastqReader(idx_f)
            for read, idx in zip(reads, idxs):
                umi = find_umi(idx.seq, end, length)
                read.name = read.name.split(" ")[0] + "_" + umi.decode('utf-8')
                read.write_to_fastq_file(o)
            idx_f.close()

    i.close()
    o.close()


def extract_umi_readfq(in_file, out_file, index=2, length=12, end='5'):


    o = gzip.open(out_file, 'wt')
    
    with gzip.open(in_file, 'rt') as i:

        for name, seq, qual in readfq(i):
            barcode1, barcode2 = re.search("([ACGTN]+)\+([ACGTN]+)", name).groups() #for i in (1,2))
            
            if index == 2:
                barcode = barcode2
            elif barcode == 1:
                barcode = barcode1

            if end == '5':
                umi = barcode[:length]
            elif end == '3':
                umi = barcode[:len(barcode)-length]

            name = name.split(" ")[0] + "_" + umi #+ " " + barcode1 + "+" + barcode2
            # r.description = barcode1 + "+" + barcode2

            print(name, seq, "+", qual, sep='\n', file=o)

            # SeqIO.write(r, o, 'fastq')

    i.close()
    o.close()

def extract_umi_seqio(in_file, out_file, index=2, length=12, end='5'):


    o = gzip.open(out_file, 'wt')
    
    with gzip.open(in_file, 'rt') as i:

        for r in SeqIO.parse(i, 'fastq'):
            barcode1, barcode2 = re.search("([ACGTN]+)\+([ACGTN]+)", r.description).groups() #for i in (1,2))
            
            if index == 2:
                barcode = barcode2
            elif barcode == 1:
                barcode = barcode1

            if end == '5':
                umi = barcode[:length]
            elif end == '3':
                umi = barcode[:len(barcode)-length]

            r.id += "_" + umi
            r.description = r.id

            SeqIO.write(r, o, 'fastq')

    i.close()
    o.close()



if __name__ == "__main__":

##############################################################################
    # Initiates argument parser
    import argparse

    parser = argparse.ArgumentParser(description='Extract UMI from index and append to read ID')

    parser.add_argument('in_file', help='Fastq containing index reads in record description, NNNN+NNNN', type=str)

    parser.add_argument('out_file', help = 'Where to write the output file', type=str)

    # Optional arguments

    parser.add_argument('--index', help='Which index in the reads file contains the UMI',
                        default=2, type=int, choices=[1,2])

    parser.add_argument('--length', help='How many basepairs is the UMI',
                        default=12, type=int)

    parser.add_argument('--end', help='Max number of mismatches allowed in index1',
                        default='5', type=str, choices=['5', '3'])

    parser.add_argument('--index_file', help='Path to index file containing UMI',
                        default=None, type=str)

    args = parser.parse_args()


##############################################################################


    extract_umi_htseq(args.in_file, args.out_file, index_file=args.index_file,
                index=args.index, length=args.length, end=args.end)












