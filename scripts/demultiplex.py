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
import itertools
import collections
import re
import csv
import gzip
import numpy as np
import HTSeq
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

def levenshtein_distance(s1, s2):
    """
    Python version of Levenshtein distance for compatability. The third-party
    library is much faster and recommended. Taken from recipe at:
    http://code.activestate.com/recipes/576874-levenshtein-distance/
    """
    l1 = len(s1)
    l2 = len(s2)

    matrix = [range(l1 + 1)] * (l2 + 1)
    for zz in xrange(l2 + 1):
        matrix[zz] = range(zz, zz + l1 + 1)
    for zz in range(0, l2):
        for sz in range(0, l1):
            if s1[sz] == s2[zz]:
                matrix[zz + 1][sz + 1] = min(matrix[zz + 1][sz] + 1,
                                    matrix[zz][sz + 1] + 1, matrix[zz][sz])
            else:
                matrix[zz + 1][sz + 1] = min(matrix[zz + 1][sz] + 1,
                                    matrix[zz][sz + 1] + 1, matrix[zz][sz] + 1)
    return matrix[l2][l1]


try:
    import Levenshtein
    levenshtein_distance = Levenshtein.distance
except ImportError:
    warnings.warn("python-Levenshtein package not found. The package is " +
                  "recommended as it makes barcode splitting much faster. " +
                  "Using native Python Levenshtein distance function instead.")


class DualBarcodeIndex:
    """Represents a set of indices, with the ability to find the closest one"""
    def __init__(self, index_file, sep=",", max_distance1=1, max_distance2=1,
                 rc1 = False, rc2 = False, index1_3p=False, index2_3p=False):
        self.cache = {}
        self.bc1 = {}
        self.bc2 = {}
#         self.cache2 = {}

        
        samples = pd.read_csv(index_file).set_index("Sample", drop=False)

        print(list(samples["Index1"]))

        for s, i1, i2 in zip(list(samples["Sample"]), list(samples["Index1"]), list(samples["Index2"])):
            if pd.isnull(i1) or pd.isnull(i2):
                continue
            i1 = i1.upper()
            i2 = i2.upper()
            if rc1:
                i1 = str(Seq(i1).reverse_complement())
            if rc2:
                i2 = str(Seq(i2).reverse_complement())
            self.bc1[s] = i1
            self.bc2[s] = i2
            if not i1 in self.cache.keys():
                self.cache[i1] = {}
                self.cache[i1][i2] = s


        # with open(index_file) as inf:
        #     index_csv = csv.reader(inf, delimiter=sep)
        #     for l in index_csv:
        #         if l[0].startswith("#") or l[0] == "" or re.match("[Ss]ample",l[0]):
        #             continue
        #         g, barcode1, barcode2 = l[0:3]
        #         if barcode1 == "" or barcode2 == "":
        #             continue
        #         barcode1 = barcode1.upper()
        #         barcode2 = barcode2.upper()
        #         if rc1:
        #             barcode1 = str(Seq(barcode1).reverse_complement())
        #         if rc2:
        #             barcode2 = str(Seq(barcode2).reverse_complement())
        #         self.bc1[g] = barcode1
        #         self.bc2[g] = barcode2
        #         if not barcode1 in self.cache.keys():
        #             self.cache[barcode1] = {}
        #         self.cache[barcode1][barcode2] = g
#                 self.cache2[barcode2] = g
        self.barcodes1 = list(self.bc1.values())
        self.barcodes2 = list(self.bc2.values())
        self.groups = list(self.bc1.keys())
        self.max_distance1 = max_distance1
        self.max_distance2 = max_distance2
        self.length1 = len(self.barcodes1[0])
        self.length2 = len(self.barcodes2[0])
        self.index1_3p = index1_3p
        self.index2_3p = index2_3p
        # self.mask1 = re.sub("[ACGT]", ".", self.barcodes1[0])
        # self.mask2 = re.sub("[ACGT]", ".", self.barcodes2[0])

        
    # def apply_masks(self, barcode1, barcode2):
        
    #     def mask_barcode(barcode, mask):
    #         if re.search("^\.+$", mask):
    #             return(barcode)
    #         barcode_masked = ""
    #         for i in range(len(mask)):
    #             if mask[i] == ".":
    #                 barcode_masked += barcode[i]
    #             else:
    #                 barcode_masked += mask[i]
    #         return barcode_masked
        
    #     barcode1_masked = mask_barcode(barcode1, self.mask1)
    #     barcode2_masked = mask_barcode(barcode2, self.mask2)
        
    #     return barcode1_masked, barcode2_masked
        
        
        
    def find_barcodes(self, barcode1, barcode2):
        """
        match barcode and return the group it's supposed to be in. If
        there is none within the Levenshtein distance given, or if there
        is a tie, return None
        """
        

        if self.index1_3p:
            barcode1 = barcode1[len(barcode1)-self.length1:]
        else:
            barcode1 = barcode1[:self.length1]

        if self.index2_3p:
            barcode2 = barcode2[len(barcode2)-self.length2:]
        else:
            barcode2 = barcode2[:self.length2]


        # barcode1, barcode2 = self.apply_masks(barcode1, barcode2)
        
        # if there's an exact match, return that
        try:
            exact = self.cache.get(barcode1).get(barcode2)
        except:
            exact = None
        if exact is not None:
            return exact
        
        #print("no exact match")
        # return None

#         # find the Levenshtein distance to each
        distances1 = [levenshtein_distance(barcode1, b) for b in self.barcodes1]
        distances2 = [levenshtein_distance(barcode2, b) for b in self.barcodes2]

        best1 = min(distances1)
        best2 = min(distances2)
        
        if best1 > self.max_distance1 or best2 > self.max_distance2:
            return None

        indices1 = [i for i, x in enumerate(distances1) if x == best1]
        indices2 = [i for i, x in enumerate(distances2) if x == best2]

        # get intersection
        indices = [i for i in indices1 if i in indices2]

        # Return None if multiple groups match
        if len(indices) > 1:
            return None

        ret = self.groups[indices[0]]

        return ret


#         # check if there's a tie or the distance is too great:
#         if best > self.max_distance or distances.count(best) > 1:
#             return None
#         # otherwise, return the best one, after caching it for future use
#         ret = self.groups[distances.index(best)]
#         self.cache[barcode] = ret
#         return ret
    


def split_reads(reads_file, index_file, outdir="", index1_rc=False, index2_rc=False,
                index1_3p=False, index2_3p=False):
    """
    Given a fastq file of reads, a fastq file with corresponding barcodes,
    and a file with the barcode index. Create one fastq file for each group
    based on the closest matching barcode
    """
    index = DualBarcodeIndex(index_file, rc1=index1_rc, rc2=index2_rc,
                                index1_3p=index1_3p, index2_3p=index2_3p)

    counts = collections.defaultdict(int)

    if not os.path.isdir(outdir):
        os.mkdir(outdir)

    # one output for each group

    out_R1_fs = dict([(g, gzip.open(os.path.join(outdir, g + "_R1.fastq.gz"), "wt"))
                   for g in index.groups + ["Unassigned"]])
    out_I1_fs = dict([(g, gzip.open(os.path.join(outdir, g + "_I1.fastq.gz"), "wt"))
                   for g in index.groups + ["Unassigned"]])
    out_I2_fs = dict([(g, gzip.open(os.path.join(outdir, g + "_I2.fastq.gz"), "wt"))
                   for g in index.groups + ["Unassigned"]])

    # outfs = dict([(g, gzip.open(os.path.join(outdir, g + ".fastq.gz"), "wt"))
    #                for g in index.groups + ["Unassigned"]])

    with gzip.open(reads_file, 'rt') as read_inf:
        reads = HTSeq.FastqReader(read_inf)

        for r in reads:
            
            barcode1, barcode2 = re.search("([ACGTN]+)\+([ACGTN]+)", r.name).groups() #for i in (1,2))
            group = index.find_barcodes(barcode1, barcode2)

            group = group if group != None else "Unassigned"
            r.write_to_fastq_file(out_R1_fs[group])

            i1 = HTSeq.SequenceWithQualities(barcode1.encode(), r.name, 'I'.encode()*len(barcode1))
            i2 = HTSeq.SequenceWithQualities(barcode2.encode(), r.name, 'I'.encode()*len(barcode2))

            i1.write_to_fastq_file(out_I1_fs[group])
            i2.write_to_fastq_file(out_I2_fs[group])

            counts[group] += 1
        for k, v in sorted(counts.items(), key=lambda t: t[0] == "Unassigned"):
            print(k, v)
        for o in out_R1_fs.values():
            o.close()
        for o in out_I1_fs.values():
            o.close()
        for o in out_I2_fs.values():
            o.close()

    read_inf.close()


if __name__ == "__main__":

##############################################################################
    # Initiates argument parser
    import argparse

    parser = argparse.ArgumentParser('Demultiplex fastq by dual barcodes')

    parser.add_argument('reads_file', help='Non-demultiplexed *fastq.gz file containing reads', type=str)

    parser.add_argument('index_file', help='CSV/TSV file containing Sample, Index1, Index2', type=str)

    # Optional arguments: base trimming of fasta

    parser.add_argument('--outdir', help='Directory to write output files to',
                        type=str, default="")

    parser.add_argument('--rc1', help='Look for reverse complement of index1',
                        action='store_true')

    parser.add_argument('--rc2', help='Look for reverse complement of index2',
                        action='store_true')

    parser.add_argument('--3p1', help='Look at 3\' end of index1',
                        action='store_true', dest='index1_3p')

    parser.add_argument('--3p2', help='Look at 3\' end of index2',
                        action='store_true', dest='index2_3p')

    parser.add_argument('--mm1', help='Max number of mismatches allowed in index1',
                        default=2, type=int)

    parser.add_argument('--mm2', help='Max number of mismatches allowed in index2',
                        default=2, type=int)

    args = parser.parse_args()


##############################################################################

    split_reads(args.reads_file, args.index_file,
                index1_rc=args.rc1, index2_rc=args.rc2,
                index1_3p=args.index1_3p, index2_3p=args.index2_3p,
                outdir=args.outdir)












