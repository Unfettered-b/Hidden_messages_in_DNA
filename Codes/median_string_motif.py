# Program for generating closest motifs and solving
# the Median String Problem using brute-force search

import sys
from tqdm import tqdm


# ---------------------------------------------------------
# Compute Hamming distance between two equal-length strings
# ---------------------------------------------------------
def HammingDistance(seq1, seq2):
    return sum(a != b for a, b in zip(seq1, seq2))


# ---------------------------------------------------------
# Compute the minimum Hamming distance between a pattern
# and any k-mer in a given DNA string
#
# Returns:
#   lowest_dist : minimum Hamming distance
#   best_kmer   : closest k-mer in the DNA string
# ---------------------------------------------------------
def least_Hamming_distance(pattern, dna_string):
    n = len(dna_string)
    k = len(pattern)

    lowest_dist = float('inf')
    best_kmer = None

    for i in range(n - k + 1):
        kmer = dna_string[i:i + k]
        d = HammingDistance(pattern, kmer)

        if d < lowest_dist:
            lowest_dist = d
            best_kmer = kmer

    return lowest_dist, best_kmer


# ---------------------------------------------------------
# Compute total Hamming distance of a pattern across
# all DNA sequences (median string objective function)
# ---------------------------------------------------------
def least_total_hamming_distance(pattern, dna):
    total_dist = 0
    pattern = pattern.upper()

    for s in dna:
        s = s.upper()
        d, _ = least_Hamming_distance(pattern, s)
        total_dist += d

    return total_dist


# ---------------------------------------------------------
# Extract the closest motif (k-mer) from each DNA sequence
# for a given pattern
# ---------------------------------------------------------
def Motifs(pattern, dna):
    motif_list = []
    pattern = pattern.upper()

    for s in dna:
        s = s.upper()
        _, best_kmer = least_Hamming_distance(pattern, s)
        motif_list.append(best_kmer)

    return motif_list


# ---------------------------------------------------------
# Generate all possible k-mers over alphabet {A, T, G, C}
# using recursion
# ---------------------------------------------------------
def all_kmer(k):
    if k == 1:
        return {'A', 'T', 'G', 'C'}

    kmers = set()
    for suf in all_kmer(k - 1):
        for nuc in "ATGC":
            kmers.add(nuc + suf)

    return kmers


# ---------------------------------------------------------
# Brute-force solution to the Median String Problem
#
# Enumerates all 4^k k-mers and selects the one that
# minimizes total Hamming distance
# ---------------------------------------------------------
def BruteForceMedianString(dna_list, k):
    kmer_list = all_kmer(k)

    min_total_hd = float('inf')
    best_pattern = None

    for kmer in tqdm(kmer_list):
        total_dist = least_total_hamming_distance(kmer, dna_list)
        if total_dist < min_total_hd:
            best_pattern = kmer
            min_total_hd = total_dist

    return best_pattern, min_total_hd


# ---------------------------------------------------------
# Main function: reads input file and computes median string
# ---------------------------------------------------------
def main(file):
    with open(file) as f:
        k = int(next(f).strip())
        dna_list = next(f).strip().split()

    best_pattern, min_total_hd = BruteForceMedianString(dna_list=dna_list, k=k)
    print(f"The median string is {best_pattern}")


# ---------------------------------------------------------
# Command-line interface
#
# Mode 1: compute median string
# Mode 2: compute total Hamming distance of a given pattern
# ---------------------------------------------------------
if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python median_string_motif.py input_file.txt [mode]")

    mode = int(sys.argv[2] if len(sys.argv) > 2 else 1)

    if mode == 1:
        main(sys.argv[1])
    elif mode == 2:
        with open(sys.argv[1]) as f:
            pattern = next(f).strip()
            dna_list = next(f).strip().split()
        print(pattern, dna_list)
        print(least_total_hamming_distance(pattern, dna=dna_list))
