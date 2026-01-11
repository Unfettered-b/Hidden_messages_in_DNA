"""
Code to implement the modified median string algorithm
proposed in:
https://doi.org/10.3390/sym12081363

The algorithm reduces the search space of candidate k-mers
using dominant first-order nucleotide transition rules
before solving the median string problem.

Date: 2 Jan 2026
Author: Anirudh Baliga
"""

from collections import defaultdict, Counter


# ---------------------------------------------------------
# Transition Matrix Generator
# ---------------------------------------------------------
# Computes first-order nucleotide transition frequencies
# from the input DNA sequences.
#
# Output:
#   TM: dict
#       { nucleotide -> Counter(next_nucleotide) }
# ---------------------------------------------------------
def transition_matrix_generator(Dnas):
    ngram_dict = defaultdict(list)

    # Collect all adjacent nucleotide transitions
    for dna in Dnas:
        for i in range(len(dna) - 1):
            ngram_dict[dna[i]].append(dna[i + 1])

    # Convert transition lists to frequency counts
    TM = {key: Counter(ngram_dict[key]) for key in ngram_dict}

    return TM


# ---------------------------------------------------------
# Rule Generator
# ---------------------------------------------------------
# Selects globally dominant nucleotide transitions such that
# their cumulative frequency accounts for at most 50% of all
# observed transitions.
#
# Output:
#   rule_list: dict
#       { nucleotide -> [allowed next nucleotides] }
# ---------------------------------------------------------
def rule_generator(transition_matrix):
    # Total number of transitions
    total = sum(
        sum(counter.values())
        for counter in transition_matrix.values()
    )

    # Flatten transition matrix into sortable elements
    elements = [
        (curr, nxt, count)
        for curr, counter in transition_matrix.items()
        for nxt, count in counter.items()
    ]

    # Sort transitions by descending frequency
    elements.sort(key=lambda x: x[2], reverse=True)

    s = 0
    rule_list = defaultdict(list)

    # Select transitions until cumulative sum reaches 50%
    for curr, nxt, count in elements:
        s += count
        if s <= total / 2:
            rule_list[curr].append(nxt)
        else:
            break

    return rule_list


# ---------------------------------------------------------
# Reduced Motif Set Generator
# ---------------------------------------------------------
# Generates a reduced set of k-mers by extending only those
# sequences that follow the dominant transition rules.
#
# This prunes the candidate space from 4^k to a much smaller
# biologically plausible subset.
# ---------------------------------------------------------
def Reduced_motif_set_generator(Dnas, k):
    transition_matrix = transition_matrix_generator(Dnas)
    rules = rule_generator(transition_matrix)

    # Generate all valid 2-mers based on rules
    twos = []
    for key, value_list in rules.items():
        for value in value_list:
            twos.append(f"{key}{value}")

    reduced_motif = []
    tmp = []

    # Iteratively extend motifs to length k
    for _ in range(k - 2):
        for element in reduced_motif if reduced_motif else twos:
            end = element[-1]
            for nuc in rules.get(end, []):
                tmp.append(element + nuc)

        reduced_motif = tmp.copy()
        tmp.clear()

    return reduced_motif


# ---------------------------------------------------------
# Hamming Distance Utilities
# ---------------------------------------------------------
def HammingDistance(seq1, seq2):
    """Compute Hamming distance between two equal-length strings."""
    return sum(a != b for a, b in zip(seq1, seq2))


def least_Hamming_distance(pattern, dna_string):
    """
    Find the minimum Hamming distance between a pattern
    and any k-mer in a DNA string.
    """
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


def least_total_hamming_distance(pattern, dnas):
    """
    Compute the total Hamming distance of a pattern
    across all DNA sequences.
    """
    total_dist = 0
    pattern = pattern.upper()

    for s in dnas:
        s = s.upper()
        d, _ = least_Hamming_distance(pattern, s)
        total_dist += d

    return total_dist


# ---------------------------------------------------------
# Modified Median String Algorithm
# ---------------------------------------------------------
# Evaluates only reduced candidate motifs instead of all 4^k
# possible k-mers.
# ---------------------------------------------------------
def Modified_median_string(Dnas, k):
    best_kmer = "A" * k
    best_kmer_score = float('inf')

    reduced_motif_set = Reduced_motif_set_generator(Dnas, k)

    for kmer in reduced_motif_set:
        kmer_score = least_total_hamming_distance(kmer, dnas=Dnas)
        if kmer_score < best_kmer_score:
            best_kmer_score = kmer_score
            best_kmer = kmer

    return best_kmer


# ---------------------------------------------------------
# Main driver
# ---------------------------------------------------------
def main(file):
    with open(file) as f:
        k = int(next(f).strip())
        dna_list = next(f).strip().split()

    best_kmer = Modified_median_string(Dnas=dna_list, k=k)
    print(f"The median string is {best_kmer}")


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 2:
        print("Usage: python Modified_median_motif.py input_file")

    main(sys.argv[1])
