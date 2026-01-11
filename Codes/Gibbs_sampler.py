# ---------------------------------------------------------
# Gibbs Sampler for Motif Discovery
#
# This program implements the Gibbs Sampling algorithm
# for finding conserved motifs in a set of DNA sequences.
#
# The algorithm iteratively refines motifs by probabilistic
# sampling using a profile matrix with pseudocounts.
# ---------------------------------------------------------

import random
import numpy as np
import sys
from tqdm import tqdm

DEBUG = False


# ---------------------------------------------------------
# Randomly select an index according to a probability list
# ---------------------------------------------------------
def random_generator(probs):
    """
    Given a list of probabilities, randomly select an index
    proportional to the probability values.
    """
    return random.choices(range(len(probs)), weights=probs, k=1)[0]


# ---------------------------------------------------------
# Sample a k-mer from a DNA string based on a profile matrix
# ---------------------------------------------------------
def profile_randomly_generated_k_mer(profile, dna, k):
    """
    Generate all k-mers from a DNA string and sample one
    according to its probability under the given profile.
    """
    kmers = [dna[i:i + k] for i in range(len(dna) - k + 1)]
    probs = [probability(kmer, profile=profile) for kmer in kmers]

    return kmers[random_generator(probs)]


# ---------------------------------------------------------
# Compute probability of a k-mer given a profile matrix
# ---------------------------------------------------------
def probability(kmer, profile):
    """
    Compute the probability of a k-mer under the profile
    assuming independence between positions.
    """
    p = 1
    for i in range(len(kmer)):
        p *= profile[kmer[i]][i]
    return p


# ---------------------------------------------------------
# Randomly initialize motifs from each DNA sequence
# ---------------------------------------------------------
def random_initial_motifs(dnas, k):
    """
    Randomly select one k-mer from each DNA sequence
    as the initial motif set.
    """
    rng = np.random.default_rng()
    motifs = []

    for dna in dnas:
        start = rng.integers(0, len(dna) - k + 1)
        motifs.append(dna[start:start + k])

    return motifs


# ---------------------------------------------------------
# Construct a profile matrix with pseudocounts
# ---------------------------------------------------------
def make_profile(motifs):
    """
    Build a profile matrix from motifs using pseudocounts
    (Laplace smoothing) to avoid zero probabilities.
    """
    t = len(motifs)           # number of motifs
    n = len(motifs[0])        # motif length

    # Initialize profile with pseudocounts (1 for each nucleotide)
    profile = {nuc: np.ones(n) for nuc in "ATGC"}

    if DEBUG:
        print("inside make_profile", motifs)

    # Count nucleotide occurrences column-wise
    i = 0
    for col in zip(*motifs):
        for nuc in col:
            profile[nuc][i] += 1
        i += 1

    # Normalize counts to probabilities
    for nuc in profile:
        profile[nuc] /= (t + 4)

    return profile


# ---------------------------------------------------------
# Compute motif score (total mismatches from consensus)
# ---------------------------------------------------------
def score(list_of_motifs):
    """
    Compute the total score of motifs as the sum of
    column-wise mismatches from the consensus.
    """
    return sum(column_score(col) for col in zip(*list_of_motifs))


def column_score(column):
    """
    Compute the score of a single column as:
    column length minus the maximum nucleotide count.
    """
    counts = [0] * 4

    for nuc in column:
        nuc = nuc.upper()
        if nuc == "A":
            counts[0] += 1
        elif nuc == "T":
            counts[1] += 1
        elif nuc == "G":
            counts[2] += 1
        elif nuc == "C":
            counts[3] += 1

    return len(column) - max(counts)


# ---------------------------------------------------------
# Core Gibbs Sampler algorithm
# ---------------------------------------------------------
def GibbsSampler(Dnas, k, t, N):
    """
    Perform Gibbs sampling for motif discovery.

    Parameters:
        Dnas : list of DNA strings
        k    : motif length
        t    : number of DNA strings
        N    : number of iterations

    Returns:
        best_motifs, best_score
    """
    motifs = random_initial_motifs(Dnas, k)

    best_motifs = motifs[:]
    best_motifs_score = score(motifs)

    for _ in range(N):
        # Randomly select one sequence to resample
        i = random.randint(0, t - 1)

        # Build profile from all motifs except i-th
        profile = make_profile(motifs[:i] + motifs[i + 1:])

        # Sample a new motif for sequence i
        motifs[i] = profile_randomly_generated_k_mer(profile, Dnas[i], k)

        motifs_score = score(motifs)

        # Update best motifs if improvement found
        if motifs_score < best_motifs_score:
            best_motifs = motifs[:]
            best_motifs_score = motifs_score

    return best_motifs, best_motifs_score


# ---------------------------------------------------------
# Gibbs Sampler with multiple random restarts
# ---------------------------------------------------------
def GibbsSamplerWithRestarts(Dna, k, t, N, restarts=20, base_seed=None):
    """
    Run Gibbs Sampler multiple times with different random
    initializations to avoid local minima.
    """
    overall_best = None
    overall_best_score = None

    for r in tqdm(range(restarts)):
        if base_seed is not None:
            random.seed(base_seed + r)

        motifs, score_i = GibbsSampler(Dna, k, t, N)

        if overall_best is None or score_i < overall_best_score:
            overall_best = motifs[:]
            overall_best_score = score_i

    return overall_best


# ---------------------------------------------------------
# Main driver
# ---------------------------------------------------------
def main(file):
    with open(file) as f:
        k, t, N = map(int, next(f).strip().split())
        dnas = next(f).strip().split()

    best_motifs = GibbsSamplerWithRestarts(dnas, k, t, N)
    print(" ".join(best_motifs))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("usage: python RandomizedMotifSearch.py input_file.txt")

    main(sys.argv[1])
