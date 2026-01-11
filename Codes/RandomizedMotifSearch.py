# program to run randomized motif search algorithm
import numpy as np
import sys

DEBUG = False

def random_initial_motifs(dnas, k):
    rng = np.random.default_rng()
    motifs = []
    for dna in dnas:
        start = rng.integers(0, len(dna)-k+1)
        motifs.append(dna[start:start+k])
    return motifs


def make_profile(motifs):
    t = len(motifs)
    n = len(motifs[0])
    profile = {nuc: np.ones(n) for nuc in "ATGC"}

    if DEBUG:
        print("inside make_profile", motifs)

    i = 0
    for col in zip(*motifs):
        for nuc in col:
            profile[f"{nuc}"][i] += 1
        
        i += 1
    
    for nuc in profile:
        profile[nuc] /= (t+4)
    
    return profile     
   

def probability(kmer, profile):
    p = 1
    for i in range(len(kmer)):
        p = p*profile[f"{kmer[i]}"][i]

    return p


def profile_most_probable_kmer(dna, k, profile):
    bestp = -1
    most_probable_kmer = dna[:k]
    for i in range(len(dna)-k+1):
        kmer = dna[i:i+k]
        p = probability(kmer, profile)

        if p > bestp:
            bestp = p
            most_probable_kmer = kmer
    
    return most_probable_kmer

def score(list_of_motifs):
    return sum(column_score(col) for col in zip(*list_of_motifs))


def column_score(column):
    counts = [0]*4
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



def RandomizedMotifSearch(Dnas, k, t):
    """    
    dnas - list of dna strings
    k - length of the kmers
    t - number of dna sequences; effectively same as len(dnas)  
    """

    # randomly select k-mers motifs = (motif1 , ..., motift) in each string from Dna
    # initialize Best motifs from these motifs

    motifs = random_initial_motifs(Dnas, k)
    best_motifs = motifs

    best_profile_score = score(motifs)

    while True:
        profile = make_profile(motifs)
        if DEBUG:
            print(profile)
        motifs = list(map(profile_most_probable_kmer, Dnas, [k]*t, [profile]*t))

        profile_score = score(motifs)

        if profile_score < best_profile_score:
            best_profile_score = profile_score
            best_motifs = motifs
        else:
            return best_motifs

def main(file):
    with open(file) as f:
        k, t = map(int, next(f).strip().split())
        dnas = next(f).strip().split()
    
    best_motifs = []

    for _ in range(1000):
        print(_)
        best_motifs.append(RandomizedMotifSearch(dnas, k, t))
    
    # print(len(best_motifs))
    # print(best_motifs)

    best_motifs_overall = min(best_motifs, key = score)

    print(" ".join(best_motifs_overall))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("usage: python RandomizedMotifSearch.py input_file.txt")
    
    main(sys.argv[1])



        
        


