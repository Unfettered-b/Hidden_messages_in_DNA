# code for greedy motif search


import sys
import numpy as np


DEBUG = False


def probability(kmer, profile):
    p = 1
    for i in range(len(kmer)):
        p = p*profile[f"{kmer[i]}"][i]

    return p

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
        

def best_kmer(dna, k, profile):
    bestp = -1
    best_kmer = dna[:k]
    for i in range(len(dna)-k+1):
        kmer = dna[i:i+k]
        p = probability(kmer, profile)

        if p > bestp:
            bestp = p
            best_kmer = kmer
    

    
    return best_kmer


"""
# In case profile is required


def score(list_of_motifs):
    profile = make_profile(list_of_motifs)
    consensus = ""
    for i in range(len(list_of_motifs[0])):
        nuc = max("ATGC", key=lambda x: profile[x][i])
        consensus += nuc
    
    return sum(map(HammingDistance, list_of_motifs,[consensus]*len(list_of_motifs)))
         

def HammingDistance(seq1, seq2):
    return sum(a != b for a, b in zip(seq1, seq2))

"""

# direct counts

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


def GreedyMotifSearch(dnas, k, t):
    """    
    dnas - list of dna strings
    k - length of the kmers
    t - number of dna sequences; effectively same as len(dnas)  
    """
    # initialize best motifs <- motif matrix formed by first kmers in each string
    best_motifs = [dna[:k] for dna in dnas]

    # for each kmer motif in the first string from DNA

    for kstart in range(len(dnas[0])-k+1):
        motifs = [dnas[0][kstart:kstart+k]]
        for i in range(1, t):
            profile = make_profile(motifs = motifs)
            
            motifs.append(best_kmer(dna = dnas[i], k=k, profile=profile))
            
            if DEBUG:
                print("inside greedy search", profile)
                print("inside greedy search", motifs)


        if score(motifs) < score(best_motifs):
            best_motifs = motifs

    return best_motifs



def main(file):
    with open(file) as f:
        k, t = map(int, next(f).strip().split())
        dnas = next(f).strip().split()
    
    print(" ".join(GreedyMotifSearch(dnas, k, t)))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("usage: python greedy_motif_search_with_laplace_smoothening.py input_file.txt")
        sys.exit()
    
    main(sys.argv[1])