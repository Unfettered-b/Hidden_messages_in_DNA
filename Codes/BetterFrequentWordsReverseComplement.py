# program for BetterFrequentWords
import numpy as np
import sys
from collections import defaultdict

def hamming_distance_np(s1, s2):
    """Vectorized hamming for single strings"""
    return np.sum(np.frombuffer(s1.encode(), 'S1') != np.frombuffer(s2.encode(), 'S1'))


def d_neighbors(pattern, d):
    if d == 0:
        return {pattern}
    if len(pattern) == 1:
        return {'A', 'T', 'G', 'C'}

    Neighborhood = set()
    SuffixNeighborhood = d_neighbors(pattern[1:], d)
    for string in SuffixNeighborhood:
        if hamming_distance_np(pattern[1:], string) < d:
            for nuc in {'A', 'T', 'G', 'C'}:
                Neighborhood.add(nuc + string)
        else:
            Neighborhood.add(pattern[0] + string)

    return Neighborhood


def reverseComplement(dna):
    complement = {"A":"T", "T": "A", "G": "C", "C": "G"}
    return "".join(complement[nuc] for nuc in reversed(dna))

def BetterFrequentWordsWithRC(genome, k, d):
    patterns = set()
    freqMap = defaultdict(int)

    n = len(genome)

    for i in range(n-k+1):
        pattern = genome[i:i+k]
        neighborhood = d_neighbors(pattern, d)

        for neighbor in neighborhood:
            rc_neighbor = reverseComplement(neighbor)
            freqMap[neighbor] += 1
            freqMap[rc_neighbor] += 1
        
    m = max(freqMap.values())
    patterns = [pattern for pattern, count in freqMap.items() if count == m]

    return patterns





def main(file):
    with open(file) as f:
        genome = next(f).strip().upper()
        k, d = map(int, next(f).strip().split())
    
    patterns = BetterFrequentWordsWithRC(genome, k, d)

    print(" ".join(map(str, patterns)))

    


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python BetterFrequentWordsReverseComplement.py input_file.txt")
        sys.exit()

    main(sys.argv[1])