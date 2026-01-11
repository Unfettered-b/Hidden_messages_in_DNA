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

def main(file):
    with open(file) as f:
        text = next(f).strip().upper()
        d = int(next(f))
    
    print(len(d_neighbors(text, d)))
    print(d_neighbors(text, d))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python Neighborhood_D.py input_file.txt")
    
    main(sys.argv[1])