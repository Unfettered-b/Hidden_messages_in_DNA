"""
Docstring for Codes.Motif_enumeration

Implement MotifEnumeration (reproduced below).

Input: Integers k and d, followed by a space-separated collection of strings Dna.
Output: All (k, d)-motifs in Dna.

"""
import sys

def motif_enum(sequences, k, d, candidates): # O(M.(sequences-1).len(sequences))
    motifs = set()

    for M in candidates:
        is_valid = True

        for s in sequences:
            found_match = False

            for i in range(len(s)-k+1):
                if hamming_distance(M, s[i:i+k]) <= d:
                    found_match = True
                    break
        
            if not found_match:
                is_valid = False
                break
        
        if is_valid:
            motifs.add(M)
        
    return motifs


def hamming_distance(s1, s2):
    """Vectorized hamming for single strings"""
    return sum(a != b for a, b in zip(s1, s2))


def d_neighbors(pattern, d):
    if d == 0:
        return {pattern}
    if len(pattern) == 0:
        return {""}

    first = pattern[0]
    suffix = pattern[1:]
    Neighborhood = set()
    
    for string in d_neighbors(suffix, d):
        Neighborhood.add(first + string)

    if d>0:
        for nuc in "ATGC":
            if nuc != first:
                for string in d_neighbors(suffix, d-1):
                    Neighborhood.add(nuc + string)

    return Neighborhood


def sequence_motif_neighborhood(sequence, k, d):
    motifs = set()

    for m in range(len(sequence)-k + 1):
        motif = sequence[m:m+k]
        motifs.update(set(d_neighbors(motif, d)))

    return motifs
    
def main(file):
    with open(file, 'r') as f:
        lines = f.readlines()

        k, d = map(int, lines[0].strip().split())
        sequences = lines[1].strip().split()

    
    candidates = sequence_motif_neighborhood(sequence=sequences[0], k=k, d=d)

    common_motifs = motif_enum(sequences[1:], k, d, candidates=candidates)

    print(" ".join(common_motifs))




if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("usage: python Motif_enumeration.py input_file.txt")
        sys.exit()


    main(sys.argv[1])

    

    