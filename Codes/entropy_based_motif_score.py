# entropy scores

import numpy as np
import sys

def entropy(probability_matrix):
    probability_matrix = np.array(probability_matrix[probability_matrix>0])
    return -sum(probability_matrix*np.log2(probability_matrix))



def column_counts(column):
    counts = [0]*4
    print(column)
    for nuc in column:
        nuc = nuc.upper()
        if nuc == "A":
            counts[0] += 1
        if nuc == "T":
            counts[1] += 1
        if nuc == "G":
            counts[2] += 1
        if nuc == "C":  
            counts[3] += 1

    return np.array(counts)

def main(file):
    with open(file, 'r') as f:
        lines = f.readlines()

        sequences = []

        for line in lines:
            line = line.strip()
            sequences.append("".join(line.split()))

    profile = [column_counts(col) for col in zip(*sequences)]

    n = len(sequences)

    entropy_profile = list(map(lambda x: entropy(np.array(x)/n), profile))

    print(f"Profile: {profile}")
    print(f"Entropy Profile: {entropy_profile}")
    print(f"Total Entropy = {sum(entropy_profile)}")



if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python entropy_based_motif_score.py input_file.txt")
        sys.exit()
    
    main(sys.argv[1])

