# program to find hamming distance between 2 nucleotide strings
# 30/12/2025
import sys
import numpy as np


def Hamming_distance(seq1, seq2):
    if len(seq1) !=  len(seq2):
        raise ValueError("Unequal nucleotide strings")

    hd = np.sum(np.frombuffer(seq1.encode(), 'S1') != np.frombuffer(seq2.encode(), 'S1'))
    
    return hd


def main(file):
    with open(file, 'r') as f:
        lines = f.readlines()

        seq1 = lines[0].strip().upper()
        seq2 = lines[1].strip().upper()

    print(Hamming_distance(seq1, seq2))


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: python hamming_dist_calc.py input_file.txt")
        sys.exit()
    main(sys.argv[1])