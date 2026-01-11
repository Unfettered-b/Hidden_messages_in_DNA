# program to score motifs

import numpy as np


def score(list_of_motifs):
    return sum(column_score(col) for col in zip(list_of_motifs))


def column_score(column):
    counts = [0]*4
    for nuc in column:
        if nuc == "A":
            counts[0] += 1
        if nuc == "T":
            counts[1] += 1
        if nuc == "G":
            counts[2] += 1
        if nuc == "C":  
            counts[3] += 1

    return len(column) - max(counts)
        



