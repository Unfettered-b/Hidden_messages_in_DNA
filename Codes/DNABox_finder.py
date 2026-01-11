# program to find DNA box


from Bio import SeqIO
import numpy as np
import sys
import matplotlib.pyplot as plt
from collections import defaultdict



def skew_array(seq: str) -> list():
    skew_list =  [0]
    for i in range(len(seq)):
        if seq[i] == "G":
            skew = skew_list[i] + 1
            skew_list.append(skew)
        elif seq[i] == "C":
            skew = skew_list[i] - 1
            skew_list.append(skew)
        else:
            skew_list.append(skew_list[i])
    
    return skew_list



def plot_skew_simple(skew_list):
    n = len(skew_list)
    fig, ax = plt.subplots(figsize=(10, 8))  # Fixed: subplots()
    
    ax.plot(range(1, n+1), skew_list, linewidth=1.5, markersize=4)
    ax.set_xlabel("Position", fontsize=12)
    ax.set_ylabel("GC Skew", fontsize=12)  # More specific label
    ax.grid(True, alpha=0.7)
    ax.axhline(y=0, color='black', linewidth=0.8, alpha=0.5)  # Zero line
    ax.set_title("GC Skew Plot", fontsize=14)

    interval_appr = int(n/5)
    strinterval_appr = str(interval_appr)
    intervals = int(strinterval_appr[0] + (len(strinterval_appr)-1)*"0")
    print(intervals)
    print(n)

    ax.set_xticks(range(0, n, intervals)) 
    ax.set_xticklabels(range(0, n, intervals))
    
    plt.tight_layout()
    plt.show()


def minimum_skew(skew_list):
    minimum = min(skew_list)
    indices = [i for i,x in enumerate(skew_list) if x == minimum]
    return indices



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
    patterns = [(pattern, count) for pattern, count in freqMap.items() if count == m]

    return patterns


def main(file):
    k = 9
    d = 2
    fasta = SeqIO.read(file, "fasta")
    sequence = str(fasta.seq)
    
    print(f"Genome length: {len(sequence):,}")
    print(f"Sequence preview: {sequence[:50]}...")

    skew_list = skew_array(sequence)
    print(f"Skew array computed: min={min(skew_list)}, max={max(skew_list)}")
    plot_skew_simple(skew_list)

    minimum_skew_list = minimum_skew(skew_list)
    print("Minima at: ", minimum_skew_list)
    
    min_pos = min(minimum_skew_list)
    max_pos = max(minimum_skew_list)
    padding = int((1000 - (max_pos - min_pos)) / 2)
    print(f"Padding calculated: {padding:,}")
    
    windows = [
        (min_pos - padding, max_pos + padding), 
        (min_pos, min_pos + 1000), 
        (max(0, min_pos - 1000), min_pos)
    ]
    
    print("\n" + "="*60)
    print(f"ANALYZING WINDOWS FOR {k}-MERS (d={d} + reverse complements)")
    print("="*60)

    for idx, window in enumerate(windows, 1):
        start, end = window
        window_len = end - start
        print(f"\nWindow {idx}: positions {start:,} → {end:,} (length: {window_len:,})")
        print(f"Window GC%: {sequence[start:end].count('G') + sequence[start:end].count('C')}/{window_len} = {(100*(sequence[start:end].count('G') + sequence[start:end].count('C'))/window_len):.1f}%")
        
        patterns = BetterFrequentWordsWithRC(sequence[start:end], k,d)
        print(f"Top patterns ({len(patterns)} unique)")
        print("Pattern\tOccurance")
        for pattern in patterns:
            print(f"{pattern[0]}\t{pattern[1]}")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python DNABox_finder.py genome_File")

    main(sys.argv[1])