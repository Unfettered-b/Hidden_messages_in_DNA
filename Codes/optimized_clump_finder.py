# clump finder optimized
from collections import defaultdict
import os
import sys


def clump_finder_opt(genome, k, L, t):
    n = len(genome)
    freq = defaultdict(int)
    clumps  = set()

    for i in range(L-k+1):
        freq[genome[i : i+k]] += 1

    for kmer, count in freq.items():
        if count >= t:
            clumps.add(kmer)

    
    for i in range(1, n-L+1):
        old_kmer = genome[i-1:i-1+k]
        new_kmer = genome[i+L-k: i+L]

        freq[old_kmer] -= 1
        freq[new_kmer] += 1

        if freq[new_kmer] >= t:
            clumps.add(new_kmer)
        
    return sorted(clumps)
    
def main(file):
    filename = os.path.basename(file).split(".")[0]
    output_dir = os.path.join(os.path.dirname(file), "output")
    outfilename = f"{filename}_output_opt.txt"
    outpath = os.path.join(output_dir, outfilename)

    with open(file, 'r') as f:
        lines = f.readlines()

        genome = lines[0].strip()
        params = lines[1].strip()

        param_list = params.split(" ")
        k, L, t = map(int, param_list)

    

    # print(genome, k, L, t, sep = "\n")

    clumped_pattern = clump_finder_opt(genome, k, L, t)
    print(len(clumped_pattern))

    outcontent = " ".join(list(clumped_pattern))

    with open(outpath, 'w') as out:
        out.write(outcontent)

    print("Clumped patterns: ", outcontent)
    print(f"output saved to {outpath}")


if __name__ == "__main__":
    main(sys.argv[1])