"""
Solve the Clump Finding Problem (restated below). You will need to make sure that your algorithm is efficient enough to handle a large dataset.

Clump Finding Problem: Find patterns forming clumps in a string.

Input: A string Genome, and integers k, L, and t.
Output: All distinct k-mers forming (L, t)-clumps in Genome.
"""
from collections import defaultdict 
import sys
import os

def index_matrix_creator(genome, k):
    matrix = defaultdict(list)
    for _ in range(len(genome)-k+1):
        pattern = genome[int(_):int(_+k)]
        matrix[pattern].append(_)
    
    return matrix

def largest_cluster(numbers, window_size, k):
    if not numbers:
        return []
    
    numbers.sort()
    max_count = 0
    best_start, best_end = 0, 0
    
    # Sliding window: track max numbers in any window_size
    left = 0
    for right in range(len(numbers)):
        # Shrink window from left if it exceeds window_size
        while numbers[right] - numbers[left] > window_size - k:
            left += 1
        
        # Current window [left:right+1] fits within window_size
        current_count = right - left + 1
        if current_count > max_count:
            max_count = current_count
            best_start, best_end = left, right + 1
    
    return numbers[best_start:best_end], max_count



def clump_finder(genome, k, L, t):
    # get a index matrix of all pattern starting positions
    ind_matrix = index_matrix_creator(genome, k)

    cluster_matrix = defaultdict(list)

    res = []

    for pattern, indices in ind_matrix.items():
        if len(indices) < t:
            continue

        rng, count  = largest_cluster(indices, L, k)
        if count < t:
            continue

        cluster_matrix[pattern] = rng
        res.append(pattern)

    return res


def main(file):
    filename = os.path.basename(file).split(".")[0]
    output_dir = os.path.join(os.path.dirname(file), "output")
    outfilename = f"{filename}_output.txt"
    outpath = os.path.join(output_dir, outfilename)

    with open(file, 'r') as f:
        lines = f.readlines()

        genome = lines[0].strip()
        params = lines[1].strip()

        param_list = params.split(" ")
        k, L, t = map(int, param_list)

    

    # print(genome, k, L, t, sep = "\n")

    clumped_pattern = clump_finder(genome, k, L, t)

    outcontent = " ".join(clumped_pattern)

    with open(outpath, 'w') as out:
        out.write(outcontent)

    print("Clumped patterns: ", outcontent)
    print(f"output saved to {outpath}")



if __name__ == "__main__":
    main(sys.argv[1])