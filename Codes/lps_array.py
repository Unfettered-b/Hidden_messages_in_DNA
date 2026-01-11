# python program to pattern match (motif in genome)
import sys
import os
from pathlib import Path


def compute_lps(pattern):
    lps = [0] * len(pattern)
    length = 0
    i = 1

    while i < len(pattern):
        if pattern[i] == pattern[length]:
            length += 1 # indexing is base 1
            lps[i] = length # store the matching suffix index with base 1
            i += 1
        else:
            if length != 0 :
                length  = lps[length - 1] # since we are taking base 1 and we need adjust indexing reference accordingly
            else:
                lps[i] = 0
                i += 1
    
    return lps

def kmp_search(pattern, text):
    lps = compute_lps(pattern)

    i = 0 
    j = 0 

    res = []
    while i < len(text):
        if text[i] == pattern[j]:
            i += 1
            j += 1
        
            if j == len(pattern):
                res.append(i - j)
                
                j = lps[j-1]
            
        else:
            if j != 0:
                j = lps[j-1]
            else:
                i += 1
    print(" ".join(map(str, res)))
    return res


def main(file):
    output_dir = "output"
    output_file = os.path.join(output_dir, "pattern_matching_result.txt")
    
    # os.makedirs is bulletproof on Windows
    os.makedirs(output_dir, exist_ok=True)
    
    # Read input
    with open(file, 'r') as f:
        lines = f.readlines()
        pattern = lines[0].strip()
        text = lines[1].strip()

    search = kmp_search(pattern, text)
    output = " ".join(map(str, search))

    # Write with os.path.join + open
    with open(output_file, 'w') as out:
        out.write(output)
    print(f"Success: {os.path.abspath(output_file)}")

if __name__ == "__main__":
    match len(sys.argv):
        case 3:
            kmp_search(sys.argv[1], sys.argv[2])
        case 2:
            main(sys.argv[1])
        case _:
            print("Usage: python lps_array.py [pattern] [text] or python lps_array.py [file]")
