# program solving the profile most probable kmer 


import sys


def reader(file):
    with open(file) as f:
        
        dna = next(f).strip()
        k = int(next(f).strip())
        profile ={
        "A":list(map(float, next(f).strip().split())),
        "C": list(map(float, next(f).strip().split())),
        "G": list(map(float, next(f).strip().split())),
        "T": list(map(float, next(f).strip().split()))
        }
    
    return dna, k, profile

def probability(kmer, profile):
    p = 1
    for i in range(len(kmer)):
        p = p*profile[f"{kmer[i]}"][i]

    return p


def best_kmer(dna, k, profile):
    bestp = 0
    best_kmer = None
    for i in range(len(dna)-k+1):
        kmer = dna[i:i+k]
        p = probability(kmer, profile)

        if p > bestp:
            bestp = p
            best_kmer = kmer
    
    return best_kmer

def main(file):
    dna, k, profile = reader(file)

    print(best_kmer(dna, k, profile))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python profile_probable_kmer.py input_file.txt")
        sys.exit()
    
    main(sys.argv[1])
