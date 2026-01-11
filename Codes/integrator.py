# evaluator script for DosR upstream motifs


from Gibbs_sampler import GibbsSamplerWithRestarts, make_profile
from modified_median_motif_list import Modified_median_string_list, HammingDistance
from tqdm import tqdm
import pandas as pd
from collections import defaultdict
import sys



def fasta_reader(file):
    with open(file, 'r') as f:
        lines = f.readlines()
        sequences = defaultdict(str)

        header = ""
        sequence = ""

        for line in lines:
            line = line.strip()
            if line.startswith(">"):
                if sequence != "":
                    sequences[header] = sequence
                    sequence = ""
                header = line[1:]
            else:
                sequence += line
            
        if sequence != "":
            sequences[header] = sequence
    
    return list(sequences.values())

def is_fasta(file):
    with open(file, 'r') as f:
        for line in f:
            if ">" in line:
                return True
    
    return False


def sequence_reader(file):
    with open(file, 'r') as f:
        lines = f.readlines()

    return list(map(str.strip, lines))


def score(list_of_motifs):
    profile = make_profile(list_of_motifs)
    consensus = ""
    for i in range(len(list_of_motifs[0])):
        nuc = max("ATGC", key=lambda x: profile[x][i])
        consensus += nuc
    
    return consensus, sum(map(HammingDistance, list_of_motifs,[consensus]*len(list_of_motifs)))
         



def main(file):
    # parameterscc
    k = [8, 9, 10, 11, 12]
    iterations = 2000
    restarts = 20
    

    if is_fasta(file):
        sequences = fasta_reader(file)
    else:
        sequences = sequence_reader(file)

    t = len(sequences)

    summary = []
    summary.append(["k", "median_motif", "median_score", "gibbs_motif", "gibbs_score"])

    for k_value in tqdm(k):
        median_motifs, median_score = Modified_median_string_list(dna_list=sequences, k=k_value)

        motifs_list = GibbsSamplerWithRestarts(
            Dna=sequences,
            k=k_value,
            t=t,
            N=iterations,
            restarts=restarts
        )

        gibbs_consensus, gibbs_score = score(motifs_list)

        summary.append([k_value, median_motifs, median_score, gibbs_consensus, gibbs_score])


    data = pd.DataFrame(summary)

    data.to_csv("DosR_motifs.csv")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python integrator.py sequence_file.txt/fasta")
        sys.exit()
    
    main(sys.argv[1])


    
    



