def reverse_complement(seq):
    reverse = seq[::-1]
    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
    return ''.join(complement[base] for base in reverse)
    """Return the reverse complement of a DNA sequence."""


def file_reader(file_path):
    with open(file_path, 'r') as file:
        return file.read().strip()


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 2:
        print("Usage: python reverse_complement.py <DNA_sequence>")
        sys.exit(1)
    dna_sequence = file_reader(sys.argv[1])
    rev_comp = reverse_complement(dna_sequence)
    print(rev_comp)
    with open("reverse_complement.txt", "w") as out_file:
        out_file.write(rev_comp)