import pandas as pd
from collections import defaultdict
import sys

def find_mer(seq, k:int):
    mers = defaultdict(int)
    for i in range(len(seq) - k + 1):
        mer = seq[i:i+k]
        mers[mer] += 1

    return mers


def seq_reader(file):
    with open(file, 'r') as f:
        lines = f.readlines()
        seq = lines[0].strip()
        k = int(lines[1].strip())
        return seq, k
    


def main(file):
    seq, k = seq_reader(file)
    mers_count = find_mer(seq, k)
    print(max(mers_count, key=mers_count.get))
    df = pd.DataFrame(list(mers_count.items()), columns=['mer', 'count'])
    print(df.sort_values(by='count', ascending=False).head(10))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python most_common_mers.py <file>")
        sys.exit(1)

    sequence = sys.argv[1]
    main(sequence)