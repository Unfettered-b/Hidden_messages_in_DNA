import numpy as np
import sys

def hamming_distance_np(s1, s2):
    """Vectorized hamming for single strings"""
    return np.sum(np.frombuffer(s1.encode(), 'S1') != np.frombuffer(s2.encode(), 'S1'))

def appr_pattern_match_fast(pattern, genome, d):
    """100x faster: vectorized sliding window comparison"""
    size = len(pattern)
    n = len(genome) - size + 1
    
    genome_array = np.frombuffer(genome.encode(), dtype = np.uint8)
    pattern_array = np.frombuffer(pattern.encode(), dtype= np.uint8)
    windows = np.lib.stride_tricks.sliding_window_view(genome_array, size)
    
    # Vectorized hamming across ALL positions
    distances = np.sum(windows != pattern_array, axis=1)
    
    return np.where(distances <= d)[0].tolist()





def main(file):
    with open(file) as f:
        pattern = next(f).strip().upper()
        genome = next(f).strip().upper()
        d = int(next(f).strip())
    
    print(f"Pattern: '{pattern}' ({len(pattern)})")
    print(f"Genome: '{genome[:50]}...' ({len(genome)})")  # DEBUG
    if not genome:
        raise ValueError("Empty genome after strip()!")
    
    positions = appr_pattern_match_fast(pattern, genome, d)

    print("Starting positions: ", " ".join(map(str, positions)))

    print(f"Number of matches with atmost {d} mismatches: ", len(positions))

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python approximate_pattern_match.py input_file.txt", file=sys.stderr)
        sys.exit(1)  # ✅ Fixed: Added ()
    
    main(sys.argv[1])
