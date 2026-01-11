# program to calculate skew and plot

import sys
import matplotlib.pyplot as plt
import numpy as np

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


def plot_skew(skew_list, seq):
    fig, ax = plt.subplots(figsize = (14, 4))

    for i in range(1, len(skew_list)):
        if skew_list[i] > skew_list[i-1]:
            color = 'green'
        elif skew_list[i] < skew_list[i - 1]:
            color = 'red'
        else:
            color = 'grey'

        
        ax.plot([i-1, i], [skew_list[i-1], skew_list[i]], color = color, zorder = 1)
        ax.plot(i, skew_list[i], marker = "o", color = color,  markersize = 6, zorder = 2)

           
    for i, base in enumerate(seq):
        if base == "G":
            color = 'green'
        elif base == 'C':
            color = 'red'
        else:
            color = "black"
        ax.text(i+0.5, -3.5, base, ha = 'center', va = 'top', fontsize = 14, color =color)
    
    ax.set_xlabel("Position", fontsize = 12)
    ax.set_ylabel("Skew", fontsize = 12)
    ax.grid(True, alpha = 0.7)
    ax.axhline(y=0, color = 'black', linewidth = 0.5, alpha = 0.3)

    plt.tight_layout()
    plt.show()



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

def main(file):
    with open(file, 'r') as f:
        seq = f.read()

    seq = seq.upper()
    
    seq = seq.strip()
    #print(seq)
    skew_list = skew_array(seq)
    #print(" ".join(map(str, skew_list)))
    if len(seq) < 50:
        plot_skew(skew_list, seq)
    else:
        plot_skew_simple(skew_list)

    print(" ".join(map(str, minimum_skew(skew_list))))
    



if __name__ == "__main__":
    main(sys.argv[1])
