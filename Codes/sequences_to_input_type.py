

import sys

def reader(file):
    with open(file, 'r') as f:
        lines = f.readlines()
        print(lines)
    
    return map(str.strip, lines)


def writer(outfile, content):
    with open(outfile, 'w') as out:
        out.write(content)



writer(sys.argv[2], " ".join(reader(sys.argv[1])))


