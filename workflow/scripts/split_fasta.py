"""A fasta file split into a fixed number of files of similar size, whole sequences only.

The sequences are taken from the longest to the shortest and each goes to the file that is smallest so far:
the large chromosomes end up alone and the small scaffolds together.

Use:  split_fasta.py genome.fasta folder number_of_parts
"""
import os
import sys

fasta, folder, parts = sys.argv[1], sys.argv[2], int(sys.argv[3])

# first pass: where each sequence starts and how long it is
sequences = []  # name, offset of the header line, length
with open(fasta, "rb") as f:
    offset = 0
    for line in f:
        if line.startswith(b">"):
            sequences.append([line[1:].split()[0].decode(), offset, 0])
        else:
            sequences[-1][2] += len(line.strip())
        offset += len(line)
if len(sequences) < parts:
    sys.exit(f"{len(sequences)} sequences cannot fill {parts} parts: lower neutral: parts in the config")

sizes = [0] * parts
part_of = {}
for name, offset, length in sorted(sequences, key=lambda s: -s[2]):
    smallest = sizes.index(min(sizes))
    part_of[name] = smallest
    sizes[smallest] += length

os.makedirs(folder, exist_ok=True)
outputs = [open(os.path.join(folder, f"part_{i + 1:02d}.fasta"), "wb") for i in range(parts)]
with open(fasta, "rb") as f:
    out = None
    for line in f:
        if line.startswith(b">"):
            out = outputs[part_of[line[1:].split()[0].decode()]]
        out.write(line)
for out in outputs:
    out.close()

for i, size in enumerate(sizes):
    names = [n for n, p in part_of.items() if p == i]
    shown = ", ".join(names[:5]) + (", ..." if len(names) > 5 else "")
    print(f"part_{i + 1:02d}\t{size}\t{len(names)} sequences\t{shown}")
