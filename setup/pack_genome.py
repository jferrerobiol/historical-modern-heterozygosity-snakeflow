"""The authors' assembly made usable as a mapping reference.

The assemblies of Liu et al. hold about 190 sequences named Pseudo... (chromosomes built by synteny with the
zebra finch, with Z, W and a few unlocalised pieces) and 0.8 to 1.6 million unplaced contigs, most under
1 kb, whose names contain commas and + or - signs. Those names break region lists, and a header of a million
sequences slows every tool. Leaving the contigs out would send their reads (repeats mostly) to the
chromosomes instead.

So the Pseudo... sequences are written as they are, and the unplaced contigs are joined, in their order,
into sequences named Unplaced_1, Unplaced_2, ... of about 50 Mb, with 50 N between contigs: reads of the
contigs still map there, and nothing downstream uses those sequences. (500 N between 1.6 million contigs
added 0.8 Gb to the genome, and coverage is counted over the whole genome.) A table says where each contig went.

Use:  pack_genome.py assembly.fasta genome.fasta unplaced_contigs.tsv
"""
import sys

GAP, LIMIT, WIDTH = "N" * 50, 50_000_000, 80
src, out_path, table_path = sys.argv[1:4]


def records(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].strip(), []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def write(out, name, seq):
    out.write(f">{name}\n")
    for i in range(0, len(seq), WIDTH):
        out.write(seq[i:i + WIDTH] + "\n")


kept = packed = 0
pack, pack_len, n_pack = [], 0, 0
with open(out_path, "w") as out, open(table_path, "w") as table:
    table.write("contig\tlength\tpacked_into\tstart\n")

    def flush():
        global pack, pack_len, n_pack
        if pack:
            n_pack += 1
            write(out, f"Unplaced_{n_pack}", GAP.join(pack))
            pack, pack_len = [], 0

    for name, seq in records(src):
        if name.split()[0].startswith("Pseudo"):
            write(out, name.split()[0], seq)
            kept += 1
            continue
        if pack_len + len(seq) > LIMIT:
            flush()
        start = pack_len + (len(GAP) if pack else 0)
        table.write(f"{name}\t{len(seq)}\tUnplaced_{n_pack + 1}\t{start}\n")
        pack.append(seq)
        pack_len = start + len(seq)
        packed += 1
    flush()
print(f"{kept} Pseudo sequences kept, {packed} unplaced contigs packed into {n_pack} sequences")
