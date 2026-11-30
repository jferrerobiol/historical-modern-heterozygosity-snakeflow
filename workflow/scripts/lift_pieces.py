#!/usr/bin/env python3
"""Cuts a bedGraph into pieces for liftOver, each with a chain file that holds only what the piece can use.

liftOver walks a chain from its first block for every line it lifts. Between two bird genomes one chain covers
most of a chromosome in hundreds of thousands of blocks, so lifting the scores of a chromosome base by base
takes a time that grows with the square of its length (more than a day for the largest chromosomes).

What liftOver does with a line depends only on the blocks that overlap the line. So the bedGraph is cut into
pieces of consecutive lines of one sequence, and each piece gets the chains of that sequence reduced to the
blocks that overlap the stretch the piece covers. The lifted lines are the same as with the whole chain file.

    lift_pieces.py scores.bedGraph over.chain folder lines_per_piece

writes folder/<number>.bedGraph and folder/<number>.chain. The bedGraph must be sorted by position within each
sequence, with all the lines of a sequence together (as bigWigToBedGraph writes it).
"""

import os
import sys
from array import array
from bisect import bisect_left, bisect_right


def read_chains(path, wanted):
    """Chains by target name: (header fields, block starts on the target, on the query, block sizes)."""
    chains = {}
    with open(path) as handle:
        header = None
        for line in handle:
            if line.startswith("chain"):
                header = line.split()
                keep = header[2] in wanted
                if keep:
                    t_starts, q_starts, sizes = array("q"), array("q"), array("q")
                    t, q = int(header[5]), int(header[10])
                continue
            fields = line.split()
            if not fields or header is None or not keep:
                continue
            size = int(fields[0])
            t_starts.append(t)
            q_starts.append(q)
            sizes.append(size)
            if len(fields) == 3:
                t += size + int(fields[1])
                q += size + int(fields[2])
            else:
                if t + size != int(header[6]) or q + size != int(header[11]):
                    sys.exit(f"chain {header[12]}: the blocks do not end where the header says")
                chains.setdefault(header[2], []).append((header, t_starts, q_starts, sizes))
                header = None
    return chains


def write_chains(path, chains, start, end):
    """The chains reduced to the blocks that overlap start-end of the target."""
    with open(path, "w") as out:
        for header, t_starts, q_starts, sizes in chains:
            if int(header[5]) >= end or int(header[6]) <= start:
                continue
            first = max(0, bisect_right(t_starts, start) - 1)
            if t_starts[first] + sizes[first] <= start:
                first += 1
            last = bisect_left(t_starts, end) - 1
            if first > last:
                continue
            fields = list(header)
            fields[5] = str(t_starts[first])
            fields[6] = str(t_starts[last] + sizes[last])
            fields[10] = str(q_starts[first])
            fields[11] = str(q_starts[last] + sizes[last])
            lines = [" ".join(fields)]
            for k in range(first, last):
                lines.append(
                    f"{sizes[k]}\t{t_starts[k + 1] - t_starts[k] - sizes[k]}\t{q_starts[k + 1] - q_starts[k] - sizes[k]}"
                )
            lines.append(f"{sizes[last]}\n\n")
            out.write("\n".join(lines))


def main():
    bedgraph, chain_file, folder, per_piece = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    os.makedirs(folder, exist_ok=True)

    names = set()
    with open(bedgraph) as handle:
        previous = None
        for line in handle:
            name = line[: line.index("\t")]
            if name != previous:
                if name in names:
                    sys.exit(f"the lines of {name} are not together in {bedgraph}")
                names.add(name)
                previous = name
    chains = read_chains(chain_file, names)

    pieces = 0
    lines_out = 0

    def close(out, name, start, end):
        out.close()
        write_chains(os.path.join(folder, f"{pieces:06d}.chain"), chains.get(name, []), start, end)

    out, name, start, end, n, previous_start = None, None, None, None, 0, 0
    with open(bedgraph) as handle:
        for line in handle:
            fields = line.split("\t", 3)
            if out is None or fields[0] != name or n >= per_piece:
                if out is not None:
                    close(out, name, start, end)
                pieces += 1
                out = open(os.path.join(folder, f"{pieces:06d}.bedGraph"), "w")
                name, start, end, n = fields[0], int(fields[1]), int(fields[2]), 0
            line_start, line_end = int(fields[1]), int(fields[2])
            if n and line_start < previous_start:
                sys.exit(f"{bedgraph} is not sorted by position: {name} {line_start}")
            previous_start = line_start
            end = max(end, line_end)
            out.write(line)
            n += 1
            lines_out += 1
    if out is not None:
        close(out, name, start, end)
    print(f"{lines_out} lines of {len(names)} sequences in {pieces} pieces", file=sys.stderr)


if __name__ == "__main__":
    main()
