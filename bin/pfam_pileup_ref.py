#!/usr/bin/env python3
"""kfp-pileup call's reference from a sample's kap map reference and its gather.

Targets are the proteins whose expected mates (the gather's EM, PROTEINS_TSV's `mates`) reach MIN_MATES; every other
protein of the map reference is a neighbour: call keeps a read's lines on all of them, and a read whose best line is
a neighbour's leaves the pileups, so a protein too shallow to pile up still takes its own reads. Proteins PFAM_MAP
dropped (a NUL or no residue letter) are left out, as no line names them.

With MIN_NEIGHBOUR > 0 a protein under that many expected mates is left out as well. OUT_DIR/keep.ids lists the
proteins kept, for filtering the map lines on their way to call (call stops at a line to a protein not in its
reference), and OUT_DIR/targets.ids the targets (pfam_pileup_split.py's blocks). The gather's EM ran over the
same lines, so such a protein lost every read it had a line to; its lines
(mostly near-identical MGnify members of a target or neighbour, each kept as its own unit) only cost call memory.

usage: pfam_pileup_ref.py MAP_REF_FAA PROTEINS_TSV MIN_MATES OUT_DIR [MIN_NEIGHBOUR]
Writes OUT_DIR/{ref.fa,refs.tsv,molecule.txt,keep.ids,targets.ids} and prints the role counts as JSON.
"""

import json
import re
import sys
from pathlib import Path

BAD = re.compile(r"\x00|^[^A-Za-z]*$")


def fasta(path):
    name, seq = None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def main():
    faa, proteins, min_mates, out = (
        sys.argv[1],
        sys.argv[2],
        float(sys.argv[3]),
        Path(sys.argv[4]),
    )
    min_neighbour = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    out.mkdir(parents=True, exist_ok=True)
    with open(proteins) as f:
        head = f.readline().rstrip("\n").split("\t")
        p, m = head.index("protein"), head.index("mates")
        mates = {
            r[p]: float(r[m]) if r[m] else 0.0
            for r in (line.rstrip("\n").split("\t") for line in f)
        }
    targets = {x for x, v in mates.items() if v >= min_mates}
    n = {"target": 0, "neighbour": 0, "dropped": 0, "pruned": 0}
    keep, tids = open(out / "keep.ids", "w"), open(out / "targets.ids", "w")
    with open(out / "ref.fa", "w") as fa, open(out / "refs.tsv", "w") as refs:
        refs.write(
            "unit\tcluster_rep\tprotein_id\trep\tcomponent\trole\tseq_id\tlength\n"
        )
        for name, seq in fasta(faa):
            if BAD.search(seq):
                n["dropped"] += 1
                continue
            if min_neighbour > 0 and name not in targets and mates.get(name, 0.0) < min_neighbour:
                n["pruned"] += 1
                continue
            keep.write(f"{name}\n")
            if name in targets:
                tids.write(f"{name}\n")
            i = (
                n["target"] + n["neighbour"]
            )  # units numbered 0.. over the proteins kept
            role = "target" if name in targets else "neighbour"
            n[role] += 1
            fa.write(f">{name}\n{seq}\n")
            refs.write(f"{i}\t{name}\t{name}\ttrue\t{i}\t{role}\t{name}\t{len(seq)}\n")
    keep.close()
    tids.close()
    (out / "molecule.txt").write_text("protein\n")
    print(json.dumps(n | {"min_mates": min_mates, "min_neighbour": min_neighbour}))


if __name__ == "__main__":
    main()
