#!/usr/bin/env python3
"""PFAM_PILEUP's blocks: kfp-pileup call per block of whole target components, not per sample.

call holds a sample's alignments in memory and runs on one core for most of its time (pfam-arms, Codon 2026-12-15:
181 GB and 14 h on ERR2984773, the smallest Zymo run). Targets that share reads are joined into components (any two
sharing at least SHARE of the smaller one's pairs, as kfp-pileup asm does), and components are packed into blocks of
at most MAX_MATES expected mates (the gather's EM). A pair goes to the block of its best target line, with its lines to
that block's targets and to every neighbour; lines to other blocks' targets are dropped, as are pairs with no target
line, which no target's pileup takes. Each block's reference is its targets and every neighbour of the sample.

usage:
  pfam_pileup_split.py blocks TARGET_LINES PROTEINS_TSV MAX_MATES OUT_DIR
      TARGET_LINES: read<TAB>protein<TAB>bits, the map lines to targets (pfam_pileup_ref.py's targets.ids)
      writes OUT_DIR/reads.tsv (pair, block) and OUT_DIR/targets.tsv (protein, block); prints the blocks as JSON
  pfam_pileup_split.py refs REF_DIR TARGETS_TSV OUT_DIR
      writes OUT_DIR/b<i>/{ref.fa,refs.tsv,molecule.txt} from pfam_pileup_ref.py's REF_DIR
  pfam_pileup_split.py merge OUT_DIR BLOCK_DIR...
      joins the blocks' call outputs: tables (one header, a block column added), FASTAs and FASTQs concatenated, the
      GFF with one header; prints the counts summed over blocks (each block's stats in OUT_DIR/stats.json)
"""

import gzip
import json
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import polars as pl

SHARE = 0.2
JOIN_ROWS = 50_000_000  # rows of the target self-join at a time, about 1 GB


def blocks(lines, proteins, max_mates, out):
    out.mkdir(parents=True, exist_ok=True)
    # read names hashed to integers: the table is every line to a target, and a read with lines to k targets is k*k
    # rows in the self-join, so that runs on a bucket of reads at a time and its counts are summed
    scan = pl.scan_csv(
        lines, separator="\t", has_header=False, new_columns=["q", "t", "bits"],
        schema_overrides={"q": pl.String, "t": pl.String, "bits": pl.Float32},
    ).with_columns(pl.col("q").str.replace(r"/[12]$", ""))  # fmt: skip
    qt = scan.select(pl.col("q").hash(seed=0), "t").unique().collect(engine="streaming")
    size = dict(qt.group_by("t").len().iter_rows())
    k = qt.group_by("q").len()["len"]
    n = max(1, int((k.cast(pl.Float64) ** 2).sum() // JOIN_ROWS) + 1)
    qt = qt.with_columns(part=pl.col("q") % n)
    shared = (
        pl.concat(
            g.join(g, on="q").filter(pl.col("t") < pl.col("t_right")).group_by("t", "t_right").len()
            for g in qt.partition_by("part", include_key=False)
        )
        .group_by("t", "t_right")
        .agg(pl.col("len").sum())
    )
    del qt
    parent = {x: x for x in size}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b, n in shared.iter_rows():
        if n >= SHARE * min(size[a], size[b]):
            parent[find(a)] = find(b)
    mates = dict(
        pl.read_csv(proteins, separator="\t", schema_overrides={"protein": pl.String})
        .select("protein", pl.col("mates").cast(pl.Float64).fill_null(0.0))
        .iter_rows()
    )
    comps = defaultdict(list)
    for x in parent:
        comps[find(x)].append(x)
    # first fit, the largest component first; one larger than MAX_MATES is a block of its own
    load, block_of = [], {}
    for c in sorted(comps.values(), key=lambda c: (-sum(mates.get(x, 0.0) for x in c), min(c))):
        m = sum(mates.get(x, 0.0) for x in c)
        b = next((i for i, v in enumerate(load) if v + m <= max_mates), len(load))
        if b == len(load):
            load.append(0.0)
        load[b] += m
        for x in c:
            block_of[x] = b
    tb = pl.DataFrame(
        {"t": list(block_of), "block": list(block_of.values())}, schema={"t": pl.String, "block": pl.Int64}
    )
    tb.write_csv(out / "targets.tsv", separator="\t", include_header=False)
    # each pair's best target line (the least target name on ties)
    reads = (
        scan.group_by("q")
        .agg(pl.col("t").sort_by("bits", "t", descending=[True, False]).first())
        .join(tb.lazy(), on="t")
        .select("q", "block")
        .collect(engine="streaming")
    )
    reads.write_csv(out / "reads.tsv", separator="\t", include_header=False)
    print(json.dumps({"blocks": len(load), "components": len(comps), "targets": len(block_of),
                      "pairs": reads.height, "max_block_mates": round(max(load, default=0.0), 1)}))  # fmt: skip


def refs(ref_dir, targets, out):
    block_of = dict(
        pl.read_csv(targets, separator="\t", has_header=False, new_columns=["t", "block"],
                    schema_overrides={"t": pl.String, "block": pl.Int64}).iter_rows()
    )  # fmt: skip
    n = max(block_of.values(), default=-1) + 1
    seqs, name = {}, None
    with open(ref_dir / "ref.fa") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line)
    with open(ref_dir / "refs.tsv") as f:
        head = f.readline()
        rows = [line.rstrip("\n").split("\t") for line in f]
    role = head.rstrip("\n").split("\t").index("role")
    for b in range(n):
        d = out / f"b{b}"
        d.mkdir(parents=True, exist_ok=True)
        keep = [r for r in rows if r[role] != "target" or block_of.get(r[1]) == b]
        with open(d / "ref.fa", "w") as fa, open(d / "refs.tsv", "w") as rt:
            rt.write(head)
            for i, r in enumerate(keep):  # units numbered 0.. within the block
                r = [str(i), *r[1:4], str(i), *r[5:]]
                rt.write("\t".join(r) + "\n")
                fa.write(f">{r[1]}\n{''.join(seqs[r[1]])}")
        (d / "molecule.txt").write_text((ref_dir / "molecule.txt").read_text())
    print(json.dumps({"blocks": n}))


def merge(out, dirs):
    out.mkdir(parents=True, exist_ok=True)
    dirs = sorted(dirs, key=lambda d: int(d.name.rsplit("_b", 1)[1]))
    names = sorted({f.name for d in dirs for f in d.iterdir() if f.is_file()})
    counts, stats = {}, {}
    for name in names:
        parts = [(d.name.rsplit("_b", 1)[1], d / name) for d in dirs if (d / name).is_file()]
        if name in ("counts.json", "stats.json"):
            for b, f in parts:
                text = f.read_text().strip()
                if name == "counts.json":  # call logs a line or two before its counts
                    text = text.splitlines()[-1] if text else ""
                x = json.loads(text or "{}")
                if name == "stats.json":
                    stats[b] = x
                else:
                    for k, v in x.items():
                        if isinstance(v, (int, float)):
                            counts[k] = counts.get(k, 0) + v
        elif name.endswith((".fq.gz", ".fna")):  # gzip members and FASTA records concatenate
            with open(out / name, "wb") as g:
                for _, f in parts:
                    with open(f, "rb") as h:
                        shutil.copyfileobj(h, g)
        elif name.endswith(".tsv") or name == "recruited.tsv.gz":
            op = gzip.open if name.endswith(".gz") else open
            with op(out / name, "wt") as g:
                head = None
                for b, f in parts:
                    with op(f, "rt") as h:
                        first = h.readline()
                        if not first:
                            continue
                        if head is None:
                            head = first
                            g.write(f"block\t{first}")
                        for line in h:
                            g.write(f"{b}\t{line}")
        elif name.endswith(".gff"):
            with open(out / name, "w") as g:
                g.write("##gff-version 3\n")
                for _, f in parts:
                    g.writelines(line for line in open(f) if not line.startswith("##gff-version"))
    (out / "stats.json").write_text(json.dumps({"blocks": stats}, indent=1))
    print(json.dumps(counts | {"blocks": len(dirs)}))


def main():
    cmd, *a = sys.argv[1:]
    if cmd == "blocks":
        blocks(a[0], a[1], float(a[2]), Path(a[3]))
    elif cmd == "refs":
        refs(Path(a[0]), a[1], Path(a[2]))
    elif cmd == "merge":
        merge(Path(a[0]), [Path(x) for x in a[1:]])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
