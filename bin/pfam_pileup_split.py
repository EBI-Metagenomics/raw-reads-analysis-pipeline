#!/usr/bin/env python3
"""PFAM_PILEUP's blocks: kfp-pileup call per block of targets, not per sample.

call holds a sample's alignments in memory and runs its EM on one core (pfam-arms, Codon 2026-12-15: 181 GB and 14 h
on ERR2984773, the smallest Zymo run). Targets that share reads are joined into components (any two sharing at least
SHARE of the smaller one's pairs, as kfp-pileup asm does). A target weighs the map lines of the pairs whose best
target it is, as call's time and memory follow its alignments. A component of more than MAX_LINES is cut at its
weakest links, SHARE raised within it by CUT_STEP until its pieces fit (one target heavier
than MAX_LINES stays whole), and the pieces are packed into blocks of at most MAX_LINES. Each target is owned by one
block. A pair goes to the block of each of its targets, with all its lines; a block's reference takes its own targets,
every target its pairs have lines to (the halo) and every neighbour, so a read is weighed over the same alignments,
with the same roles, in every block it goes to, and the pileup of an owned target is the one call makes on the whole
sample. Only the EM's shares differ: a halo target is fitted on the pairs it shares with the block alone. Pairs with
no target line are dropped, as no target's pileup takes them.

usage:
  pfam_pileup_split.py blocks TARGET_LINES PAIR_LINES MAX_LINES OUT_DIR
      TARGET_LINES: read<TAB>protein<TAB>bits, the map lines to targets (pfam_pileup_ref.py's targets.ids)
      PAIR_LINES: read<TAB>lines, a mate's map lines to kept proteins, for the reads with a target line
      writes OUT_DIR/reads.tsv (pair, block; a row per block of the pair's targets), OUT_DIR/targets.tsv (protein,
      owning block) and OUT_DIR/members.tsv (protein, block: every target in a block's reference); prints JSON
  pfam_pileup_split.py refs REF_DIR SPLIT_DIR OUT_DIR
      writes OUT_DIR/b<i>/{ref.fa,refs.tsv,molecule.txt,owned.ids} from pfam_pileup_ref.py's REF_DIR
  pfam_pileup_split.py merge OUT_DIR BLOCK_DIR...
      joins the blocks' call outputs, each target's rows from the block that owns it (BLOCK_DIR/owned.ids) and each
      recruited pair once: tables with a block column, FASTAs, FASTQs and the GFF; prints the counts (each block's
      stats in OUT_DIR/stats.json)
"""

import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import polars as pl

SHARE = 0.2
CUT_STEP = 0.1  # SHARE's step when a component over MAX_LINES is cut
JOIN_ROWS = 50_000_000  # rows of the target self-join at a time, about 1 GB


def blocks(lines, pair_lines, max_lines, out):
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
    qt = qt.drop("part")
    # a target's weight: the map lines (both mates, every kept protein) of the pairs whose best target it is, what
    # call's time and memory follow (its alignments), where the gather's expected mates do not (lines per pair
    # differ between samples)
    lines_of = (
        pl.scan_csv(pair_lines, separator="\t", has_header=False, new_columns=["q", "n"],
                    schema_overrides={"q": pl.String, "n": pl.Int64})  # fmt: skip
        .select(pl.col("q").str.replace(r"/[12]$", "").hash(seed=0), "n")
        .group_by("q")
        .agg(pl.col("n").sum())
    )
    best = scan.select(pl.col("q").hash(seed=0), "t", "bits").group_by("q").agg(
        pl.col("t").sort_by("bits", "t", descending=[True, False]).first()
    )
    cost = dict(
        best.join(lines_of, on="q").group_by("t").agg(pl.col("n").sum()).collect(engine="streaming").iter_rows()
    )
    edges = list(shared.iter_rows())

    def groups(members, share):
        """members joined where two share at least share of the smaller one's pairs"""
        parent = {x: x for x in members}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for a, b, n in edges:
            if a in parent and b in parent and n >= share * min(size[a], size[b]):
                parent[find(a)] = find(b)
        by = defaultdict(list)
        for x in members:
            by[find(x)].append(x)
        return list(by.values())

    def weight(c):
        return sum(cost.get(x, 0) for x in c)

    def cut(c, share):
        """a component over max_lines split at its weakest links: SHARE raised within it until the pieces fit"""
        if weight(c) <= max_lines or len(c) == 1 or share > 1.0:
            return [c]
        # ponytail: each level scans every edge, cheap next to the self-join; per-component edges if not
        return [p for g in groups(c, share) for p in cut(g, share + CUT_STEP)]

    comps = groups(list(size), SHARE)
    pieces = []
    for c in comps:
        pieces += cut(c, SHARE + CUT_STEP)
    # first fit, the heaviest piece first; one heavier than MAX_LINES is a block of its own
    load, block_of = [], {}
    for c in sorted(pieces, key=lambda c: (-weight(c), min(c))):
        m = weight(c)
        b = next((i for i, v in enumerate(load) if v + m <= max_lines), len(load))
        if b == len(load):
            load.append(0)
        load[b] += m
        for x in c:
            block_of[x] = b
    tb = pl.DataFrame(
        {"t": list(block_of), "block": list(block_of.values())}, schema={"t": pl.String, "block": pl.Int64}
    )
    tb.write_csv(out / "targets.tsv", separator="\t", include_header=False)
    # a pair goes to the block of each of its targets, with all its lines; a block's reference takes every target
    # its pairs have lines to, its own and others' (the halo), so each read is weighed over the same alignments in
    # every block it is in, and each target is kept from the block that owns it (merge)
    qb = qt.join(tb, on="t").select("q", "block").unique()
    members = qb.join(qt, on="q").select("t", "block").unique().sort("block", "t")
    members.write_csv(out / "members.tsv", separator="\t", include_header=False)
    reads = (
        scan.select("q", "t").unique().join(tb.lazy(), on="t").select("q", "block").unique()
        .collect(engine="streaming")
    )  # fmt: skip
    reads.write_csv(out / "reads.tsv", separator="\t", include_header=False)
    print(json.dumps({
        "blocks": len(load), "components": len(comps), "pieces": len(pieces), "targets": len(block_of),
        "pairs": reads["q"].n_unique(), "pair_routes": reads.height, "halo_targets": members.height - len(block_of),
        "lines": sum(cost.values()), "max_block_lines": max(load, default=0),
    }))  # fmt: skip


def refs(ref_dir, split, out):
    def table(name):
        return pl.read_csv(split / name, separator="\t", has_header=False, new_columns=["t", "block"],
                           schema_overrides={"t": pl.String, "block": pl.Int64})  # fmt: skip

    owner, members = table("targets.tsv"), table("members.tsv")
    n = int(owner["block"].max() or 0) + 1 if owner.height else 0
    member = {(t, b) for t, b in members.iter_rows()}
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
        keep = [r for r in rows if r[role] != "target" or (r[1], b) in member]
        (d / "owned.ids").write_text("".join(f"{t}\n" for t in owner.filter(pl.col("block") == b)["t"]))
        with open(d / "ref.fa", "w") as fa, open(d / "refs.tsv", "w") as rt:
            rt.write(head)
            for i, r in enumerate(keep):  # units numbered 0.. within the block
                r = [str(i), *r[1:4], str(i), *r[5:]]
                rt.write("\t".join(r) + "\n")
                fa.write(f">{r[1]}\n{''.join(seqs[r[1]])}")
        (d / "molecule.txt").write_text((ref_dir / "molecule.txt").read_text())
    print(json.dumps({"blocks": n}))


def merge(out, dirs):
    """Each target's rows from the block that owns it (owned.ids), a block's halo targets left out; each recruited
    pair once, from the first block that recruited it to a target it owns."""
    out.mkdir(parents=True, exist_ok=True)
    dirs = sorted(dirs, key=lambda d: int(d.name.rsplit("_b", 1)[1]))
    owned = {d: set((d / "owned.ids").read_text().split()) for d in dirs}
    pairs = {d: set() for d in dirs}  # the pairs a block recruited to its own targets
    names = sorted({f.name for d in dirs for f in d.iterdir() if f.is_file()} - {"owned.ids"},
                   key=lambda n: n != "recruited.tsv.gz")  # fmt: skip
    counts, stats, seen, fq_mates = {}, {}, set(), None

    def pair(read):
        return read[:-2] if read[-2:] in ("/1", "/2") else read

    for name in names:
        parts = [(d.name.rsplit("_b", 1)[1], d, d / name) for d in dirs if (d / name).is_file()]
        if name in ("counts.json", "stats.json"):
            for b, _, f in parts:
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
        elif name.endswith(".fq.gz"):  # a pair once, from the first block that owns it
            n = 0
            with gzip.open(out / name, "wt", compresslevel=1) as g:
                for _, d, f in parts:
                    with gzip.open(f, "rt") as h:
                        for rec in zip(h, h, h, h, strict=True):
                            q = pair(rec[0][1:].split()[0])
                            if q in pairs[d] and (q, name) not in seen:
                                seen.add((q, name))
                                g.writelines(rec)
                                n += 1
            fq_mates = (fq_mates or 0) + n
        elif name.endswith(".fna"):  # a record's name is its target's, or (genes) the target's and _<n>
            with open(out / name, "w") as g:
                for _, d, f in parts:
                    keep = False
                    for line in open(f):
                        if line.startswith(">"):
                            x = line[1:].split()[0]
                            keep = (x.rsplit("_", 1)[0] if name.endswith("genes.fna") else x) in owned[d]
                            counts[name] = counts.get(name, 0) + keep
                        if keep:
                            g.write(line)
        elif name.endswith(".tsv") or name == "recruited.tsv.gz":
            op = gzip.open if name.endswith(".gz") else open
            with op(out / name, "wt") as g:
                head, rows = None, 0
                for b, d, f in parts:
                    with op(f, "rt") as h:
                        first = h.readline()
                        if not first:
                            continue
                        cols = first.rstrip("\n").split("\t")
                        if head is None:
                            head = first
                            g.write(f"block\t{first}")
                        # rows by target: seq_id, else cluster_rep (units); sources.tsv, by unit number, kept whole
                        key = next((cols.index(c) for c in ("seq_id", "cluster_rep") if c in cols), None)
                        for line in h:
                            r = line.rstrip("\n").split("\t")
                            if key is not None and r[key] not in owned[d]:
                                continue
                            if name == "recruited.tsv.gz":
                                pairs[d].add(pair(r[0]))
                            g.write(f"{b}\t{line}")
                            rows += 1
                counts[name] = rows
        elif name.endswith(".gff"):
            with open(out / name, "w") as g:
                g.write("##gff-version 3\n")
                for _, d, f in parts:
                    g.writelines(x for x in open(f) if not x.startswith("#") and x.split("\t", 1)[0] in owned[d])
    # the counts summed over blocks include the halo's; the merged files' own
    for k, name in (("consensus_sequences", "consensus.fna"), ("variants", "variants.tsv"), ("units", "units.tsv")):
        if name in counts:
            counts[k] = counts.pop(name)
    if fq_mates is not None:
        counts["recruited_mates"] = fq_mates
    counts = {k: v for k, v in counts.items() if not k.endswith((".tsv", ".fna", ".gz"))}
    (out / "stats.json").write_text(json.dumps({"blocks": stats}, indent=1))
    print(json.dumps(counts | {"blocks": len(dirs)}))


def main():
    cmd, *a = sys.argv[1:]
    if cmd == "blocks":
        blocks(a[0], a[1], float(a[2]), Path(a[3]))
    elif cmd == "refs":
        refs(Path(a[0]), Path(a[1]), Path(a[2]))
    elif cmd == "merge":
        merge(Path(a[0]), [Path(x) for x in a[1:]])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
