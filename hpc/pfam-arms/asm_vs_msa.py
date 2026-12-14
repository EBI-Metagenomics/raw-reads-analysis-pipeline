#!/usr/bin/env python3
"""Per sample, the pileup route (molpile's msa.tsv) against the assembly route (PFAM_ASM's
haplotypes.tsv) on the same targets: haplotypes a target, how much of each target the assembly
gets whole, and what the assembly finds that is not a target's (reassigned, out_of_reference).

  asm_vs_msa.py <arm results dir> <sample> ... > asm_vs_msa.tsv

targets       the pileup's consensus CDSs (PFAM_PILEUP consensus.fna)
msa_multi     targets molpile gives >= 2 haplotypes; msa_extra their haplotypes past the first
asm_main      targets with an assembled path of their own; asm_whole those at >= 90% of the
              consensus length; asm_same those whose main path holds the consensus exactly or the
              other way round
asm_multi     targets the assembly gives >= 2 haplotypes; asm_extra the haplotype paths
both_multi    targets multi in both routes
asm_family    targets flagged as an unresolved family (their extra paths not haplotypes)
asm_<class>   the other paths: fragment, reassigned (another protein >= 95%), out_of_reference
              (under 90% to every protein), other, noncoding; oor_bp their bases
"""

import sys
from collections import Counter
from pathlib import Path

CLASSES = ("fragment", "reassigned", "out_of_reference", "other", "noncoding")


def fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def sample_row(d, s):
    cons = dict(fasta(d / f"{s}_pfam_pileup" / "consensus.fna"))
    msa = Counter(line.split("\t")[0] for line in open(d / f"{s}_pfam_molpile.msa.tsv"))
    main, haps, fam, cls, oor_bp = {}, Counter(), set(), Counter(), 0
    with open(d / f"{s}_pfam_asm" / "haplotypes.tsv") as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            c = r["class"]
            if r["family"] == "True":
                fam.add(r["protein"])
            if c == "main":
                main[r["protein"]] = r["sequence"]
            elif c == "haplotype":
                haps[r["protein"]] += 1
            else:
                cls[c] += 1
                oor_bp += len(r["sequence"]) * (c == "out_of_reference")
    msa_multi = {t for t, n in msa.items() if n > 1}
    asm_multi = set(haps)
    whole = sum(len(m) >= 0.9 * len(cons.get(t, "")) for t, m in main.items() if t in cons)
    same = sum(cons[t] in m or m in cons[t] for t, m in main.items() if t in cons)
    return {
        "sample": s, "targets": len(cons),
        "msa_multi": len(msa_multi), "msa_extra": sum(n - 1 for n in msa.values()),
        "asm_main": len(main), "asm_whole": whole, "asm_same": same,
        "asm_multi": len(asm_multi), "asm_extra": sum(haps.values()),
        "both_multi": len(msa_multi & asm_multi), "asm_family": len(fam),
        **{f"asm_{c}": cls[c] for c in CLASSES}, "oor_bp": oor_bp,
    }  # fmt: skip


def main():
    d, rows = Path(sys.argv[1]), []
    for s in sys.argv[2:]:
        p = d / s / "function-summary" / "pfam"
        if (p / f"{s}_pfam_asm" / "haplotypes.tsv").exists():
            rows.append(sample_row(p, s))
        else:
            print(f"{s}: no {s}_pfam_asm/haplotypes.tsv", file=sys.stderr)
    if rows:
        print("\t".join(rows[0]))
        for r in rows:
            print("\t".join(map(str, r.values())))


if __name__ == "__main__":
    main()
