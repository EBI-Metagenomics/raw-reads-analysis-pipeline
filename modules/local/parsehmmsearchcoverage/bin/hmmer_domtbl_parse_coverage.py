"""Per-family read counts and HMM coverage from a domtbl of hmmsearch over seqkit-translated reads.

Each read's hits are de-overlapped greedily on the read: best full-sequence E-value first, a hit is
kept if its alignment shares no nucleotide with one already kept. Rows are hash-partitioned by read
into temporary files first, so memory scales with one partition, not with the library's depth.
"""
import argparse
import fileinput
import json
import re
import sys
import tempfile
import zlib
from collections import defaultdict
from pathlib import Path

# ponytail: fixed fan-out; a partition holds ~1/64 of the hits, raise it if a sample ever outgrows that
N_PARTITIONS = 64

# seqkit translate --out-subseqs names: begin/end are read coordinates (1-based, inclusive) that already
# include the frame's offset. On reverse frames seqkit 2.8 can put begin one base low, so those are
# anchored on end, which is always the ORF's first codon on the reverse strand.
NAME_RE = re.compile(r'(.*)_frame=(-?\d+)_begin=(\d+)_end=(\d+)')


def ali_nt_span(frame, begin, end, ali_from, ali_to):
    """Read nucleotides (1-based, inclusive) under ORF residues ali_from..ali_to."""
    if frame > 0:
        return begin + 3 * (ali_from - 1), begin + 3 * ali_to - 1
    return end - 3 * ali_to + 1, end - 3 * (ali_from - 1)


def partition(lines, tmpdir):
    """Write each hit, reduced to the fields used, to the partition its read hashes to."""
    parts = [open(tmpdir / f'{i}.tsv', 'wt') for i in range(N_PARTITIONS)]
    for line in lines:
        if line.startswith('#') or not line.strip():
            continue
        f = line.split(None, 22)
        m = NAME_RE.fullmatch(f[0])
        if not m:
            sys.exit(f'target name has no seqkit _frame=_begin=_end= suffix: {f[0]}')
        read, frame, begin, end = m[1], int(m[2]), int(m[3]), int(m[4])
        lo, hi = ali_nt_span(frame, begin, end, int(f[17]), int(f[18]))
        # read, E-value, i-Evalue, domain score, accession, qlen, hmm from/to, nt span, target
        parts[zlib.crc32(read.encode()) % N_PARTITIONS].write(
            f'{read}\t{f[6]}\t{f[12]}\t{f[13]}\t{f[4]}\t{f[5]}\t{f[15]}\t{f[16]}\t{lo}\t{hi}\t{f[0]}\n'
        )
    for p in parts:
        p.close()


def deoverlap(hits):
    """Greedy: best first, keep a hit if its nucleotide span misses every kept one."""
    # E-value ties are common (all domains of one ORF share it), so break them deterministically
    hits.sort(key=lambda h: (h[0], h[1], -h[2], h[3], h[9], h[7]))
    kept = []
    for h in hits:
        lo, hi = h[7], h[8]
        if all(hi < klo or lo > khi for _, _, _, _, _, _, _, klo, khi, _ in kept):
            kept.append(h)
    return kept


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('-i', '--input_fp', default='-', help="domtbl, '-' for STDIN (default)")
    ap.add_argument('-o', '--output_fp', default='-', help="output TSV, '-' for STDOUT (default)")
    ap.add_argument('-s', '--stats_output_fp', default='', help='output JSON of mapping stats')
    args = ap.parse_args()

    diff = {}  # accession -> coverage difference array over HMM positions 1..qlen
    read_count = defaultdict(int)
    reads_mapped = 0

    with tempfile.TemporaryDirectory(dir='.') as tmp:
        tmpdir = Path(tmp)
        with fileinput.input([] if args.input_fp == '-' else args.input_fp) as lines:
            partition(lines, tmpdir)

        for i in range(N_PARTITIONS):
            path = tmpdir / f'{i}.tsv'
            by_read = defaultdict(list)
            with open(path) as fh:
                for line in fh:
                    r, ev, iev, sc, acc, qlen, hf, ht, lo, hi, tgt = line.rstrip('\n').split('\t')
                    by_read[r].append((float(ev), float(iev), float(sc), acc, int(qlen),
                                       int(hf), int(ht), int(lo), int(hi), tgt))
            path.unlink()

            for hits in by_read.values():
                kept = deoverlap(hits)
                reads_mapped += 1
                for acc in {h[3] for h in kept}:
                    read_count[acc] += 1
                for _, _, _, acc, qlen, hf, ht, *_ in kept:
                    d = diff.get(acc)
                    if d is None:
                        d = diff[acc] = [0] * (qlen + 2)
                    d[hf] += 1
                    d[ht + 1] -= 1

    rows = []
    for acc, d in diff.items():
        qlen = len(d) - 2
        total = covered = run = 0
        for v in d[1:qlen + 1]:
            run += v
            total += run
            covered += run > 0
        rows.append((acc, read_count[acc], total / qlen, covered / qlen))
    rows.sort(key=lambda r: (-r[2], r[0]))

    out = sys.stdout if args.output_fp == '-' else open(args.output_fp, 'wt')
    out.write('# function\tread_count\tcoverage_depth\tcoverage_breadth\n')
    for acc, count, depth, breadth in rows:
        out.write(f'{acc}\t{count}\t{depth}\t{breadth}\n')
    if out is not sys.stdout:
        out.close()

    if args.stats_output_fp:
        with open(args.stats_output_fp, 'wt') as f:
            json.dump({
                'reads_mapped': reads_mapped,
                'hmm_count': len(read_count),
                'read_hit_count': sum(read_count.values()),
            }, f)


if __name__ == '__main__':
    main()
