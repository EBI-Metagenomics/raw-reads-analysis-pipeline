#!/usr/bin/env bash
# PFAM_LOOKUP in two parts and PFAM_LOOKUP_MERGE, not their stubs, on a fixture bundle (kmer-functional-profiler's lookup-index test
# output), outside its image. Run from the repository root:
#   BUNDLE_PY=<kmer-functional-profiler>/workflows/pfam-anchor/lookup/bundle.py LOOKUP_BIN=<lookup> \
#       PYTHON_BIN=<directory of a python3 with polars, pyarrow and numpy> bash modules/local/pfam_lookup/tests/test_pfam_lookup.sh
set -euo pipefail
: "${BUNDLE_PY:?}" "${LOOKUP_BIN:?}" "${PYTHON_BIN:?}"
root=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cat > "$tmp/main.nf" <<NF
params.pfam_lookup_sif = ''
include { PFAM_LOOKUP } from '$root/modules/local/pfam_lookup/main'
include { PFAM_LOOKUP_MERGE } from '$root/modules/local/pfam_lookup_merge/main'
include { PFAM_MAP_REF } from '$root/modules/local/pfam_map_ref/main'
workflow {
    def fx = '$root/tests/fixtures/pfam_lookup'
    def parts = channel.of(1, 2).map { i -> tuple([id: 'test', lookup_part: i], file("\$fx/alignments.parquet"), "\${i}/2") }
    PFAM_LOOKUP(parts, file("\$fx/bundle"), 0.4, 2000, 1000, 40)
    PFAM_LOOKUP_MERGE(PFAM_LOOKUP.out.reads.map { _m, r -> r }.collect().map { r -> tuple([id: 'test'], r) }, file("\$fx/bundle"), 0.4)
    // kap map's reference, from a release made of every protein in the bundle's fixture (release.py, below)
    PFAM_MAP_REF(PFAM_LOOKUP_MERGE.out.reads.mix(PFAM_LOOKUP_MERGE.out.classes).map { _m, f -> f }.collect(), '$tmp/release', 0.4)
}
NF
cat > "$tmp/nextflow.config" <<CFG
process.publishDir = '$tmp/out'
process { withName: PFAM_LOOKUP { ext.prefix = { "\${meta.id}_pfam_lookup.part\${meta.lookup_part}" } } }
process { withName: PFAM_LOOKUP_MERGE { publishDir = [path: '$tmp/out', saveAs: { f -> f == 'versions.yml' ? null : f }] } }
process { withName: PFAM_MAP_REF { publishDir = [path: '$tmp/out', saveAs: { f -> f == 'versions.yml' ? null : f }] } }
process.cpus = 1
process.memory = 1.GB
process.ext.bundle_py = '$BUNDLE_PY'
env.LOOKUP_BIN = '$LOOKUP_BIN'
CFG
# the release: a sequence for every MGnify protein any read could be called to (each row of the fixture's alignments' bundle)
mkdir -p "$tmp/release"
"$PYTHON_BIN/python3" - "$tmp/release/mgy_protein_sequences.parquet" <<'PY'
import sys
import polars as pl
pl.DataFrame({"protein_id": range(1, 10**6), "sequence": "MKVLA"}).write_parquet(sys.argv[1])
PY
(cd "$tmp" && PATH="$PYTHON_BIN:$PATH" nextflow run main.nf -ansi-log false > nf.log) || { cat "$tmp/nf.log"; exit 1; }
grep -q '"reads_called": 18' "$tmp/out/test_pfam_lookup.summary.json"
grep -q '^K00001+K00002	6	' "$tmp/out/test_pfam_lookup.ko.tsv"
test -s "$tmp/out/test_pfam_lookup.reads.parquet"
test -s "$tmp/out/test_pfam_lookup.part1.reads.parquet" && test -s "$tmp/out/test_pfam_lookup.part2.reads.parquet"
grep -q 'format 5, Pfam 38.2' "$tmp/out/versions.yml"
# kap map's reference: the merged calls' every candidate (and its group's members), each with a sequence
"$PYTHON_BIN/python3" - "$tmp/out" <<'PY'
import json, sys
import polars as pl
out = sys.argv[1]
r = pl.read_parquet(f"{out}/test_pfam_lookup.reads.parquet")
cands = set(r.filter(pl.col("similarity") >= 0.4)["proteins"].explode().drop_nulls().str.slice(4).cast(pl.Int64))
faa = {int(l[1:]) for l in open(f"{out}/ref/test.faa") if l.startswith(">")}
assert cands and cands <= faa, (len(cands), len(faa))
j = json.load(open(f"{out}/ref/test.json"))
assert j["written"] == j["proteins"] == len(faa), j
PY
echo "PFAM_LOOKUP's and PFAM_MAP_REF's outputs are as expected"
