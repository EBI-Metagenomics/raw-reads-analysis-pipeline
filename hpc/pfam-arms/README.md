# Pfam arms: V5 of the ORF filter and nail plan

Runs the pipeline on `samplesheet.csv` once per arm: `current` (`hmmsearch` on all ORFs), `filter`, `nail` and `both`. Parameters other than these options stay at the pipeline's defaults, except that taxonomic profiling is skipped and Pfam subsampling is off (`--hmmsearch_subsampling -1`), so every merged read is searched.

```bash
cd hpc/pfam-arms && PFAM_CHUNKS='/path/to/pfam/chunks/*/Pfam-A.hmm' sbatch run.sh
```

The nail arms search one whole `Pfam-A.hmm`, not the site's chunks, so `run.sh` needs to know where
to get one. Set `PFAM_HMM` if a single file already exists, or `PFAM_CHUNKS` to the site's chunk
files and it joins them once into `pfam_unchunked/Pfam-A.hmm` beside the script; an HMM file is just
its models one after another, so that is the same database the hmmsearch arms search. `-Z` is
counted from the result rather than assumed, so the arms stay comparable. Neither variable is needed
on a re-submission once the file exists.

The first run downloads the host and phiX databases (unless `CONFIGS` is set), and the FASTQ files from ENA's FIRE (`--use_fire_download`, which needs the Nextflow secrets `FIRE_ACCESS_KEY` and `FIRE_SECRET_KEY`; the samplesheet's paths have no scheme, so they are not read without it). B11 measured, at the 2 M cap over eleven samples, 550 core-hours for `current`, 358 for `filter`, 27 for `nail` and 17 for `both`. Subsampling is off now and the eleven libraries hold about twenty times those reads, so scale accordingly: `current` alone is of the order of 10,000 core-hours. The arms run seeded-first for that reason, kfpfam ahead of nail — read the cheap arms' real numbers before committing to the hmmsearch pair at full depth.

## Chunking and resources

`site.config` sizes the search steps from B11's traces, where a task searched a 2 M-read sample's
whole ORF set against one Pfam chunk. Those numbers are a floor now: subsampling is off, so a
library holds about twenty times the reads.

The seeded engines search one whole HMM file, so they have no database chunking to spread a sample
over. `pfam_seeded_chunk_reads` (4 M) splits the reads instead, before translation, so translation,
seeding and HMMER are each one task per 4 M reads rather than one per sample: about ten tasks per
library here. Set it to 0 to go back to one task per sample. The hmmsearch arms are untouched —
they keep chunking ORFs by size, since they already spread over the database's chunks.

| step | tasks per sample | median | worst | cores used |
|---|---|---|---|---|
| `HMMER_HMMSEARCH` | 20 | 65 min | 144 min | 2.25 of 4 |
| `NAIL_SEED` | 20 | 1.5 min | 3.9 min | 3.7 of 16 |
| `HMMER_PAIRS` | 20 | 36 s | 1.3 min | 2.1 of 8 |

So the two engines wanted opposite changes. `hmmsearch` tasks were long and used barely two cores,
and the reads were never split, since the default `hmmsearch_chunksize` of 1 GB exceeds a sample's
ORFs: `params.hmmsearch_chunksize = 256.MB` makes four read chunks of about a quarter the length
each, and `cpus = 2` stops the other two sitting idle. nail's tasks were slivers, each paying to
rebuild its MMseqs2 query database over the whole ORF set, so the nail arms now search an unchunked
Pfam and run one `NAIL_SEED` and one `HMMER_PAIRS` per sample.

Memory for the unchunked `NAIL_SEED` is the one figure B11 cannot give: 16.6 GB was its peak against
a twentieth of Pfam, and the database side is what grows, so `site.config` asks for 48 GB and
escalates on retry. Check `results/cost.tsv` afterwards and bring it down to what the run used. There
is no `disk` request: nail's `--tmp-dir` is the task's work directory on `/hps/nobackup`, so asking
Slurm for node-local space only stops the job being scheduled.

## The standard run: kfpfam top and the MGnify lookup

kfpfam's top mode is the standard for reads, and its alignments go straight to the MGnify lookup
(`--pfam_lookup`). It searches the Pfam the lookup bundle was built from, Pfam 38.1, so the reads'
alignments and the bundle agree; the other arms keep the site's Pfam. Once per bundle, from this directory:

```bash
mkdir -p lookup kfpfam
cp <kfp runs>/kfp-ablations/images/kfp-lookup.tar lookup/
BUNDLE=<kfp runs>/kfp-ablations/lookup-index/results/bundle sbatch lookup_setup.sh
cp <kfp runs>/kfp-ablations/images/kfpfam-filter.tar kfpfam/
KFPFAM=<kfpfam, prep-any-hmm> KFP=<kmer-functional-profiler, pfam-anchor> sbatch kfpfam_setup.sh
CONFIGS=<pipelines-nextflow-configs checkout> RUN_ARMS=kfpfam_top sbatch run.sh
```

`lookup_setup.sh` names each image by its tar's checksum and links `lookup/kfp-lookup.sif` to the latest, so after a new
`kfp-lookup.tar` (copy it over the old one and run `lookup_setup.sh` again) a resubmitted `run.sh` runs `PFAM_LOOKUP` again
instead of reusing the old calls; `LOOKUP_SIF=<image>` picks another. `kfpfam_setup.sh` builds top from `lookup/bundle/hmm/Pfam-A.hmm` (or `PFAM_HMM`) into `kfpfam/`, with a copy
of that file, which the arm searches. A prep of another file (39.0's, for the old A and B arms) is moved
to `kfpfam/stale.<date>/`. Top's settings are the pipeline's kfpfam defaults: seeds of shape 10110001 at
theta 9, bar 15, gate 14.5, HMMER at 21.25 or the model's gapped bar (`prep/gapped.txt`, which
`KFPFAM_HMMER` uses when it is there), band 15 at any diagonal. The arm publishes
`results/kfpfam_top/<sample>/function-summary/pfam/`: `*_pfam_alignments.parquet` and
`*_pfam_lookup.{reads.parquet,ko.tsv,summary.json}`. `CONFIGS` adds Codon's config for this pipeline under `site.config`, so the host, phiX, Rfam and SILVA
databases are its local copies rather than downloads; the work directory stays `work/` here. Only the nail arms
need `pfam_unchunked/Pfam-A.hmm` (or `PFAM_CHUNKS`). `RUN_ARMS` names the arms to run (all if unset); the
comparison at the end needs `current`, and is skipped without it. Against `current`, kfpfam_top is a
different Pfam release (38.1 against the site's), so read its `compare.tsv` rows with that in mind.

### kap map: every read against the lookup's proteins

`MAP_RELEASE=<MGnify release dir> RUN_ARMS=kfpfam_top sbatch run.sh` adds the mapping step (`--pfam_map`) to the standard run.
It needs a lookup image from kmer-functional-profiler 2026-12-03 or later (`bundle.py reference`, and the lookup's groups of
proteins no read tells apart), so copy a new `kfp-lookup.tar` and run `lookup_setup.sh` first; the lookup then runs again.

- `PFAM_MAP_REF`: one task for the run. It reads the release's `mgy_protein_sequences.parquet` once (about 1 TB) for every sample's
  reference: the lookup's candidates and all the members of their groups. It publishes
  `<sample>/function-summary/pfam/<sample>_pfam_map.ref.{faa,json}`.
- `PFAM_MAP`: DIAMOND `blastx --sensitive -F 15 --top 10`, each mate of the clean (QC'd, decontaminated, unmerged) reads against
  the sample's reference, in chunks of `--pfam_map_chunk_reads` (10 M pairs; `PFAM_MAP_SPLIT`, seqkit `split2`) after whole samples
  ran out of 32 GB, joined again per mate by `PFAM_MAP_MERGE`. It publishes `<sample>_pfam_map.r{1,2}.tsv.gz` in `kfp-pileup call`'s columns (`qseqid sseqid bitscore
  qstart qend sstart send qframe btop`), then `pident length`.
- `PFAM_MAP_GATHER`: kfp's `bundle.py gather`, an EM over the sample's every clean map line, P(protein | mate) ~ pi ×
  2^(0.25 × bits) for 400 iterations, each mate to one protein. From kfp 2026-12-10 a pair whose mates have lines on a
  protein in common is one unit over those proteins (bits summed), and both mates get its call: on ERR2984773 at full
  depth that was 82.5% right against 81.8% mate by mate (kfp `kfp-ablations/pileup-slice`); `.summary.json` gives the
  units and pair units. It publishes `<sample>_pfam_gather.proteins.tsv` (protein,
  mates: the EM's expected mates, calls: mates called to it), `.calls.parquet` (read, mate, protein, share, gap) and `.summary.json`.
  On the Zymo mocks' genome-expected bench (kfp `zymo_expect.py`, 2026-12-09) it was 73–96% right against 64–96% for the
  lookup's counts within 4 bits. It needs a lookup image from kfp 2026-12-09 or later: build one and pass it as
  `GATHER_SIF=<path>.sif`, which runs only the gather again under `-resume` (a new `lookup/kfp-lookup.sif` would run the
  lookup again too). About 64 bytes a map line at the peak (SRR12324253's 1.7 G lines: about 110 GB).
- `PFAM_PILEUP` (`PILEUP_SIF=<path>.sif`, the image of kfp's `crates/py/Dockerfile.pileup`): `kfp-pileup call` on every
  map line, not the gather's one protein a pair, so a read near-tied between proteins stays ambiguous until its
  alignments decide it. Its reference is the sample's map reference (`bin/pfam_pileup_ref.py`): proteins with at least
  `--pfam_pileup_min_mates` (20) expected mates in the gather are targets, every other one a neighbour, which takes the
  reads that fit it best out of the pileups. It publishes `<sample>_pfam_pileup/` (call's `units.tsv`, `variants.tsv`,
  `sources.tsv`, `haplotypes.tsv`, `consensus.*`) and `<sample>_pfam_pileup.{ref,counts,stats}.json`. Untested at kap
  map's depth: call holds its alignment table in memory, and kap map writes many lines a read.
- `PFAM_MOLPILE`: the pairs call recruited, mapped by minimap2 (`-ax sr`, as pairs, secondaries kept) to the consensus
  CDSs, then kfp's `molpile --polish --link`: molecules from duplicates, an error model fitted on the sample, P(real) per
  SNV, and another gene's molecules kept apart as a haplotype. It publishes
  `<sample>_pfam_molpile.{snv,cov,msa,link,model}.tsv` and `.json`. On the Zymo mocks' own proteins (kfp
  `kfp-ablations/molpile-zymo`, 2026-12-11) false calls on one-strain genes were 2-13 per 100 kb with every gene a
  mapping target, against 13-37 with a 200-gene sample.
- Samples run before 2026-12-08 may have their mates swapped (decontamination joined them in the order its tasks finished):
  the seven in `results/kfpfam_top` were swapped back by hand. The gather pairs mates by read name, whichever file holds
  which, so it is not affected.
- Cost, measured on the first 2 M pairs of these libraries: 0.5–5.8 CPU-h a million pairs, 12.5–16.6 GB at 16 threads. So the
  Zymo libraries need about 5–50 CPU-h each, and the biomes up to a few hundred.

`PFAM_LOOKUP` stops at the first family of another version than the bundle's. To profile alignments that
exist already without searching again, use kmer-functional-profiler's `hpc/kfp-ablations/lookup-profile`.

## Samples

`samplesheet.csv` and `runs.tsv` are the response's own reads, copied from
`nar-review-response/hpc/B11_pfam_arms`, so the Zymo runs have ground truth and the biome runs are
comparable with B2. Six Zymo standards cover the mock communities, five natural metagenomes the
biomes, and two further runs sit at 250 nt for the read-length question; the `long` pair is run
separately, through `samplesheet_long.csv` there.

| Run | Set | Label | Reads | Read length |
|---|---|---|---|---|
| ERR2984773 | zymo | D6300 even (cells) | 8.8 M | 151 |
| SRR12324253 | zymo | D6300 even (cells) | 51.5 M | 150 |
| SRR12829160 | zymo | D6305/D6306 even (DNA) | 40.7 M | 151 |
| ERR2935805 | zymo | D6310 log (cells) | 47.8 M | 101 |
| SRR23926920 | zymo | D6331 gut | 37.7 M | 150 |
| SRR32629731 | zymo | D6331 gut | 10.7 M | 99 |
| ERR6785304 | biome | bird gut | 73.5 M | 72 |
| ERR4334731 | biome | freshwater | 62.9 M | 145 |
| ERR5006025 | biome | human gut | 42.6 M | 112 |
| SRR12479991 | biome | marine | 23.5 M | 151 |
| ERR5866877 | biome | soil | 40.2 M | 75 |
| DRR160704 | long | soil | 9.9 M | 250 |
| DRR092732 | long | deep sea | 6.6 M | 251 |

Read length matters here because the ORF filter's coding score sums over an ORF, so a threshold set
on 150 nt reads need not hold at 72 or 250. `compare.tsv` is where to look for that.

## What to look at

- `results/compare.tsv`: whether `of_those_below_0.8` and `worst` hold up across samples, and whether they get worse with read length, because coding scores add up over an ORF.
- `results/cost.tsv`: core-hours and peak memory per step, to set `conf/modules.config`'s resources for `NAIL_SEED` and `HMMER_PAIRS`.
- `results/<arm>/<sample>/function-summary/pfam/*_pfam_orf_filter.stats.json`: share of residues kept, and whether a sample fell back to all ORFs.

## Weefams

Two more arms profile the reads with mgnifams-explore's weefams instead of Pfam, once `weefams/` exists:
`kfpfam_top_weefams` (kfpfam's top mode, as on reads) and `current_weefams` (`hmmsearch` on every ORF, its truth).

```bash
WEEFAMS=<runs>/weefams/full/results/wcollect/weefams.hmm KFP=<kmer-functional-profiler checkout> sbatch weefams_setup.sh
```

It needs `kfpfam/kfpfam-filter.sif` from `kfpfam_setup.sh`, of kfpfam 75e543d or later. It writes `weefams/weefams.hmm` with
an `ACC` line for each weefam (its name: the pipeline counts reads by accession, and weefams have none), the prep with
top's gapped bars, and `weefams/index/top.tidx`, built as hm-annotate's PREP builds top. `weefams.config` points the
Pfam step at them; the MGnify lookup is off, as its bundle is of Pfam. `results/compare_weefams.tsv` compares the two arms.
`current_weefams` costs what the library's columns cost against Pfam's, so check the number of weefams before it runs.

## HELMi pilot

`samplesheet_helmi.csv` holds 165 runs of HELMi (ENA PRJEB70237, Finnish infants and their parents, DNBSEQ-T7):
30 families, 10 per delivery mode (vaginal, vaginal with intrapartum antibiotics, C-section), half girls and half boys.
Each family has the infant at 3, 6, 12 and 24 months, the mother (in pregnancy) and, for 15 of them, the partner.
`helmi_samples.tsv` is the run's metadata: family, role, timepoint, age in weeks, infant sex, delivery mode, reads and
MD5s, from ENA and BioSamples. Breastfeeding is not public: it is with the HELMi team, on request.

    SHEET=samplesheet_helmi.csv RESULTS=results_helmi PILEUP_SIF=<kfp-pileup.sif> MAP_RELEASE=<MGnify release dir> RUN_ARMS=kfpfam_top sbatch run.sh

The runs are deep: a median of 88 M read pairs, against 51.5 M for SRR12324253, the deepest benchmark run, whose gather
peaked at about 110 GB. Nine runs are over 150 M pairs. Measure one family before the rest.
