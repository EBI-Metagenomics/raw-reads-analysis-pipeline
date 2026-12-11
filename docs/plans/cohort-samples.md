# Samples for the extended pipeline: benchmark rerun, then an infant gut cohort

Checked 2026-12-11 against ENA, BioSamples and the papers. Run counts are from the ENA portal API.

## 1. Benchmark rerun (the 11 samples)

`hpc/pfam-arms/samplesheet.csv`: six Zymo standards (ERR2984773, SRR12324253, SRR12829160, ERR2935805, SRR23926920,
SRR32629731) and five biomes (ERR6785304, ERR4334731, ERR5006025, SRR12479991, ERR5866877). `runs.tsv` also lists the
two long-read-length runs (DRR160704, DRR092732), which are not in the sample sheet.

- Run with `MAP_RELEASE` and `PILEUP_SIF` set. Run ERR2984773 (8.8 M reads) first, on its own: kfp-pileup call holds its
  alignment table in memory, and that has not been measured at kap map's depth. Then run SRR12324253, the largest Zymo
  run (51.5 M reads, 1.7 G map lines), to get the peak.
- On the Zymo runs, the truth is the strains' genomes: compare the consensus and SNV calls with them, as
  `kfp-ablations/molpile-zymo` does.

## 2. Infant gut cohorts

| Cohort | ENA | Runs | Depth | Metadata in the archive | Feeding data |
|---|---|---|---|---|---|
| HELMi (Finland) | PRJEB70237 | 2,664 (DNBSEQ-T7) | about 92 M reads a run | age, sex, subject, delivery mode with intrapartum antibiotics | restricted: request from the HELMi team |
| CHAIN (6 LMICs, ill children) | ERP187936 | 1,853 (NovaSeq, HiSeq 4000) | about 28 M | none: sample titles are IDs | restricted: KEMRI-Wellcome data governance committee (Data Governance Committee, DGC) request, 4-6 weeks |
| DIABIMMUNE three-country | PRJNA290380 | 785 | about 10 M | — | open: subject RData on the DIABIMMUNE site (breastfeeding, diet, delivery mode, antibiotics) |
| Baby Biome (UK, Shao 2019) | PRJEB32631 | 2,276 | about 13 M | — | delivery mode, age, antibiotics in the paper's supplement; feeding partly |
| Bäckhed 2015 (Sweden) | PRJEB6456 | 400 | about 20 M | — | the paper's supplement: delivery mode; feeding at 4 and 12 months |

### HELMi (PRJEB70237)

- **Samples:**
  - 2,236 infant samples from 657 infants, at 13, 26, 52 and 104 weeks (537, 600, 624 and 475 samples). 475 infants have
    all four timepoints.
  - 305 mother samples and 123 partner samples.
- **Public metadata:**
  - The BioSamples records give host age in weeks, sex, subject ID and collection date.
  - The `miscellaneous parameter` field gives delivery mode. In a sample of 112 infant records: 73 vaginal, 20 vaginal with
    intrapartum antibiotics, 19 C-section.
  - So the age signal, and the delivery-mode signal, need no request.
- **Breastfeeding:** not in the archive. The cohort profile says questionnaire and registry data cannot be shared openly,
  for privacy. They are available on request from the HELMi investigators (University of Helsinki). Ask early: this is
  the step that takes time.
- **Depth:** about 92 M reads a run is deeper than any benchmark sample (the deepest is 73 M). Map lines and the gather's
  memory (about 64 bytes a line) grow with depth, so check the first HELMi runs' peaks before submitting many.
- **Use:** the mother–infant pairs and the four timepoints per infant give ground truth for comparing SNVs and haplotypes:
  - an infant's samples over time should share strains more than unrelated infants' samples do;
  - mother–infant pairs should share more than unrelated mother–infant pairs, especially for vaginal births;
  - a method that does not show this is not working.

### CHAIN (ERP187936)

- **Study:** Espinosa et al., Nat Commun 2026 (doi 10.1038/s41467-026-69754-w). The discovery cohort is 1,008
  acutely ill children aged 1-23 months (median 10.6) at nine sites. 757 of them have metagenomes, from admission
  and discharge stool. 265 community children are the baseline. The data were made public on 2026-01-28.
- **Metadata:** none on ENA. Clinical data and sample metadata are in Harvard Dataverse (doi 10.7910/DVN/X6FAGX), with
  controlled access. To apply, email the request form to dgc@kemri-wellcome.org; it takes 4-6 weeks.
- **Signals:** mortality (35% died), wasting (weight-for-length z-scores), site, antibiotics, and admission against
  discharge.
- **Limits:** the children are sick, mostly malnourished, and many have had antibiotics. Breastfeeding is probably among
  the clinical variables, but it is confounded by age and illness. Without the request, the samples are of no use for
  biology.

### Fully open alternatives

- **DIABIMMUNE three-country (PRJNA290380):** monthly samples from birth to 3 years in Finland, Estonia and Russian
  Karelia, with breastfeeding open. This is the only cohort here where age and breastfeeding can both be tested now. Its
  drawback is shallow runs, about 10 M reads, so expect few proteins above `pfam_pileup_min_mates`.
- **Baby Biome (PRJEB32631)** and **Bäckhed (PRJEB6456):** both show a strong delivery-mode signal. Bäckhed includes
  mothers and has feeding status at 12 months.
- For a wider search, the OlmLab infant gut catalog (github.com/OlmLab/infant-gut-catalog) lists about 390 public infant
  shotgun studies with curated per-sample age.

## 3. Suggested order

1. Benchmark rerun: ERR2984773 alone, then SRR12324253, then the rest.
2. Ask the HELMi team for breastfeeding data now. If CHAIN is wanted, send the DGC request too.
3. HELMi pilot on open metadata (`hpc/pfam-arms/samplesheet_helmi.csv`, 165 runs: 30 families × 4 infant timepoints,
   mothers, and the 15 partners there are). Pick infants with
   all four timepoints and a mother sample, balanced by delivery mode. This tests:
   - age, which should be strong (the Bifidobacterium-dominated stage, then the adult-like stage by 2 years);
   - delivery mode;
   - mother–infant strain sharing.
4. If the breastfeeding request is slow, run DIABIMMUNE (about 100 runs, the Finnish and Russian infants in their first
   year) to test the breastfeeding signal on open data.

## 4. Comparative questions to settle before the cohort runs

- **Shared coordinates:** each sample's pileup makes its own consensus. Comparing SNVs across samples needs one reference
  per protein, for example one pass that picks targets over the whole cohort (union of proteins above `min_mates` in any
  sample). Without it, an SNV in one sample is against that sample's own consensus, not a shared one.
- **Absent and undetected look alike:** a protein below `min_mates` in one sample has no pileup there. Record per-sample
  coverage, so that a missing haplotype counts as missing data.
- **Haplotypes as strains:** link's haplotypes are per sample. Comparing them across samples needs matching, for example
  by sequence identity over shared covered columns. The covered-columns issue found with the Zymo link haplotypes applies
  here too.
