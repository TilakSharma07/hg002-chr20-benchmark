# HG002 chr20 germline variant calling, benchmarked against GIAB

A short-read germline variant-calling pipeline run end to end on real data, and then
**measured** against a truth set rather than declared to work.

Input is raw reads. Output is precision, recall and F1 against the Genome in a Bottle
v4.2.1 benchmark for HG002, reported separately for SNVs and indels, with a depth
titration showing where calling falls apart.

## Headline result

HG002, chr20, NIST 2x250 bp Illumina reads downsampled to ~30x, scored inside the
GIAB high-confidence regions (56,916,239 bp, 88% of chr20).

| Type  | TP     | FP  | FN    | Precision | Recall | F1     |
|-------|--------|-----|-------|-----------|--------|--------|
| SNV   | 70,332 | 446 | 1,001 | 0.9937    | 0.9860 | **0.9898** |
| Indel | 10,234 | 370 | 1,022 | 0.9651    | 0.9092 | **0.9363** |
| All   | 80,566 | 816 | 2,023 | 0.9900    | 0.9755 | 0.9827 |

Indel F1 is 0.054 below SNV F1. That gap is the honest part of this table. A benchmark
that reports one combined number hides the half of the problem that is actually hard,
so this repository refuses to: `tests/test_pipeline.py` fails if the summary stops
reporting the two separately, and fails if indel F1 ever comes out *above* SNV F1,
because that would mean the comparison is misconfigured rather than that indels became
easy.

## Why these inputs

- **Reads.** HG002 (NA24385), NIST 2x250 bp Illumina, taken from the GIAB
  novoalign BAM by *remote indexed access* - only chr20 is downloaded, never the whole
  genome - and downsampled to ~30x, which is the depth clinical WGS is actually run at.
  7,864,665 reads. 99.93% mapped, 99.40% properly paired.
- **Truth.** GIAB v4.2.1 benchmark VCF, subset to chr20: 85,951 variants.
- **Confident regions.** GIAB `noinconsistent` BED, chr20: 10,192 intervals,
  56,916,239 bp. Everything outside these intervals is excluded from scoring, because
  outside them the truth set does not claim to be right.
- **BQSR known sites.** dbSNP build 156, chr20 only, 25,938,984 variants, pulled by
  remote tabix and renamed from `NC_000020.11` to `chr20` to match the reference.

## Two decisions that change the numbers, stated rather than buried

**1. The alignment reference is chr20 only, not the whole genome.**

`bwa-mem2` needs roughly 70 GB of RAM to index GRCh38 and this was built on a 15 GB
machine, so `bwa mem` was used instead - which is the clinical standard anyway. Indexing
the full 3.1 Gbp reference with `bwa index` did not finish inside the time available, so
alignment was done against chr20 alone.

This is defensible here because the reads were *selected* as chr20 alignments from a
whole-genome novoalign BAM, so chr20 is where they come from. The real cost is that a
read whose true origin is a chr20 paralog elsewhere in the genome cannot be rescued to
that locus and will be forced onto chr20, which can manufacture false positives in
paralogous sequence. GIAB's high-confidence regions exclude most segmental duplication,
which bounds the damage, but it does not remove it. Treat the precision figures as
slightly optimistic in repetitive sequence.

`workflow/fetch_data.sh` builds the full-genome index; run it that way if you have the
time and disk, and the numbers should move a little.

**2. BQSR known-sites are dbSNP, never the GIAB truth set.**

Using the benchmark VCF as known sites would train base recalibration on exactly the
variants the benchmark then scores. That is circular, and it is the kind of leak that is
easy to introduce by accident because the file is already sitting in the directory.
`test_known_sites_do_not_leak_the_truth_set` asserts the known-sites header says dbSNP
and does not mention GIAB.

The GATK resource bundle (Mills gold-standard indels, 1000G phase 1 indels) is served
from hosts this build could not reach, so indel known-sites are absent from BQSR. That
makes recalibration slightly less accurate around true indels and is one plausible
contributor to the indel recall above.

## Pipeline

```
reads  ->  bwa mem                      (12 min, 12 threads)
       ->  samtools sort
       ->  GATK MarkDuplicates          (1 min)
       ->  GATK BaseRecalibrator        (9 min, dbSNP known-sites)
       ->  GATK ApplyBQSR
       ->  GATK HaplotypeCaller         (15 min, chr20)
       ->  GATK VariantFiltration       SNVs and indels filtered separately
       ->  RTG vcfeval vs GIAB
```

Hard filters, not VQSR: VQSR trains on a genome-wide truth and training set, and a single
chromosome does not provide enough variants to train on. GATK's own guidance is to hard
filter in exactly this situation. SNV and indel thresholds differ (`FS > 60` vs
`FS > 200`, `ReadPosRankSum < -8` vs `< -20`) because applying one set to both is wrong.

Comparison is done with **RTG vcfeval**, which compares haplotypes rather than matching
positions. A naive position match counts an indel written as `AAT->A` at one coordinate
and `ATT->A` at the next as two errors when they are the same variant, and so
systematically under-reports indel performance.

## Depth titration

The same pipeline, with the recalibrated BAM downsampled before calling. Mean depth is
measured from the downsampled BAM, not assumed from the target fraction.

| Depth | Measured | SNV precision | SNV recall | SNV F1 | Indel precision | Indel recall | Indel F1 |
|-------|----------|---------------|------------|--------|-----------------|--------------|----------|
| 30x   | 30.50x   | 0.9937 | 0.9860 | 0.9898 | 0.9651 | 0.9092 | 0.9363 |
| 20x   | 19.34x   | 0.9894 | 0.9704 | 0.9798 | 0.9415 | 0.8520 | 0.8945 |
| 10x   |  9.67x   | 0.9677 | 0.8672 | 0.9147 | 0.8696 | 0.6920 | 0.7707 |
| 5x    |  4.84x   | 0.8940 | 0.6005 | 0.7184 | 0.8001 | 0.4463 | 0.5729 |

![Depth titration](results/depth_titration.png)

Two things are worth reading off this.

**Indels fall apart faster.** From 30x to 5x, SNV F1 drops by 0.272 and indel F1 by
0.363. Indels are already the weaker call at full depth and lose more of what they had.

**Recall collapses long before precision does.** At 5x, SNV precision is still 0.894
while SNV recall has fallen to 0.601 - four in ten true variants are simply absent. A
pipeline judged only on the precision of what it reports would look acceptable at a
depth where it is missing almost half the answer. This is the practical argument for
not accepting low-coverage samples in a clinical workflow: the errors are not wrong
calls, they are silence.

Between 30x and 20x the loss is small (SNV F1 0.9898 -> 0.9798). Below 20x it is not.

## Reproducing

```bash
conda env create -f environment.yml && conda activate varcall
bash workflow/fetch_data.sh      # reference, reads, truth set, dbSNP
bash workflow/run_pipeline.sh    # alignment through filtered calls
bash workflow/benchmark.sh       # vcfeval against GIAB
pytest tests/ -v
```

`fetch_data.sh` downloads about 5 GB and `bwa index` on the full reference needs roughly
an hour and 5.5 GB of disk.

## Tests

12 tests, run on Python 3.10 through 3.13 in CI. They check the things that quietly
produce a wrong benchmark rather than an error message:

- the truth VCF really is chr20 only, so the denominator is not inflated
- the confident-region BED is chr20 and has no empty or reversed intervals
- BQSR known-sites are dbSNP and not the benchmark answer
- dbSNP contigs were renamed, so GATK does not silently match nothing
- SNVs and indels are filtered with different thresholds
- the benchmark is haplotype-aware and restricted to confident regions
- every F1, precision and recall in the summary table follows from the TP/FP/FN in its
  own row, to within 5e-4
- indel F1 is not above SNV F1

## Layout

```
workflow/fetch_data.sh      download reference, reads, truth set, known sites
workflow/run_pipeline.sh    bwa mem -> MarkDuplicates -> BQSR -> HaplotypeCaller -> filters
workflow/benchmark.sh       RTG vcfeval against GIAB
results/benchmark_summary.tsv
results/depth_titration.tsv
tests/test_pipeline.py
environment.yml
```

## Data sources

- GIAB HG002 reads and v4.2.1 benchmark: NIST / Genome in a Bottle Consortium,
  `ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab`
- GRCh38 no-alt analysis set: NCBI, `GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`
  (md5 `a08035b6a6e31780e96a34008ff21bd6`)
- dbSNP: NCBI, `GCF_000001405.40.gz`

Tools: bwa 0.7.19, samtools 1.25, GATK (Picard 3.4.0, HTSJDK 4.2.0), RTG Tools 3.13.

## Author

Tilak Sharma - https://github.com/TilakSharma07 - ORCID 0009-0002-8764-904X
