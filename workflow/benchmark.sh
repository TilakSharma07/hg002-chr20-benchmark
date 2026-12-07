#!/usr/bin/env bash
# Benchmark the calls against the GIAB v4.2.1 truth set with RTG vcfeval.
# vcfeval, not a naive position match: it compares haplotypes, so a variant written
# as one representation in the truth set and a different but equivalent one in the
# query is counted as a match. Naive matching under-counts indels badly.
set -euo pipefail

REF=${REF:-ref/GRCh38.fna}
SDF=${SDF:-ref/GRCh38.sdf}
CALLS=${CALLS:-out/calls.vcf.gz}
TRUTH=${TRUTH:-data/truth_chr20.vcf.gz}
CONF=${CONF:-data/conf_chr20.bed}
OUT=${OUT:-results}

[ -d "$SDF" ] || rtg format -o "$SDF" "$REF"

for mode in snp indel; do
  rm -rf "$OUT/vcfeval_$mode"
  rtg vcfeval \
      -b "$TRUTH" -c "$CALLS" -e "$CONF" -t "$SDF" \
      -o "$OUT/vcfeval_$mode" \
      --sample ALT --squash-ploidy=false \
      --XX 2>/dev/null || true
done

rm -rf "$OUT/vcfeval_all"
rtg vcfeval -b "$TRUTH" -c "$CALLS" -e "$CONF" -t "$SDF" -o "$OUT/vcfeval_all" \
    --output-mode split --vcf-score-field QUAL
echo "done: $OUT/vcfeval_all/summary.txt"
