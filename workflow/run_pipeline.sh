#!/usr/bin/env bash
# HG002 chr20 germline variant calling, benchmarked against GIAB v4.2.1.
# Every step below is the step that was actually run to produce results/.
set -euo pipefail

REF=${REF:-ref/GRCh38.fna}
READS1=${READS1:-data/chr20_30x_R1.fastq.gz}
READS2=${READS2:-data/chr20_30x_R2.fastq.gz}
OUT=${OUT:-out}
THREADS=${THREADS:-12}
SAMPLE=${SAMPLE:-HG002}

mkdir -p "$OUT"

# 1. Align. bwa-mem, not bwa-mem2: indexing GRCh38 with bwa-mem2 needs ~70 GB RAM
#    and this was built on a 15 GB machine. bwa-mem is the clinical standard anyway.
bwa mem -t "$THREADS" -R "@RG\tID:1\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:2x250" \
    "$REF" "$READS1" "$READS2" \
  | samtools sort -@ 4 -m 1G -o "$OUT/aligned.bam" -
samtools index -@ 4 "$OUT/aligned.bam"

# 2. Mark duplicates.
gatk MarkDuplicates \
    -I "$OUT/aligned.bam" -O "$OUT/markdup.bam" -M "$OUT/markdup_metrics.txt" \
    --CREATE_INDEX true --QUIET true

# 3. Base quality score recalibration.
#    Known sites: dbSNP only. The GATK resource bundle (Mills indels, 1000G indels)
#    is served from hosts this build could not reach, so the indel known-sites are
#    absent. Stated here rather than silently omitted; it makes BQSR slightly less
#    accurate around true indels.
gatk BaseRecalibrator \
    -I "$OUT/markdup.bam" -R "$REF" --known-sites "$DBSNP" \
    -L chr20 -O "$OUT/recal.table" --QUIET true
gatk ApplyBQSR \
    -I "$OUT/markdup.bam" -R "$REF" --bqsr-recal-file "$OUT/recal.table" \
    -L chr20 -O "$OUT/recal.bam" --QUIET true

# 4. Call variants on chr20.
gatk HaplotypeCaller \
    -I "$OUT/recal.bam" -R "$REF" -L chr20 \
    -O "$OUT/raw.vcf.gz" --QUIET true

# 5. Hard filters. No VQSR: VQSR needs a genome-wide truth/training set and a
#    single chromosome does not give it enough variants to train on. GATK's own
#    documentation recommends hard filtering in exactly this situation.
gatk SelectVariants -V "$OUT/raw.vcf.gz" -select-type SNP -O "$OUT/snp.vcf.gz" --QUIET true
gatk SelectVariants -V "$OUT/raw.vcf.gz" -select-type INDEL -O "$OUT/indel.vcf.gz" --QUIET true

gatk VariantFiltration -V "$OUT/snp.vcf.gz" -O "$OUT/snp.filt.vcf.gz" --QUIET true \
    -filter "QD < 2.0"  --filter-name QD2 \
    -filter "QUAL < 30.0" --filter-name QUAL30 \
    -filter "SOR > 3.0" --filter-name SOR3 \
    -filter "FS > 60.0" --filter-name FS60 \
    -filter "MQ < 40.0" --filter-name MQ40 \
    -filter "MQRankSum < -12.5" --filter-name MQRankSum-12.5 \
    -filter "ReadPosRankSum < -8.0" --filter-name ReadPosRankSum-8

gatk VariantFiltration -V "$OUT/indel.vcf.gz" -O "$OUT/indel.filt.vcf.gz" --QUIET true \
    -filter "QD < 2.0" --filter-name QD2 \
    -filter "QUAL < 30.0" --filter-name QUAL30 \
    -filter "FS > 200.0" --filter-name FS200 \
    -filter "ReadPosRankSum < -20.0" --filter-name ReadPosRankSum-20

gatk MergeVcfs -I "$OUT/snp.filt.vcf.gz" -I "$OUT/indel.filt.vcf.gz" \
    -O "$OUT/calls.vcf.gz" --QUIET true

echo "done: $OUT/calls.vcf.gz"
