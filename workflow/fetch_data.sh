#!/usr/bin/env bash
# Fetch every input this benchmark needs. Nothing here is bundled in the repo:
# the reference is 3.1 GB and the GIAB truth set is 156 MB.
set -euo pipefail

mkdir -p ref data

GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
NCBI=https://ftp.ncbi.nlm.nih.gov

# 1. Reference: GRCh38 no-alt analysis set, UCSC-style contig names (chr1, chr20...).
#    The no-alt set is the right choice for short-read alignment: ALT contigs make
#    reads multi-map and drop their MAPQ unless the aligner is ALT-aware.
curl -L -o ref/GRCh38.fna.gz \
  "$NCBI/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
gunzip -c ref/GRCh38.fna.gz > ref/GRCh38.fna
samtools faidx ref/GRCh38.fna
gatk CreateSequenceDictionary -R ref/GRCh38.fna -O ref/GRCh38.dict
bwa index ref/GRCh38.fna          # ~1 hour, ~5.5 GB of index files

# 2. Reads: chr20 only, downsampled to ~30x, taken from the NIST 2x250 bp
#    novoalign BAM by remote indexed access so the whole genome is never downloaded.
BAM="$GIAB/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam"
samtools view -b -s 7.43 -@ 4 -o data/chr20_30x.bam "$BAM" chr20
samtools collate -@ 6 -u -O data/chr20_30x.bam data/tmp_collate \
  | samtools fastq -@ 4 -1 data/chr20_30x_R1.fastq.gz -2 data/chr20_30x_R2.fastq.gz \
                   -0 /dev/null -s /dev/null -n -
rm -f data/chr20_30x.bam

# 3. Truth set: GIAB v4.2.1, subset to chr20.
curl -L -o data/truth.vcf.gz     "$GIAB/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
curl -L -o data/truth.vcf.gz.tbi "$GIAB/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi"
curl -L -o data/conf.bed         "$GIAB/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
zcat data/truth.vcf.gz | awk 'BEGIN{OFS="\t"} /^#/{print; next} $1=="chr20"{print}' | bgzip -c > data/truth_chr20.vcf.gz
tabix -p vcf data/truth_chr20.vcf.gz
awk '$1=="chr20"' data/conf.bed > data/conf_chr20.bed

# 4. BQSR known sites: dbSNP, chr20 only, pulled by remote tabix.
#    dbSNP uses RefSeq accessions, so NC_000020.11 is renamed to chr20 to match
#    the reference. The GIAB truth set is deliberately NOT used here: training
#    recalibration on the variants the benchmark then scores would be circular.
tabix -h "$NCBI/snp/latest_release/VCF/GCF_000001405.40.gz" NC_000020.11 \
  | sed -e 's/^NC_000020\.11/chr20/' -e 's/##contig=<ID=NC_000020\.11/##contig=<ID=chr20/' \
  | bgzip -c > data/dbsnp_chr20.vcf.gz
tabix -p vcf data/dbsnp_chr20.vcf.gz

echo "inputs ready"
