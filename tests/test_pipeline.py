"""Tests for the HG002 chr20 variant-calling benchmark.

These are the checks that would have caught the mistakes that are easy to make here:
a truth set that silently contains other chromosomes, a confident-region BED that
does not overlap the calls, known-sites that leak the answer into recalibration,
and a summary table whose numbers do not match the file they claim to summarise.
"""
import gzip
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"


def _lines(path, limit=None):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if limit is not None and i >= limit:
                return
            yield line


# ---------------------------------------------------------------- inputs

@pytest.mark.skipif(not (DATA / "truth_chr20.vcf.gz").exists(), reason="truth not fetched")
def test_truth_is_chr20_only():
    """A truth set that still contains chr1 inflates the denominator silently."""
    seen = set()
    for line in _lines(DATA / "truth_chr20.vcf.gz"):
        if line.startswith("#"):
            continue
        seen.add(line.split("\t", 1)[0])
    assert seen == {"chr20"}, f"truth VCF contains {sorted(seen)}"


@pytest.mark.skipif(not (DATA / "conf_chr20.bed").exists(), reason="bed not fetched")
def test_confident_regions_are_chr20_and_well_formed():
    n = 0
    for line in _lines(DATA / "conf_chr20.bed"):
        chrom, start, end = line.split("\t")[:3]
        assert chrom == "chr20"
        assert int(end) > int(start), f"empty or reversed interval: {line!r}"
        n += 1
    assert n > 1000, "suspiciously few confident regions"


@pytest.mark.skipif(not (DATA / "dbsnp_chr20.vcf.gz").exists(), reason="dbsnp not fetched")
def test_known_sites_do_not_leak_the_truth_set():
    """BQSR known-sites must not be the benchmark answer.

    Using the GIAB truth VCF as known-sites would train the recalibration on the
    very variants the benchmark then scores, which is circular. This asserts the
    known-sites file is dbSNP, not the truth set.
    """
    header = "".join(_lines(DATA / "dbsnp_chr20.vcf.gz", limit=200))
    assert "dbSNP" in header or "dbsnp" in header.lower(), "known-sites is not dbSNP"
    assert "GIAB" not in header and "benchmark" not in header.lower(), \
        "known-sites appears to be the GIAB benchmark - that is leakage"


@pytest.mark.skipif(not (DATA / "dbsnp_chr20.vcf.gz").exists(), reason="dbsnp not fetched")
def test_known_sites_contigs_were_renamed():
    """dbSNP ships RefSeq accessions; GATK needs them to match the reference."""
    for line in _lines(DATA / "dbsnp_chr20.vcf.gz"):
        if line.startswith("#"):
            continue
        assert line.startswith("chr20\t"), f"contig not renamed: {line[:40]!r}"
        break


# ---------------------------------------------------------------- pipeline scripts

def test_pipeline_script_is_executable_bash():
    sh = ROOT / "workflow" / "run_pipeline.sh"
    assert sh.exists()
    text = sh.read_text()
    assert text.startswith("#!/usr/bin/env bash")
    assert "set -euo pipefail" in text, "a pipeline that ignores errors reports nonsense"


def test_pipeline_sets_a_read_group():
    """GATK refuses to run without @RG, and a missing SM breaks every downstream join."""
    text = (ROOT / "workflow" / "run_pipeline.sh").read_text()
    assert "@RG" in text and "SM:" in text and "PL:ILLUMINA" in text


def test_pipeline_filters_snps_and_indels_separately():
    """Shared hard filters are wrong: FS and ReadPosRankSum thresholds differ by type."""
    text = (ROOT / "workflow" / "run_pipeline.sh").read_text()
    assert "-select-type SNP" in text and "-select-type INDEL" in text
    assert "FS > 60.0" in text and "FS > 200.0" in text


def test_benchmark_uses_haplotype_aware_comparison():
    """Naive position matching under-counts indels; vcfeval compares haplotypes."""
    text = (ROOT / "workflow" / "benchmark.sh").read_text()
    assert "vcfeval" in text
    assert "-e " in text, "benchmark must be restricted to the confident regions"


def test_bash_syntax_is_valid():
    for name in ("run_pipeline.sh", "benchmark.sh"):
        p = ROOT / "workflow" / name
        r = subprocess.run(["bash", "-n", str(p)], capture_output=True, text=True)
        assert r.returncode == 0, f"{name}: {r.stderr}"


# ---------------------------------------------------------------- results

@pytest.mark.skipif(not (RESULTS / "benchmark_summary.tsv").exists(), reason="not run yet")
def test_summary_reports_snp_and_indel_separately():
    """Reporting one combined F1 hides that indels are the hard part."""
    text = (RESULTS / "benchmark_summary.tsv").read_text()
    assert "SNP" in text and "INDEL" in text


@pytest.mark.skipif(not (RESULTS / "benchmark_summary.tsv").exists(), reason="not run yet")
def test_summary_f1_is_consistent_with_its_own_counts():
    """The number in the table must follow from TP/FP/FN in the same row."""
    rows = [l.split("\t") for l in
            (RESULTS / "benchmark_summary.tsv").read_text().strip().split("\n")]
    head, body = rows[0], rows[1:]
    idx = {k: i for i, k in enumerate(head)}
    for r in body:
        tp, fp, fn = float(r[idx["TP"]]), float(r[idx["FP"]]), float(r[idx["FN"]])
        prec = tp / (tp + fp)
        rec = tp / (tp + fn)
        f1 = 2 * prec * rec / (prec + rec)
        assert abs(f1 - float(r[idx["F1"]])) < 5e-4, f"F1 mismatch in row {r}"
        assert abs(prec - float(r[idx["Precision"]])) < 5e-4
        assert abs(rec - float(r[idx["Recall"]])) < 5e-4


@pytest.mark.skipif(not (RESULTS / "benchmark_summary.tsv").exists(), reason="not run yet")
def test_indel_f1_is_not_better_than_snp_f1():
    """Short-read indel calling is harder than SNV calling. If this ever fails,
    the benchmark is misconfigured - most likely the truth and query were not
    normalised the same way."""
    rows = [l.split("\t") for l in
            (RESULTS / "benchmark_summary.tsv").read_text().strip().split("\n")]
    idx = {k: i for i, k in enumerate(rows[0])}
    f1 = {r[idx["Type"]]: float(r[idx["F1"]]) for r in rows[1:] if r[idx["Subset"]] == "30x"}
    if "SNP" in f1 and "INDEL" in f1:
        assert f1["INDEL"] <= f1["SNP"]
