"""Tests for HTML/SVG mutation report generation and VCF/JSON/CSV/FASTA exports."""

import csv
import io
import json

from biotool.models import FixMode
from biotool.pipeline import run_pipeline
from biotool.reports.exporters import (
    export_csv,
    export_fasta,
    export_fastq,
    export_json,
    export_vcf,
)
from biotool.reports.html_report import render_html_report


def test_html_report_contains_svg_variants_fixes_and_escaped_text() -> None:
    ref = "ATGGCTGCTAGGTTCCAGACCTGA"
    # 1-bp deletion + nonsense variant + lowercase/script-like ID to check HTML escaping
    sample = ">SAMP_<script>\nATGGTGCTAGGTTCTAGACCTGA\n"

    report = run_pipeline(
        sample_text=sample,
        reference_text=ref,
        modes=[FixMode.QC_CLEAN, FixMode.REVERT_VARIANTS, FixMode.CRISPR_DESIGN],
        cds_start=1,
    )
    html = render_html_report(report)

    assert "<!DOCTYPE html>" in html
    assert "<svg" in html
    assert "REVERTED" in html
    assert "FIX-001" in html
    assert "SAMP_&lt;script&gt;" in html
    assert "<script>alert" not in html
    assert "@media print" in html


def test_vcf_json_csv_and_fasta_exports_are_well_formed() -> None:
    ref = "ATGGCTGTGCAGTGA"
    sample = ">mut_case\nATGGCTGAGTAGTGA\n"
    report = run_pipeline(
        sample_text=sample,
        reference_text=ref,
        modes=[FixMode.REVERT_VARIANTS],
        cds_start=1,
    )

    vcf = export_vcf(report)
    assert "##fileformat=VCFv4.2" in vcf
    assert "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" in vcf
    data_lines = [line for line in vcf.splitlines() if not line.startswith("#")]
    assert len(data_lines) == 2
    assert "HGVSP=p.Val3Glu" in data_lines[0]

    parsed_json = json.loads(export_json(report))
    assert parsed_json["sample_id"] == "mut_case"
    assert len(parsed_json["variants"]) == 2
    assert parsed_json["verification"]["verified"] is True

    csv_text = export_csv(report)
    rows = list(csv.DictReader(io.StringIO(csv_text)))
    assert len(rows) == 2
    assert rows[0]["hgvs_c"] == "c.8T>A"

    fasta_out = export_fasta(report.fixed_sequence, report.sample_id, "repaired")
    assert fasta_out.startswith(">mut_case repaired\n")
    assert ref in fasta_out.replace("\n", "")


def test_fastq_export_matches_sequence_and_quality_length() -> None:
    fastq_in = "@r1\nATGCATGC\n+\nIIIIIIII\n"
    report = run_pipeline(sample_text=fastq_in, modes=[FixMode.QC_CLEAN])
    fastq_out = export_fastq(
        seq_id=report.sample_id,
        sequence=report.fixed_sequence,
        qualities=[40] * len(report.fixed_sequence),
    )
    lines = fastq_out.strip().splitlines()
    assert len(lines) == 4
    assert lines[0] == "@r1"
    assert len(lines[1]) == len(lines[3])


def test_html_report_keeps_fixed_alignment_aligned_after_adapter_trim() -> None:
    ref = "ATGGCTGTGCAGTGA"
    sample = ">adapter_trimmed\nAGATCGGAAGAGC" + ref + "\n"
    report = run_pipeline(
        sample_text=sample,
        reference_text=ref,
        modes=[FixMode.QC_CLEAN, FixMode.REVERT_VARIANTS],
        cds_start=1,
    )
    html = render_html_report(report)

    assert "Ref  : -------------ATGGCTGTGCAGTGA" in html
    assert "Fixed: -------------ATGGCTGTGCAGTGA" in html
