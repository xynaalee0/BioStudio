"""Tests for the unified biotool CLI and curated biological demo suite."""

import json
from pathlib import Path

from biotool.cli import main


def test_cli_demo_generates_complete_report_bundle(tmp_path: Path) -> None:
    out_dir = tmp_path / "demo_out"
    code = main(["demo", "--out", str(out_dir)])

    assert code == 0
    assert (out_dir / "tp53_hotspot_and_qc.html").exists()
    assert (out_dir / "tp53_hotspot_and_qc.vcf").exists()
    assert (out_dir / "tp53_hotspot_and_qc.json").exists()
    assert (out_dir / "tp53_hotspot_and_qc.csv").exists()
    assert (out_dir / "tp53_hotspot_and_qc_fixed.fasta").exists()

    summary_json = json.loads((out_dir / "hbb_sickle_cell_snv.json").read_text(encoding="utf-8"))
    assert summary_json["verification"]["verified"] is True


def test_cli_analyze_and_fix_files(tmp_path: Path) -> None:
    ref_file = tmp_path / "ref.fasta"
    sample_file = tmp_path / "sample.fasta"
    fixed_file = tmp_path / "fixed.fasta"
    report_dir = tmp_path / "reports"

    ref_file.write_text(">REF1\nATGGCTGTGCAGTGA\n", encoding="utf-8")
    sample_file.write_text(">SAMP1\nATGGCTGAGTAGTGA\n", encoding="utf-8")

    analyze_code = main(["analyze", str(sample_file), "--ref", str(ref_file)])
    assert analyze_code == 0

    fix_code = main(
        [
            "fix",
            str(sample_file),
            "--ref",
            str(ref_file),
            "--mode",
            "qc_clean,revert_variants",
            "--out-seq",
            str(fixed_file),
            "--out-dir",
            str(report_dir),
        ]
    )
    assert fix_code == 0
    assert "ATGGCTGTGCAGTGA" in fixed_file.read_text(encoding="utf-8").replace("\n", "")
    assert (report_dir / "SAMP1.html").exists()
    assert (report_dir / "SAMP1.vcf").exists()
