"""Command-line interface for BioTool DNA sequence analysis, fixing, and reporting."""

from __future__ import annotations

import argparse
import json
import sys
from importlib import resources
from pathlib import Path

from biotool.models import AnalysisReport, FixMode
from biotool.pipeline import run_pipeline
from biotool.reports.exporters import (
    export_csv,
    export_fasta,
    export_json,
    export_vcf,
)
from biotool.reports.html_report import render_html_report


def _load_demo_cases() -> list[dict[str, object]]:
    # Check packaged resource or local repo examples path
    repo_demo = Path(__file__).resolve().parents[2] / "examples" / "samples" / "demo_cases.json"
    if repo_demo.exists():
        data = json.loads(repo_demo.read_text(encoding="utf-8"))
        return list(data["cases"])
    ref = resources.files("biotool").joinpath("../../examples/samples/demo_cases.json")
    data = json.loads(ref.read_text(encoding="utf-8"))
    return list(data["cases"])


def _parse_modes(raw: str | None) -> list[FixMode]:
    if not raw:
        return [FixMode.QC_CLEAN, FixMode.REVERT_VARIANTS]
    modes: list[FixMode] = []
    for token in raw.split(","):
        cleaned = token.strip().lower()
        if cleaned:
            modes.append(FixMode(cleaned))
    return modes


def _read_sequence_arg(arg: str) -> tuple[str, str]:
    p = Path(arg)
    if p.exists() and p.is_file():
        return p.read_text(encoding="utf-8"), p.stem
    return arg, "cli_input"


def _write_report_bundle(
    report: AnalysisReport,
    out_dir: Path,
    stem: str,
    formats: set[str],
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    if "html" in formats:
        (out_dir / f"{stem}.html").write_text(render_html_report(report), encoding="utf-8")
    if "vcf" in formats:
        (out_dir / f"{stem}.vcf").write_text(export_vcf(report), encoding="utf-8")
    if "json" in formats:
        (out_dir / f"{stem}.json").write_text(export_json(report), encoding="utf-8")
    if "csv" in formats:
        (out_dir / f"{stem}.csv").write_text(export_csv(report), encoding="utf-8")
    if "fasta" in formats:
        (out_dir / f"{stem}_fixed.fasta").write_text(
            export_fasta(report.fixed_sequence, report.sample_id, "repaired"),
            encoding="utf-8",
        )


def _print_summary(report: AnalysisReport) -> None:
    ver = report.verification
    print(f"Sample: {report.sample_id} | Reference: {report.reference_id or 'None'}")
    print(
        f"  Length: {len(report.original_sequence)} -> {len(report.fixed_sequence)} bp | "
        f"GC: {report.quality_summary.gc_percent}% | QC: {report.quality_summary.qc_status}"
    )
    if report.alignment:
        after_id = (
            f"{report.post_fix_alignment.identity_percent}%"
            if report.post_fix_alignment
            else "N/A"
        )
        print(f"  Reference Identity: {report.alignment.identity_percent}% -> {after_id}")
    if ver:
        print(f"  Verification: {'VERIFIED' if ver.verified else 'REVIEW'} ({ver.summary})")
    if report.variants:
        print(f"  Variants ({len(report.variants)}):")
        for v in report.variants:
            print(
                f"    - {v.id} [{v.severity.value}] {v.hgvs_c} {v.hgvs_p} "
                f"({v.consequence.value}) -> {v.fix_status}"
            )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="biotool",
        description="BioTool: DNA sequence analysis, variant repair, and mutation reporting.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # analyze
    p_an = sub.add_parser("analyze", help="Analyze DNA errors and variants (read-only).")
    p_an.add_argument("sample", help="Path to FASTA/FASTQ/GenBank/raw file or raw sequence.")
    p_an.add_argument("--ref", default=None, help="Path to reference sequence or raw DNA.")
    p_an.add_argument("--cds-start", type=int, default=1, help="1-based CDS start (default: 1).")
    p_an.add_argument("--min-phred", type=int, default=20, help="Minimum Phred score.")
    p_an.add_argument("--genetic-code", type=int, default=1, help="NCBI genetic code (1 or 2).")
    p_an.add_argument("--out-dir", default=None, help="Optional output folder for reports.")

    # fix
    p_fix = sub.add_parser("fix", help="Identify errors, fix variants, and generate reports.")
    p_fix.add_argument("sample", help="Path to sample file or raw DNA.")
    p_fix.add_argument("--ref", default=None, help="Path to reference file or raw DNA.")
    p_fix.add_argument(
        "--mode",
        default="qc_clean,revert_variants",
        help="Comma-separated modes: qc_clean,revert_variants,codon_repair,crispr_design",
    )
    p_fix.add_argument("--variant-ids", default=None, help="Comma-separated variant IDs to fix.")
    p_fix.add_argument("--host", default="human", help="Host codon table: human or ecoli.")
    p_fix.add_argument("--cds-start", type=int, default=1, help="1-based CDS start.")
    p_fix.add_argument("--min-phred", type=int, default=20, help="Minimum Phred score.")
    p_fix.add_argument("--genetic-code", type=int, default=1, help="NCBI genetic code (1 or 2).")
    p_fix.add_argument("--out-seq", default=None, help="Output FASTA path for fixed sequence.")
    p_fix.add_argument("--out-dir", default=None, help="Output directory for HTML/VCF/JSON/CSV.")

    # report
    p_rep = sub.add_parser("report", help="Generate multi-format mutation report bundle.")
    p_rep.add_argument("sample", help="Path to sample file or raw DNA.")
    p_rep.add_argument("--ref", default=None, help="Path to reference file or raw DNA.")
    p_rep.add_argument("--mode", default="qc_clean,revert_variants", help="Fix modes.")
    p_rep.add_argument("--cds-start", type=int, default=1, help="1-based CDS start.")
    p_rep.add_argument("--out-dir", default="reports_out", help="Output folder.")
    p_rep.add_argument(
        "--formats",
        default="html,vcf,json,csv,fasta",
        help="Comma-separated formats: html,vcf,json,csv,fasta",
    )

    # demo
    p_demo = sub.add_parser("demo", help="Run curated TP53, HBB, and CFTR demo cases.")
    p_demo.add_argument("--out", default="demo_out", help="Output directory for demo reports.")

    # serve
    p_srv = sub.add_parser("serve", help="Start the local BioTool Web Studio server.")
    p_srv.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1).")
    p_srv.add_argument("--port", type=int, default=8000, help="Port (default: 8000).")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "analyze":
        sample_text, stem = _read_sequence_arg(args.sample)
        ref_text, ref_stem = _read_sequence_arg(args.ref) if args.ref else (None, "ref")
        report = run_pipeline(
            sample_text=sample_text,
            reference_text=ref_text,
            modes=[],
            cds_start=args.cds_start,
            min_phred=args.min_phred,
            genetic_code=args.genetic_code,
            sample_id=stem,
            reference_id=ref_stem,
        )
        _print_summary(report)
        if args.out_dir:
            _write_report_bundle(
                report,
                Path(args.out_dir),
                report.sample_id,
                {"html", "vcf", "json", "csv"},
            )
        return 0

    if args.command == "fix":
        sample_text, stem = _read_sequence_arg(args.sample)
        ref_text, ref_stem = _read_sequence_arg(args.ref) if args.ref else (None, "ref")
        var_ids = (
            [x.strip() for x in args.variant_ids.split(",") if x.strip()]
            if args.variant_ids
            else None
        )
        report = run_pipeline(
            sample_text=sample_text,
            reference_text=ref_text,
            modes=_parse_modes(args.mode),
            variant_ids=var_ids,
            cds_start=args.cds_start,
            min_phred=args.min_phred,
            genetic_code=args.genetic_code,
            host=args.host,
            sample_id=stem,
            reference_id=ref_stem,
        )
        _print_summary(report)
        if args.out_seq:
            out_seq_path = Path(args.out_seq)
            out_seq_path.parent.mkdir(parents=True, exist_ok=True)
            out_seq_path.write_text(
                export_fasta(report.fixed_sequence, report.sample_id, "repaired"),
                encoding="utf-8",
            )
        if args.out_dir:
            _write_report_bundle(
                report,
                Path(args.out_dir),
                report.sample_id,
                {"html", "vcf", "json", "csv", "fasta"},
            )
        return 0

    if args.command == "report":
        sample_text, stem = _read_sequence_arg(args.sample)
        ref_text, ref_stem = _read_sequence_arg(args.ref) if args.ref else (None, "ref")
        formats = {f.strip().lower() for f in args.formats.split(",") if f.strip()}
        report = run_pipeline(
            sample_text=sample_text,
            reference_text=ref_text,
            modes=_parse_modes(args.mode),
            cds_start=args.cds_start,
            sample_id=stem,
            reference_id=ref_stem,
        )
        _write_report_bundle(report, Path(args.out_dir), report.sample_id, formats)
        _print_summary(report)
        return 0

    if args.command == "demo":
        out_dir = Path(args.out)
        cases = _load_demo_cases()
        for case in cases:
            modes = [FixMode(str(m)) for m in case["modes"]]  # type: ignore[union-attr]
            report = run_pipeline(
                sample_text=str(case["sample"]),
                reference_text=str(case["reference"]),
                modes=modes,
                cds_start=int(case.get("cds_start", 1)),  # type: ignore[arg-type]
                sample_id=str(case["id"]),
                reference_id=str(case.get("reference_id", "REF")),
            )
            _write_report_bundle(
                report,
                out_dir,
                str(case["id"]),
                {"html", "vcf", "json", "csv", "fasta"},
            )
            _print_summary(report)
        return 0

    if args.command == "serve":
        try:
            import uvicorn

            from biotool.api.app import create_app
        except ImportError as exc:
            print(
                f"Web server dependencies unavailable ({exc}). Install with 'uv sync --extra web'.",
                file=sys.stderr,
            )
            return 1
        uvicorn.run(create_app(), host=args.host, port=args.port)
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
