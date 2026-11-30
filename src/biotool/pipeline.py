"""End-to-end DNA analysis, error detection, repair, and verification pipeline."""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from biotool.fixer import fix_sequence
from biotool.models import AnalysisReport, FixMode, SequenceRecord
from biotool.parsers import parse_input


def load_demo_cases() -> list[dict[str, Any]]:
    """Locate and load curated biological demo cases across repo or container layouts."""
    candidates = [
        Path(__file__).resolve().parents[2] / "examples" / "samples" / "demo_cases.json",
        Path.cwd() / "examples" / "samples" / "demo_cases.json",
    ]
    for path in candidates:
        if path.exists():
            data = json.loads(path.read_text(encoding="utf-8"))
            return list(data.get("cases", []))
    return []


def run_pipeline(
    sample_text: str,
    reference_text: str | None = None,
    modes: list[FixMode] | None = None,
    variant_ids: list[str] | None = None,
    min_phred: int = 20,
    homopolymer_threshold: int = 8,
    adapters: list[str] | None = None,
    cds_start: int = 1,
    cds_intervals: list[tuple[int, int]] | None = None,
    genetic_code: int = 1,
    host: str = "human",
    sample_id: str = "sample_1",
    reference_id: str | None = None,
) -> AnalysisReport:
    """Parse sample/reference inputs, detect errors, call/fix variants, and verify."""
    sample_records = parse_input(sample_text, default_id=sample_id)
    sample_rec = sample_records[0]

    ref_rec: SequenceRecord | None = None
    if reference_text and reference_text.strip():
        ref_records = parse_input(reference_text, default_id=reference_id or "reference")
        ref_rec = ref_records[0]

    return run_pipeline_on_record(
        sample_record=sample_rec,
        reference_record=ref_rec,
        modes=modes,
        variant_ids=variant_ids,
        min_phred=min_phred,
        homopolymer_threshold=homopolymer_threshold,
        adapters=adapters,
        cds_start=cds_start,
        cds_intervals=cds_intervals,
        genetic_code=genetic_code,
        host=host,
    )


def run_pipeline_on_record(
    sample_record: SequenceRecord,
    reference_record: SequenceRecord | None = None,
    modes: list[FixMode] | None = None,
    variant_ids: list[str] | None = None,
    min_phred: int = 20,
    homopolymer_threshold: int = 8,
    adapters: list[str] | None = None,
    cds_start: int = 1,
    cds_intervals: list[tuple[int, int]] | None = None,
    genetic_code: int = 1,
    host: str = "human",
) -> AnalysisReport:
    """Run full analysis and repair on pre-parsed SequenceRecord objects."""
    active_modes = list(modes) if modes is not None else [FixMode.QC_CLEAN, FixMode.REVERT_VARIANTS]
    eff_intervals = (
        cds_intervals
        or (reference_record.cds_intervals if reference_record else [])
        or sample_record.cds_intervals
        or None
    )
    ref_seq = reference_record.sequence if reference_record else None
    ref_id = reference_record.id if reference_record else None

    outcome = fix_sequence(
        record=sample_record,
        reference=ref_seq,
        modes=active_modes,
        variant_ids=variant_ids,
        min_phred=min_phred,
        homopolymer_threshold=homopolymer_threshold,
        adapters=adapters,
        cds_start=cds_start,
        cds_intervals=eff_intervals,
        genetic_code=genetic_code,
        host=host,
    )

    return AnalysisReport(
        sample_id=sample_record.id,
        reference_id=ref_id,
        generated_at=datetime.now(UTC).isoformat(timespec="seconds"),
        original_sequence=sample_record.sequence,
        fixed_sequence=outcome.fixed_record.sequence,
        reference_sequence=ref_seq,
        quality_summary=outcome.pre_quality,
        fixed_quality_summary=outcome.post_quality,
        errors=outcome.pre_errors,
        post_fix_errors=outcome.post_errors,
        alignment=outcome.pre_alignment,
        post_fix_alignment=outcome.post_alignment,
        variants=outcome.pre_variants,
        post_fix_variants=outcome.post_variants,
        fixes=outcome.fixes,
        crispr_candidates=outcome.crispr_candidates,
        orf_before=outcome.orf_before,
        orf_after=outcome.orf_after,
        verification=outcome.verification,
        parameters={
            "modes": [m.value for m in active_modes],
            "min_phred": min_phred,
            "homopolymer_threshold": homopolymer_threshold,
            "cds_start": cds_start,
            "cds_intervals": eff_intervals,
            "genetic_code": genetic_code,
            "host": host,
            "qualities": sample_record.qualities,
        },
    )


def run_batch_pipeline(
    sample_text: str,
    reference_text: str | None = None,
    **kwargs: object,
) -> list[AnalysisReport]:
    """Run the pipeline across all records contained in a multi-record FASTA/FASTQ input."""
    sample_records = parse_input(sample_text, default_id="sample")
    ref_rec: SequenceRecord | None = None
    if reference_text and reference_text.strip():
        ref_rec = parse_input(reference_text, default_id="reference")[0]

    return [
        run_pipeline_on_record(sample_record=rec, reference_record=ref_rec, **kwargs)  # type: ignore[arg-type]
        for rec in sample_records
    ]
