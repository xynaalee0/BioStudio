"""Sequencing, formatting, quality, and structural DNA error detection."""

from __future__ import annotations

import re

from biotool.models import (
    ErrorCategory,
    QualitySummary,
    SequenceError,
    SequenceRecord,
    Severity,
)

CANONICAL_DNA = frozenset("ACGT")
IUPAC_AMBIGUOUS = frozenset("RYSWKMBDHVN")
DEFAULT_ADAPTERS: tuple[tuple[str, str], ...] = (
    ("Illumina TruSeq Universal", "AGATCGGAAGAGC"),
    ("Nextera Transposase", "CTGTCTCTTATA"),
    ("TruSeq Small RNA", "TGGAATTCTCGG"),
)


def _group_contiguous(indices: list[int]) -> list[tuple[int, int]]:
    """Group sorted 0-based indices into inclusive (start, end) 0-based ranges."""
    if not indices:
        return []
    ranges: list[tuple[int, int]] = []
    start = prev = indices[0]
    for idx in indices[1:]:
        if idx == prev + 1:
            prev = idx
        else:
            ranges.append((start, prev))
            start = prev = idx
    ranges.append((start, prev))
    return ranges


def detect_sequence_errors(
    record: SequenceRecord,
    min_phred: int = 20,
    homopolymer_threshold: int = 8,
    adapters: list[str] | None = None,
) -> tuple[QualitySummary, list[SequenceError]]:
    """Scan a SequenceRecord for character, quality, adapter, and homopolymer errors."""
    seq = record.sequence
    errors: list[SequenceError] = []
    counter = 1

    def next_id() -> str:
        nonlocal counter
        eid = f"ERR-{counter:03d}"
        counter += 1
        return eid

    for warning in record.format_warnings:
        errors.append(
            SequenceError(
                id=next_id(),
                category=ErrorCategory.FORMAT_WARNING,
                severity=Severity.INFO,
                position=1,
                end_position=max(1, len(seq)),
                length=0,
                bases="",
                message=warning,
                auto_fixable=True,
                suggested_fix="Already normalized during parsing.",
            )
        )

    rna_indices = [i for i, ch in enumerate(seq) if ch == "U"]
    for start, end in _group_contiguous(rna_indices):
        span = seq[start : end + 1]
        errors.append(
            SequenceError(
                id=next_id(),
                category=ErrorCategory.RNA_BASE_IN_DNA,
                severity=Severity.HIGH,
                position=start + 1,
                end_position=end + 1,
                length=len(span),
                bases=span,
                message=f"RNA uracil base(s) '{span}' found in DNA sequence.",
                auto_fixable=True,
                suggested_fix="Convert 'U' to thymine 'T'.",
            )
        )

    valid_or_rna = CANONICAL_DNA | IUPAC_AMBIGUOUS | {"U"}
    invalid_indices = [i for i, ch in enumerate(seq) if ch not in valid_or_rna]
    for start, end in _group_contiguous(invalid_indices):
        span = seq[start : end + 1]
        errors.append(
            SequenceError(
                id=next_id(),
                category=ErrorCategory.INVALID_CHARACTER,
                severity=Severity.CRITICAL,
                position=start + 1,
                end_position=end + 1,
                length=len(span),
                bases=span,
                message=f"Invalid non-IUPAC character(s) '{span}' at position {start + 1}.",
                auto_fixable=True,
                suggested_fix="Strip invalid non-IUPAC symbols during QC cleaning.",
            )
        )

    ambig_indices = [i for i, ch in enumerate(seq) if ch in IUPAC_AMBIGUOUS]
    for start, end in _group_contiguous(ambig_indices):
        span = seq[start : end + 1]
        severity = Severity.HIGH if len(span) >= 3 else Severity.MODERATE
        errors.append(
            SequenceError(
                id=next_id(),
                category=ErrorCategory.AMBIGUOUS_BASE,
                severity=severity,
                position=start + 1,
                end_position=end + 1,
                length=len(span),
                bases=span,
                message=f"Ambiguous IUPAC base run '{span}' ({len(span)} bp).",
                auto_fixable=True,
                suggested_fix="Impute from aligned reference or verify trace chromatogram.",
            )
        )

    low_q_count = 0
    mean_phred: float | None = None
    min_q: int | None = None
    if record.qualities:
        quals = record.qualities
        mean_phred = round(sum(quals) / len(quals), 2)
        min_q = min(quals)
        low_indices = [i for i, q in enumerate(quals) if q < min_phred]
        low_q_count = len(low_indices)

        low_ranges = _group_contiguous(low_indices)
        for start, end in low_ranges:
            span = seq[start : end + 1]
            span_quals = quals[start : end + 1]
            is_tail = (start == 0 or end == len(seq) - 1) and (end - start + 1) >= 2
            cat = ErrorCategory.LOW_QUALITY_TAIL if is_tail else ErrorCategory.LOW_QUALITY_BASE
            sev = Severity.HIGH if is_tail else Severity.MODERATE
            avg_span_q = round(sum(span_quals) / len(span_quals), 1)
            errors.append(
                SequenceError(
                    id=next_id(),
                    category=cat,
                    severity=sev,
                    position=start + 1,
                    end_position=end + 1,
                    length=len(span),
                    bases=span,
                    message=(
                        f"{'Low-quality terminal tail' if is_tail else 'Low-quality base run'} "
                        f"(mean Phred Q{avg_span_q} < Q{min_phred})."
                    ),
                    auto_fixable=True,
                    suggested_fix=(
                        "Trim low-quality terminal tail."
                        if is_tail
                        else "Impute low-quality internal base from reference."
                    ),
                )
            )

    adapter_list = list(DEFAULT_ADAPTERS)
    if adapters:
        adapter_list.extend(
            (f"Custom Adapter {i + 1}", ad.upper()) for i, ad in enumerate(adapters)
        )
    for name, motif in adapter_list:
        if len(motif) < 8:
            continue
        for match in re.finditer(re.escape(motif), seq):
            start, end = match.start(), match.end() - 1
            errors.append(
                SequenceError(
                    id=next_id(),
                    category=ErrorCategory.ADAPTER_CONTAMINATION,
                    severity=Severity.HIGH,
                    position=start + 1,
                    end_position=end + 1,
                    length=len(motif),
                    bases=motif,
                    message=f"Detected {name} sequence contamination ({motif}).",
                    auto_fixable=True,
                    suggested_fix="Trim adapter motif from read.",
                )
            )

    if homopolymer_threshold >= 4:
        pattern = rf"([ACGT])\1{{{homopolymer_threshold - 1},}}"
        for match in re.finditer(pattern, seq):
            start, end = match.start(), match.end() - 1
            span = match.group(0)
            errors.append(
                SequenceError(
                    id=next_id(),
                    category=ErrorCategory.HOMOPOLYMER_ANOMALY,
                    severity=Severity.LOW,
                    position=start + 1,
                    end_position=end + 1,
                    length=len(span),
                    bases=span,
                    message=(
                        f"Long homopolymer run '{span[0]}' x {len(span)} bp "
                        "(prone to polymerase/sequencing stutter)."
                    ),
                    auto_fixable=False,
                    suggested_fix="Verify homopolymer copy number against reference alignment.",
                )
            )

    canonical_count = sum(1 for ch in seq if ch in CANONICAL_DNA)
    gc_count = sum(1 for ch in seq if ch in {"G", "C"})
    gc_percent = round((gc_count / canonical_count) * 100.0, 2) if canonical_count else 0.0
    ambig_count = len(ambig_indices)
    ambig_pct = round((ambig_count / len(seq)) * 100.0, 2) if seq else 0.0
    invalid_count = len(invalid_indices)

    if (
        invalid_count > 0
        or ambig_pct > 15.0
        or (mean_phred is not None and mean_phred < min_phred)
        or any(e.severity == Severity.CRITICAL for e in errors)
    ):
        qc_status = "FAIL"
    elif any(e.severity in {Severity.HIGH, Severity.MODERATE} for e in errors):
        qc_status = "WARN"
    else:
        qc_status = "PASS"

    summary = QualitySummary(
        length=len(seq),
        gc_percent=gc_percent,
        ambiguous_count=ambig_count,
        ambiguous_percent=ambig_pct,
        invalid_char_count=invalid_count,
        mean_phred=mean_phred,
        min_phred=min_q,
        low_quality_count=low_q_count,
        qc_status=qc_status,
    )
    return summary, errors
