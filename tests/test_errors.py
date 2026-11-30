"""Tests for DNA sequencing, formatting, and structural error detection."""

from biotool.errors import detect_sequence_errors
from biotool.models import ErrorCategory, InputFormat, SequenceRecord


def test_detects_invalid_characters_and_rna_bases() -> None:
    record = SequenceRecord(
        id="err_chars",
        sequence="ATGUX1N*CGT",
        raw_sequence="ATGUX1N*CGT",
        input_format=InputFormat.RAW,
    )

    summary, errors = detect_sequence_errors(record)

    categories = {e.category for e in errors}
    assert ErrorCategory.RNA_BASE_IN_DNA in categories
    assert ErrorCategory.INVALID_CHARACTER in categories
    assert ErrorCategory.AMBIGUOUS_BASE in categories
    assert summary.invalid_char_count >= 3  # X, 1, *
    assert summary.ambiguous_count == 1  # N
    assert summary.qc_status == "FAIL"


def test_detects_ambiguous_iupac_runs_and_computes_gc() -> None:
    record = SequenceRecord(
        id="ambig_seq",
        sequence="GCGCATNNNNAT",
        raw_sequence="GCGCATNNNNAT",
        input_format=InputFormat.RAW,
    )

    summary, errors = detect_sequence_errors(record)

    ambig_errors = [e for e in errors if e.category == ErrorCategory.AMBIGUOUS_BASE]
    assert len(ambig_errors) == 1
    assert ambig_errors[0].position == 7
    assert ambig_errors[0].end_position == 10
    assert ambig_errors[0].length == 4
    assert summary.ambiguous_count == 4
    assert summary.gc_percent == 50.0  # 4 GC out of 8 unambiguous bases


def test_detects_low_phred_bases_and_trailing_tail() -> None:
    record = SequenceRecord(
        id="fastq_lowq",
        sequence="ATGCATGCATGCATGCATGC",
        raw_sequence="ATGCATGCATGCATGCATGC",
        input_format=InputFormat.FASTQ,
        qualities=[40, 40, 40, 40, 10, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 8, 7, 5, 4, 2],
        phred_offset=33,
    )

    summary, errors = detect_sequence_errors(record, min_phred=20)

    categories = {e.category for e in errors}
    assert ErrorCategory.LOW_QUALITY_BASE in categories
    assert ErrorCategory.LOW_QUALITY_TAIL in categories
    assert summary.low_quality_count == 6
    assert summary.min_phred == 2
    assert summary.qc_status in {"WARN", "FAIL"}


def test_detects_adapter_contamination_and_homopolymer_anomaly() -> None:
    # Default Illumina TruSeq universal adapter prefix + 9-bp homopolymer
    seq = "AGATCGGAAGAGC" + "ATGCATGC" + "AAAAAAAAA" + "GCTA"
    record = SequenceRecord(
        id="adapter_homo",
        sequence=seq,
        raw_sequence=seq,
        input_format=InputFormat.FASTA,
    )

    summary, errors = detect_sequence_errors(record, homopolymer_threshold=8)

    categories = {e.category for e in errors}
    assert ErrorCategory.ADAPTER_CONTAMINATION in categories
    assert ErrorCategory.HOMOPOLYMER_ANOMALY in categories
    assert summary.qc_status in {"WARN", "FAIL"}
