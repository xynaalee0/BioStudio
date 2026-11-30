"""Tests for DNA sequence format parsing (Raw, FASTA, FASTQ, GenBank)."""

import pytest

from biotool.models import InputFormat
from biotool.parsers import ParseError, parse_input


def test_parse_raw_dna_strips_whitespace_and_preserves_case_diagnostics() -> None:
    raw = "  atg cgt\n  aat tga  "
    records = parse_input(raw, default_id="sample_raw")

    assert len(records) == 1
    rec = records[0]
    assert rec.id == "sample_raw"
    assert rec.input_format == InputFormat.RAW
    assert rec.sequence == "ATGCGTAATTGA"
    assert rec.raw_sequence == "atg cgt\n  aat tga"
    assert rec.qualities is None
    assert rec.format_warnings


def test_parse_multi_fasta_records() -> None:
    fasta = (
        ">TP53_exon4 Human TP53 fragment\n"
        "atggaggagccgcag\n"
        "tcagatcctagc\n"
        ">HBB_WT Beta-globin fragment\n"
        "ATGGTGCATCTGACTCCTGAGGAG\n"
    )
    records = parse_input(fasta)

    assert len(records) == 2
    assert records[0].id == "TP53_exon4"
    assert records[0].description == "Human TP53 fragment"
    assert records[0].input_format == InputFormat.FASTA
    assert records[0].sequence == "ATGGAGGAGCCGCAGTCAGATCCTAGC"
    assert records[1].id == "HBB_WT"
    assert records[1].sequence == "ATGGTGCATCTGACTCCTGAGGAG"


def test_parse_fasta_empty_sequence_raises() -> None:
    fasta = ">empty_seq\n\n>next_seq\nATGC\n"
    with pytest.raises(ParseError, match="empty_seq"):
        parse_input(fasta)


def test_parse_fastq_phred33_extracts_quality_scores() -> None:
    fastq = (
        "@read_1 instrument run\n"
        "ATGCGTA\n"
        "+\n"
        "IIIIII!\n"  # I = ASCII 73 -> Phred 40, ! = ASCII 33 -> Phred 0
    )
    records = parse_input(fastq)

    assert len(records) == 1
    rec = records[0]
    assert rec.id == "read_1"
    assert rec.description == "instrument run"
    assert rec.input_format == InputFormat.FASTQ
    assert rec.phred_offset == 33
    assert rec.sequence == "ATGCGTA"
    assert rec.qualities == [40, 40, 40, 40, 40, 40, 0]


def test_parse_fastq_phred64_auto_detected() -> None:
    fastq = (
        "@read_64\n"
        "ACGT\n"
        "+\n"
        "hhhh\n"  # 'h' = ASCII 104 -> Phred+64 => 40
    )
    records = parse_input(fastq)

    assert len(records) == 1
    rec = records[0]
    assert rec.phred_offset == 64
    assert rec.qualities == [40, 40, 40, 40]


def test_parse_fastq_mismatched_quality_length_raises() -> None:
    fastq = "@bad_read\nATGC\n+\nIII\n"
    with pytest.raises(ParseError, match="length mismatch"):
        parse_input(fastq)


def test_parse_genbank_extracts_cds_intervals_and_sequence() -> None:
    genbank = (
        "LOCUS       TEST_GENE                 24 bp    DNA     linear   SYN 01-JAN-2026\n"
        "DEFINITION  Test synthetic construct.\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             join(4..12,16..21)\n"
        "                     /gene=\"TEST1\"\n"
        "ORIGIN\n"
        "        1 aaaatggctg ctaggttcag atga\n"
        "//\n"
    )
    records = parse_input(genbank)

    assert len(records) == 1
    rec = records[0]
    assert rec.id == "TEST_GENE"
    assert rec.input_format == InputFormat.GENBANK
    assert rec.sequence == "AAAATGGCTGCTAGGTTCAGATGA"
    assert rec.cds_intervals == [(4, 12), (16, 21)]
    assert rec.gene_name == "TEST1"


def test_parse_rejects_empty_input() -> None:
    with pytest.raises(ParseError, match="empty"):
        parse_input("   \n\t  ")
