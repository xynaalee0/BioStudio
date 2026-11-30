"""Tests for variant calling, consequence annotation, and HGVS notation."""

from biotool.models import ConsequenceType, Severity, VariantType
from biotool.variants import call_variants


def test_call_snv_missense_synonymous_nonsense_and_start_loss() -> None:
    # Codon1: ATG (M) -> GTG (V) [Start-loss]
    # Codon2: GCT (A) -> GCC (A) [Synonymous]
    # Codon3: GTG (V) -> GAG (E) [Missense Radical]
    # Codon4: CAG (Q) -> TAG (*) [Nonsense]
    # Codon5: TGA (*)
    ref = "ATGGCTGTGCAGTGA"
    alt = "GTGGCCGAGTAGTGA"

    variants = call_variants(ref, alt, cds_start=1)

    assert len(variants) == 4

    v_start = variants[0]
    assert v_start.variant_type == VariantType.SNV
    assert v_start.consequence == ConsequenceType.START_LOSS
    assert v_start.severity == Severity.HIGH
    assert v_start.hgvs_c == "c.1A>G"
    assert v_start.hgvs_p == "p.Met1?"

    v_syn = variants[1]
    assert v_syn.consequence == ConsequenceType.SYNONYMOUS
    assert v_syn.severity == Severity.LOW
    assert v_syn.hgvs_c == "c.6T>C"
    assert v_syn.hgvs_p == "p.Ala2="

    v_mis = variants[2]
    assert v_mis.consequence == ConsequenceType.MISSENSE
    assert v_mis.severity == Severity.MODERATE
    assert v_mis.hgvs_c == "c.8T>A"
    assert v_mis.hgvs_p == "p.Val3Glu"
    assert "Radical" in v_mis.biochemical_shift

    v_non = variants[3]
    assert v_non.consequence == ConsequenceType.NONSENSE
    assert v_non.severity == Severity.HIGH
    assert v_non.hgvs_c == "c.10C>T"
    assert v_non.hgvs_p == "p.Gln4*"


def test_call_frameshift_deletion_and_inframe_insertion() -> None:
    ref = "ATGGCTGCTAGGTTCTGA"
    # Delete 1 bp 'C' at pos 5 -> frameshift
    alt_fs = "ATGG" + "TGCTAGGTTCTGA"
    fs_vars = call_variants(ref, alt_fs, cds_start=1)

    assert len(fs_vars) == 1
    assert fs_vars[0].variant_type == VariantType.DELETION
    assert fs_vars[0].consequence == ConsequenceType.FRAMESHIFT
    assert fs_vars[0].severity == Severity.HIGH
    assert fs_vars[0].hgvs_c == "c.5del"
    assert "fs" in fs_vars[0].hgvs_p

    # Insert 3 bp 'AAA' after pos 6 -> in-frame insertion
    alt_ins = "ATGGCT" + "AAA" + "GCTAGGTTCTGA"
    ins_vars = call_variants(ref, alt_ins, cds_start=1)

    assert len(ins_vars) == 1
    assert ins_vars[0].variant_type == VariantType.INSERTION
    assert ins_vars[0].consequence == ConsequenceType.INFRAME_INSERTION
    assert ins_vars[0].severity == Severity.MODERATE
    assert ins_vars[0].hgvs_c == "c.6_7insAAA"


def test_call_non_coding_variant_outside_cds_intervals() -> None:
    ref = "AAAAATGGCTTGAGGGG"
    # CDS is 5..13 (ATGGCTTGA); mutate pos 2 A->C (5' UTR)
    alt = "ACAAATGGCTTGAGGGG"

    variants = call_variants(ref, alt, cds_intervals=[(5, 13)])

    assert len(variants) == 1
    assert variants[0].in_cds is False
    assert variants[0].consequence == ConsequenceType.NON_CODING
    assert variants[0].hgvs_c == "n.2A>C"
