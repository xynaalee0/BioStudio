"""Tests for banded/anchored affine-gap sequence alignment and DNA translation/ORF engine."""

import time

from biotool.aligner import align_sequences
from biotool.translation import (
    aa_1_to_3,
    classify_aa_substitution,
    find_primary_orf,
    reverse_complement,
    translate_dna,
)


def test_align_exact_match() -> None:
    seq = "ATGGCTGCTAGGTTCAGATGA"
    res = align_sequences(seq, seq)

    assert res.identity_percent == 100.0
    assert res.matches == len(seq)
    assert res.mismatches == 0
    assert res.insertions == 0
    assert res.deletions == 0
    assert res.cigar == f"{len(seq)}="


def test_align_contiguous_deletion_uses_affine_gap() -> None:
    ref = "ATGGCTGCTAGGTTCAGATGA"
    # Delete "GCT" (3 bp at 0-based index 6..9)
    query = "ATGGCT" + "AGGTTCAGATGA"

    res = align_sequences(ref, query)

    assert res.deletions == 3
    assert res.insertions == 0
    assert res.mismatches == 0
    assert "3D" in res.cigar
    assert res.aligned_ref.replace("-", "") == ref
    assert res.aligned_query.replace("-", "") == query


def test_align_contiguous_insertion() -> None:
    ref = "ATGGCTGCTAGGTTC"
    query = "ATGGCT" + "AAA" + "GCTAGGTTC"

    res = align_sequences(ref, query)

    assert res.insertions == 3
    assert res.deletions == 0
    assert res.mismatches == 0
    assert "3I" in res.cigar


def test_align_scales_to_multi_kb_via_anchoring() -> None:
    block = "ATGGCTGCTAGGTTCAGATGACCAGTACGTAACCGGTTAA"
    ref = block * 125  # 5,000 bp
    # Introduce 1 SNV around 1,200 and 1 3-bp deletion around 3,500
    query_list = list(ref)
    query_list[1205] = "T" if query_list[1205] != "T" else "A"
    query = "".join(query_list[:3500]) + "".join(query_list[3503:])

    t0 = time.perf_counter()
    res = align_sequences(ref, query)
    elapsed = time.perf_counter() - t0

    assert elapsed < 2.0
    assert res.mismatches == 1
    assert res.deletions == 3
    assert res.insertions == 0


def test_translate_dna_standard_and_mitochondrial() -> None:
    # AGA is R in standard (table 1) and stop '*' in vertebrate mitochondrial (table 2)
    # TGA is '*' in standard (table 1) and W in vertebrate mitochondrial (table 2)
    dna = "ATGAGAGTTTAA"
    assert translate_dna(dna, frame=1, genetic_code=1) == "MRV*"
    assert translate_dna(dna, frame=1, genetic_code=2) == "M*V*"
    assert translate_dna("ATGTGATAA", frame=1, genetic_code=2) == "MW*"
    # Ambiguous N inside codon produces X
    assert translate_dna("ATGNNA", frame=1) == "MX"


def test_reverse_complement_supports_iupac() -> None:
    assert reverse_complement("ATGRY") == "RYCAT"


def test_find_primary_orf_detects_start_stop_and_internal_stops() -> None:
    # Frame 2 starts with ATG ... TGA, with an internal TAA in the middle
    dna = "C" + "ATG" + "GCT" + "TAA" + "GTT" + "TGA" + "GG"
    orf = find_primary_orf(dna, forced_frame=2)

    assert orf.frame == 2
    assert orf.start_pos == 2
    assert orf.has_start_codon is True
    assert orf.has_terminal_stop is True
    assert orf.protein == "MA*V*"
    assert orf.internal_stop_positions == [3]


def test_amino_acid_nomenclature_and_biochemical_classification() -> None:
    assert aa_1_to_3("V") == "Val"
    assert aa_1_to_3("E") == "Glu"
    assert aa_1_to_3("*") == "Ter"
    assert "Radical" in classify_aa_substitution("V", "E")
    assert "Conservative" in classify_aa_substitution("V", "L")
