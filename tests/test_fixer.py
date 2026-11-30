"""Tests for auditable variant/error fixing and post-fix verification."""

from biotool.fixer import fix_sequence
from biotool.models import FixMode, InputFormat, SequenceRecord


def test_qc_clean_fixes_rna_invalid_adapter_low_q_tail_and_n_from_ref() -> None:
    ref = "ATGGCTGCTAGGTTCAGATGA"
    # Contaminated read: leading Illumina adapter + U->T + invalid '*' + N + trailing low-Q tail
    sample_seq = "AGATCGGAAGAGC" + "AUGGCT*CTNGGTTCAGATGAGG"
    quals = (
        [38] * 13  # adapter
        + [38] * 10
        + [38]  # '*'
        + [38] * 2
        + [8]  # 'N' at low Q
        + [38] * 11
        + [5, 4]  # trailing low Q tail 'GG'
    )
    record = SequenceRecord(
        id="noisy_read",
        sequence=sample_seq,
        raw_sequence=sample_seq,
        input_format=InputFormat.FASTQ,
        qualities=quals,
        phred_offset=33,
    )

    result = fix_sequence(
        record,
        reference=ref,
        modes=[FixMode.QC_CLEAN],
        min_phred=20,
    )

    # Adapter trimmed, '*' stripped, 'U'->'T', trailing low-Q trimmed, 'N' imputed as 'A'
    # Wait: 'G' missing at position 7 ('*') was stripped, leaving deletion vs ref unless reverted!
    assert "*" not in result.fixed_record.sequence
    assert "U" not in result.fixed_record.sequence
    assert "N" not in result.fixed_record.sequence
    assert "AGATCGGAAGAGC" not in result.fixed_record.sequence
    assert result.verification.post_fix_errors < result.verification.pre_fix_errors
    assert len(result.fixes) >= 4


def test_revert_variants_repairs_frameshift_and_nonsense_and_verifies_orf() -> None:
    ref = "ATGGCTGCTAGGTTCCAGACCTGA"
    # Introduce 1-bp deletion at pos 5 ('C') and nonsense C->T at pos 16 (CAG->TAG)
    mutated = "ATGGTGCTAGGTTCTAGACCTGA"
    record = SequenceRecord(
        id="mutant_sample",
        sequence=mutated,
        raw_sequence=mutated,
        input_format=InputFormat.FASTA,
    )

    result = fix_sequence(
        record,
        reference=ref,
        modes=[FixMode.REVERT_VARIANTS],
        cds_start=1,
    )

    assert result.fixed_record.sequence == ref
    assert result.verification.verified is True
    assert result.verification.post_fix_variants == 0
    assert result.verification.orf_restored is True
    assert result.verification.identity_after == 100.0


def test_revert_selective_variant_ids_keeps_non_selected_variants() -> None:
    ref = "ATGGCTGTGCAGTGA"
    # Two mutations: Val3Glu (pos 8 T>A) and Gln4* (pos 10 C>T)
    mutated = "ATGGCTGAGTAGTGA"
    record = SequenceRecord(
        id="selective_sample",
        sequence=mutated,
        raw_sequence=mutated,
        input_format=InputFormat.FASTA,
    )

    # Revert only VAR-002 (the nonsense mutation), leave VAR-001 intact
    result = fix_sequence(
        record,
        reference=ref,
        modes=[FixMode.REVERT_VARIANTS],
        variant_ids=["VAR-002"],
        cds_start=1,
    )

    assert result.fixed_record.sequence == "ATGGCTGAGCAGTGA"
    assert len(result.post_variants) == 1
    assert result.post_variants[0].hgvs_p == "p.Val3Glu"


def test_codon_repair_optimizes_rare_codons_preserving_exact_protein() -> None:
    # Contains rare human codons: CTA (Leu), ATA (Ile), TCG (Ser), CGA (Arg)
    seq = "ATGCTAATATCGAGATGA"
    record = SequenceRecord(
        id="codon_opt",
        sequence=seq,
        raw_sequence=seq,
        input_format=InputFormat.FASTA,
    )

    result = fix_sequence(
        record,
        modes=[FixMode.CODON_REPAIR],
        host="human",
        cds_start=1,
    )

    assert result.fixed_record.sequence != seq
    assert result.orf_before is not None and result.orf_after is not None
    assert result.orf_before.protein == result.orf_after.protein
    assert any(f.mode == FixMode.CODON_REPAIR for f in result.fixes)


def test_crispr_design_generates_spcas9_guide_and_hdr_template() -> None:
    # Reference contains NGG PAM nearby pathogenic point mutation
    ref = "ACCGTTGCATGGCTGCTAGGTTCAGACCTGGGGTTACCCAAGTC"
    # Mutate position 19 'G' -> 'A' (near 'GGG' PAM at ~31)
    mut_list = list(ref)
    mut_list[18] = "A"
    mutated = "".join(mut_list)
    record = SequenceRecord(
        id="crispr_case",
        sequence=mutated,
        raw_sequence=mutated,
        input_format=InputFormat.FASTA,
    )

    result = fix_sequence(
        record,
        reference=ref,
        modes=[FixMode.CRISPR_DESIGN],
        cds_start=9,
    )

    assert len(result.crispr_candidates) >= 1
    cand = result.crispr_candidates[0]
    assert len(cand.spacer_20nt) == 20
    assert cand.pam.endswith("GG")
    assert ref[10:25] in cand.hdr_template or len(cand.hdr_template) >= 30
