"""Auditable sequence error cleaning, variant reversion, codon repair, and CRISPR design."""

from __future__ import annotations

import re
from collections.abc import Callable
from dataclasses import dataclass

from biotool.aligner import align_sequences
from biotool.errors import (
    CANONICAL_DNA,
    DEFAULT_ADAPTERS,
    IUPAC_AMBIGUOUS,
    detect_sequence_errors,
)
from biotool.models import (
    AlignmentResult,
    CrisprCandidate,
    FixAction,
    FixMode,
    FixVerification,
    ORFInfo,
    QualitySummary,
    SequenceError,
    SequenceRecord,
    Severity,
    VariantCall,
)
from biotool.translation import (
    find_primary_orf,
    get_codon_table,
    reverse_complement,
    translate_codon,
)
from biotool.variants import build_cds_map, call_variants

PREFERRED_CODONS: dict[str, dict[str, str]] = {
    "human": {
        "A": "GCC",
        "R": "AGG",
        "N": "AAC",
        "D": "GAC",
        "C": "TGC",
        "Q": "CAG",
        "E": "GAG",
        "G": "GGC",
        "H": "CAC",
        "I": "ATC",
        "L": "CTG",
        "K": "AAG",
        "M": "ATG",
        "F": "TTC",
        "P": "CCC",
        "S": "AGC",
        "T": "ACC",
        "W": "TGG",
        "Y": "TAC",
        "V": "GTG",
        "*": "TGA",
    },
    "ecoli": {
        "A": "GCG",
        "R": "CGT",
        "N": "AAC",
        "D": "GAT",
        "C": "TGC",
        "Q": "CAG",
        "E": "GAA",
        "G": "GGT",
        "H": "CAC",
        "I": "ATT",
        "L": "CTG",
        "K": "AAA",
        "M": "ATG",
        "F": "TTT",
        "P": "CCG",
        "S": "TCT",
        "T": "ACC",
        "W": "TGG",
        "Y": "TAT",
        "V": "GTG",
        "*": "TAA",
    },
}

RARE_CODONS: dict[str, frozenset[str]] = {
    "human": frozenset({"CTA", "ATA", "TCG", "CCG", "GCG", "ACG", "CGA", "GTA", "TTA", "AGA"}),
    "ecoli": frozenset({"AGA", "AGG", "CGA", "CGG", "ATA", "CTA", "CCC", "GGA"}),
}

RESTRICTION_SITES: dict[str, str] = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "BsaI": "GGTCTC",
}


@dataclass(slots=True)
class FixOutcome:
    original_record: SequenceRecord
    fixed_record: SequenceRecord
    pre_quality: QualitySummary
    post_quality: QualitySummary
    pre_errors: list[SequenceError]
    post_errors: list[SequenceError]
    pre_alignment: AlignmentResult | None
    post_alignment: AlignmentResult | None
    pre_variants: list[VariantCall]
    post_variants: list[VariantCall]
    fixes: list[FixAction]
    crispr_candidates: list[CrisprCandidate]
    orf_before: ORFInfo | None
    orf_after: ORFInfo | None
    verification: FixVerification


def fix_sequence(
    record: SequenceRecord,
    reference: str | None = None,
    modes: list[FixMode] | None = None,
    variant_ids: list[str] | None = None,
    min_phred: int = 20,
    homopolymer_threshold: int = 8,
    adapters: list[str] | None = None,
    cds_start: int = 1,
    cds_intervals: list[tuple[int, int]] | None = None,
    genetic_code: int = 1,
    host: str = "human",
    revert_severities: set[Severity] | None = None,
) -> FixOutcome:
    """Apply requested repair modes to a sequence and verify biological integrity afterwards."""
    active_modes = list(modes) if modes is not None else [FixMode.QC_CLEAN, FixMode.REVERT_VARIANTS]
    ref_u = reference.upper() if reference else None
    eff_intervals = cds_intervals or record.cds_intervals or None

    pre_quality, pre_errors = detect_sequence_errors(
        record,
        min_phred=min_phred,
        homopolymer_threshold=homopolymer_threshold,
        adapters=adapters,
    )
    pre_alignment = align_sequences(ref_u, record.sequence) if ref_u else None
    pre_variants = (
        call_variants(
            ref_u,
            record.sequence,
            alignment=pre_alignment,
            cds_start=cds_start,
            cds_intervals=eff_intervals,
            genetic_code=genetic_code,
        )
        if ref_u
        else []
    )
    orf_before = _safe_find_orf(record.sequence, cds_start, eff_intervals, genetic_code)

    fixes: list[FixAction] = []
    fix_counter = 1

    def next_fix_id() -> str:
        nonlocal fix_counter
        fid = f"FIX-{fix_counter:03d}"
        fix_counter += 1
        return fid

    current = SequenceRecord(
        id=record.id,
        sequence=record.sequence,
        raw_sequence=record.raw_sequence,
        input_format=record.input_format,
        description=record.description,
        qualities=list(record.qualities) if record.qualities is not None else None,
        phred_offset=record.phred_offset,
        cds_intervals=list(record.cds_intervals),
        gene_name=record.gene_name,
        format_warnings=[],
    )

    post_qc_keys: set[tuple[int, str, str]] = set()
    if FixMode.QC_CLEAN in active_modes:
        current, qc_fixes = _apply_qc_clean(
            current,
            reference=ref_u,
            min_phred=min_phred,
            adapters=adapters,
            next_fix_id=next_fix_id,
        )
        fixes.extend(qc_fixes)
        if ref_u:
            qc_aln = align_sequences(ref_u, current.sequence)
            qc_vars = call_variants(
                ref_u,
                current.sequence,
                alignment=qc_aln,
                cds_start=cds_start,
                cds_intervals=eff_intervals,
                genetic_code=genetic_code,
            )
            post_qc_keys = {(v.ref_pos, v.ref_allele, v.alt_allele) for v in qc_vars}
            for v in pre_variants:
                if (v.ref_pos, v.ref_allele, v.alt_allele) not in post_qc_keys:
                    v.fix_status = "QC_FIXED"
    elif ref_u:
        post_qc_keys = {(v.ref_pos, v.ref_allele, v.alt_allele) for v in pre_variants}

    # Map requested variant_ids (on pre_variants) to genomic keys so QC shifts don't break IDs
    selected_keys: set[tuple[int, str, str]] | None = None
    if variant_ids is not None:
        id_set = set(variant_ids)
        selected_keys = {
            (v.ref_pos, v.ref_allele, v.alt_allele) for v in pre_variants if v.id in id_set
        }

    if FixMode.REVERT_VARIANTS in active_modes and ref_u:
        sev_filter = revert_severities or {Severity.CRITICAL, Severity.HIGH, Severity.MODERATE}
        current, rev_fixes, reverted_keys = _apply_variant_reversion(
            current,
            reference=ref_u,
            cds_start=cds_start,
            cds_intervals=eff_intervals,
            genetic_code=genetic_code,
            selected_keys=selected_keys,
            revert_severities=sev_filter,
            next_fix_id=next_fix_id,
        )
        fixes.extend(rev_fixes)
        for v in pre_variants:
            if (v.ref_pos, v.ref_allele, v.alt_allele) in reverted_keys:
                v.fix_status = "REVERTED"

    if FixMode.CODON_REPAIR in active_modes:
        current, codon_fixes = _apply_codon_repair(
            current,
            cds_start=cds_start,
            cds_intervals=eff_intervals,
            genetic_code=genetic_code,
            host=host,
            next_fix_id=next_fix_id,
        )
        fixes.extend(codon_fixes)

    crispr_candidates: list[CrisprCandidate] = []
    if FixMode.CRISPR_DESIGN in active_modes and ref_u:
        # Exclude pure sequencing/QC artifacts already resolved by QC_CLEAN
        bio_vars = [v for v in pre_variants if v.fix_status != "QC_FIXED"]
        target_vars = (
            [v for v in bio_vars if v.id in set(variant_ids)]
            if variant_ids is not None
            else [v for v in bio_vars if v.severity in {Severity.HIGH, Severity.MODERATE}]
        )
        crispr_candidates = _design_crispr_candidates(
            reference=ref_u,
            variants=target_vars,
            cds_start=cds_start,
            cds_intervals=eff_intervals,
            genetic_code=genetic_code,
        )
        targeted_ids = {c.variant_id for c in crispr_candidates}
        for v in pre_variants:
            if v.id in targeted_ids and v.fix_status == "UNFIXED":
                v.fix_status = "CRISPR_TARGETED"

    post_quality, post_errors = detect_sequence_errors(
        current,
        min_phred=min_phred,
        homopolymer_threshold=homopolymer_threshold,
        adapters=adapters,
    )
    post_alignment = align_sequences(ref_u, current.sequence) if ref_u else None
    post_variants = (
        call_variants(
            ref_u,
            current.sequence,
            alignment=post_alignment,
            cds_start=cds_start,
            cds_intervals=eff_intervals,
            genetic_code=genetic_code,
        )
        if ref_u
        else []
    )
    orf_after = _safe_find_orf(current.sequence, cds_start, eff_intervals, genetic_code)

    verification = _build_verification(
        pre_errors=pre_errors,
        post_errors=post_errors,
        pre_variants=pre_variants,
        post_variants=post_variants,
        pre_alignment=pre_alignment,
        post_alignment=post_alignment,
        orf_before=orf_before,
        orf_after=orf_after,
        has_reference=ref_u is not None,
    )

    return FixOutcome(
        original_record=record,
        fixed_record=current,
        pre_quality=pre_quality,
        post_quality=post_quality,
        pre_errors=pre_errors,
        post_errors=post_errors,
        pre_alignment=pre_alignment,
        post_alignment=post_alignment,
        pre_variants=pre_variants,
        post_variants=post_variants,
        fixes=fixes,
        crispr_candidates=crispr_candidates,
        orf_before=orf_before,
        orf_after=orf_after,
        verification=verification,
    )


def _safe_find_orf(
    seq: str,
    cds_start: int,
    cds_intervals: list[tuple[int, int]] | None,
    genetic_code: int,
) -> ORFInfo | None:
    clean = "".join(ch for ch in seq.upper() if ch in CANONICAL_DNA or ch in IUPAC_AMBIGUOUS)
    if len(clean) < 3:
        return None
    if cds_intervals:
        return find_primary_orf(clean, cds_intervals=cds_intervals, genetic_code=genetic_code)
    frame = ((cds_start - 1) % 3) + 1 if cds_start >= 1 else 1
    return find_primary_orf(clean, forced_frame=frame, genetic_code=genetic_code)


def _apply_qc_clean(
    record: SequenceRecord,
    reference: str | None,
    min_phred: int,
    adapters: list[str] | None,
    next_fix_id: Callable[[], str],
) -> tuple[SequenceRecord, list[FixAction]]:
    fixes: list[FixAction] = []
    seq = list(record.sequence)
    quals = list(record.qualities) if record.qualities is not None else None

    # 1. Strip invalid non-IUPAC symbols (preserving aligned qualities)
    valid_set = CANONICAL_DNA | IUPAC_AMBIGUOUS | {"U"}
    kept_seq: list[str] = []
    kept_quals: list[int] | None = [] if quals is not None else None
    for idx, ch in enumerate(seq):
        if ch in valid_set:
            kept_seq.append(ch)
            if kept_quals is not None and quals is not None:
                kept_quals.append(quals[idx])
        else:
            fixes.append(
                FixAction(
                    id=next_fix_id(),
                    mode=FixMode.QC_CLEAN,
                    target_id="QC_CHAR",
                    position=idx + 1,
                    end_position=idx + 1,
                    before=ch,
                    after="",
                    reason=f"Removed invalid non-IUPAC symbol '{ch}'.",
                )
            )
    seq = kept_seq
    quals = kept_quals

    # 2. Convert RNA 'U' to DNA 'T'
    for idx, ch in enumerate(seq):
        if ch == "U":
            seq[idx] = "T"
            fixes.append(
                FixAction(
                    id=next_fix_id(),
                    mode=FixMode.QC_CLEAN,
                    target_id="QC_RNA",
                    position=idx + 1,
                    end_position=idx + 1,
                    before="U",
                    after="T",
                    reason="Converted RNA uracil 'U' to DNA thymine 'T'.",
                )
            )

    # 3. Trim adapter motifs
    seq_str = "".join(seq)
    adapter_list = list(DEFAULT_ADAPTERS)
    if adapters:
        adapter_list.extend((f"Custom Adapter {i + 1}", a.upper()) for i, a in enumerate(adapters))
    for name, motif in adapter_list:
        if len(motif) < 8:
            continue
        pos = seq_str.find(motif)
        if pos != -1:
            if pos <= max(5, len(seq_str) // 4):
                cut_end = pos + len(motif)
                removed = seq_str[:cut_end]
                seq = seq[cut_end:]
                if quals is not None:
                    quals = quals[cut_end:]
                fixes.append(
                    FixAction(
                        id=next_fix_id(),
                        mode=FixMode.QC_CLEAN,
                        target_id="QC_ADAPTER",
                        position=1,
                        end_position=cut_end,
                        before=removed,
                        after="",
                        reason=f"Trimmed 5' {name} adapter contamination.",
                    )
                )
            else:
                removed = seq_str[pos:]
                seq = seq[:pos]
                if quals is not None:
                    quals = quals[:pos]
                fixes.append(
                    FixAction(
                        id=next_fix_id(),
                        mode=FixMode.QC_CLEAN,
                        target_id="QC_ADAPTER",
                        position=pos + 1,
                        end_position=len(seq_str),
                        before=removed,
                        after="",
                        reason=f"Trimmed 3' {name} adapter contamination.",
                    )
                )
            seq_str = "".join(seq)

    # 4. Trim 5' and 3' low-quality tails
    if quals is not None and len(quals) >= 4:
        lead = 0
        while lead < len(quals) and quals[lead] < min_phred:
            lead += 1
        if lead >= 2:
            removed = "".join(seq[:lead])
            seq = seq[lead:]
            quals = quals[lead:]
            fixes.append(
                FixAction(
                    id=next_fix_id(),
                    mode=FixMode.QC_CLEAN,
                    target_id="QC_TAIL_5P",
                    position=1,
                    end_position=lead,
                    before=removed,
                    after="",
                    reason=f"Trimmed {lead} bp 5' low-quality tail (Phred < {min_phred}).",
                )
            )

        trail = 0
        while trail < len(quals) and quals[len(quals) - 1 - trail] < min_phred:
            trail += 1
        if trail >= 2 and trail < len(seq):
            cut = len(seq) - trail
            removed = "".join(seq[cut:])
            seq = seq[:cut]
            quals = quals[:cut]
            fixes.append(
                FixAction(
                    id=next_fix_id(),
                    mode=FixMode.QC_CLEAN,
                    target_id="QC_TAIL_3P",
                    position=cut + 1,
                    end_position=cut + trail,
                    before=removed,
                    after="",
                    reason=f"Trimmed {trail} bp 3' low-quality tail (Phred < {min_phred}).",
                )
            )

    # 5. Reference-guided imputation for ambiguous IUPAC or interior low-Q bases
    if reference and seq:
        aln = align_sequences(reference, "".join(seq))
        q_idx = 0
        for r_ch, q_ch in zip(aln.aligned_ref, aln.aligned_query, strict=True):
            if q_ch == "-":
                continue
            is_ambig = q_ch in IUPAC_AMBIGUOUS
            is_low_q = quals is not None and q_idx < len(quals) and quals[q_idx] < min_phred
            if (is_ambig or is_low_q) and r_ch in CANONICAL_DNA and q_ch != r_ch:
                seq[q_idx] = r_ch
                if quals is not None and q_idx < len(quals):
                    quals[q_idx] = max(quals[q_idx], min_phred)
                reason = (
                    f"Imputed ambiguous base '{q_ch}' from reference '{r_ch}'."
                    if is_ambig
                    else f"Corrected low-quality call '{q_ch}' using reference '{r_ch}'."
                )
                fixes.append(
                    FixAction(
                        id=next_fix_id(),
                        mode=FixMode.QC_CLEAN,
                        target_id="QC_IMPUTE",
                        position=q_idx + 1,
                        end_position=q_idx + 1,
                        before=q_ch,
                        after=r_ch,
                        reason=reason,
                    )
                )
            q_idx += 1

    cleaned = SequenceRecord(
        id=record.id,
        sequence="".join(seq),
        raw_sequence=record.raw_sequence,
        input_format=record.input_format,
        description=record.description,
        qualities=quals,
        phred_offset=record.phred_offset,
        cds_intervals=list(record.cds_intervals),
        gene_name=record.gene_name,
        format_warnings=[],
    )
    return cleaned, fixes


def _apply_variant_reversion(
    record: SequenceRecord,
    reference: str,
    cds_start: int,
    cds_intervals: list[tuple[int, int]] | None,
    genetic_code: int,
    selected_keys: set[tuple[int, str, str]] | None,
    revert_severities: set[Severity],
    next_fix_id: Callable[[], str],
) -> tuple[SequenceRecord, list[FixAction], set[tuple[int, str, str]]]:
    aln = align_sequences(reference, record.sequence)
    variants = call_variants(
        reference,
        record.sequence,
        alignment=aln,
        cds_start=cds_start,
        cds_intervals=cds_intervals,
        genetic_code=genetic_code,
    )
    var_by_key: dict[tuple[int, str, str], VariantCall] = {
        (v.ref_pos, v.ref_allele, v.alt_allele): v for v in variants
    }

    target_keys: set[tuple[int, str, str]] = set()
    for v in variants:
        key = (v.ref_pos, v.ref_allele, v.alt_allele)
        if selected_keys is not None:
            if key in selected_keys:
                target_keys.add(key)
        elif v.severity in revert_severities:
            target_keys.add(key)

    if not target_keys:
        return record, [], set()

    # Walk aligned columns in lockstep and replace spans matching target_keys
    aligned_r = aln.aligned_ref
    aligned_q = aln.aligned_query
    quals = list(record.qualities) if record.qualities is not None else None
    out_seq: list[str] = []
    out_quals: list[int] | None = [] if quals is not None else None
    fixes: list[FixAction] = []
    reverted_keys: set[tuple[int, str, str]] = set()

    col = 0
    n = len(aligned_r)
    r_pos = 0
    q_pos = 0

    while col < n:
        rc = aligned_r[col]
        qc = aligned_q[col]
        if rc == qc and rc != "-":
            out_seq.append(qc)
            if out_quals is not None and quals is not None:
                out_quals.append(quals[q_pos])
            r_pos += 1
            q_pos += 1
            col += 1
            continue

        anchor_r = r_pos
        start_r: int | None = None
        ref_buf: list[str] = []
        alt_buf: list[str] = []
        q_indices: list[int] = []

        while col < n and not (aligned_r[col] == aligned_q[col] and aligned_r[col] != "-"):
            r_ch = aligned_r[col]
            q_ch = aligned_q[col]
            if r_ch != "-":
                r_pos += 1
                if start_r is None:
                    start_r = r_pos
                ref_buf.append(r_ch)
            if q_ch != "-":
                q_indices.append(q_pos)
                q_pos += 1
                alt_buf.append(q_ch)
            col += 1

        ref_allele = "".join(ref_buf) or "-"
        alt_allele = "".join(alt_buf) or "-"
        ev_pos = start_r if start_r is not None else max(1, anchor_r)
        key = (ev_pos, ref_allele, alt_allele)

        if key in target_keys:
            reverted_keys.add(key)
            v = var_by_key[key]
            replacement = "" if ref_allele == "-" else ref_allele
            out_seq.extend(replacement)
            if out_quals is not None:
                out_quals.extend([30] * len(replacement))
            fixes.append(
                FixAction(
                    id=next_fix_id(),
                    mode=FixMode.REVERT_VARIANTS,
                    target_id=v.id,
                    position=ev_pos,
                    end_position=ev_pos + max(1, len(replacement)) - 1,
                    before="" if alt_allele == "-" else alt_allele,
                    after=replacement,
                    reason=(
                        f"Reverted {v.consequence.value} variant ({v.hgvs_c} / {v.hgvs_p}) "
                        "to reference wild-type."
                    ),
                )
            )
        else:
            kept = "" if alt_allele == "-" else alt_allele
            out_seq.extend(kept)
            if out_quals is not None and quals is not None:
                out_quals.extend(quals[qi] for qi in q_indices)

    repaired = SequenceRecord(
        id=record.id,
        sequence="".join(out_seq),
        raw_sequence=record.raw_sequence,
        input_format=record.input_format,
        description=record.description,
        qualities=out_quals,
        phred_offset=record.phred_offset,
        cds_intervals=list(record.cds_intervals),
        gene_name=record.gene_name,
        format_warnings=[],
    )
    return repaired, fixes, reverted_keys


def _apply_codon_repair(
    record: SequenceRecord,
    cds_start: int,
    cds_intervals: list[tuple[int, int]] | None,
    genetic_code: int,
    host: str,
    next_fix_id: Callable[[], str],
) -> tuple[SequenceRecord, list[FixAction]]:
    host_key = host.lower() if host.lower() in PREFERRED_CODONS else "human"
    preferred = PREFERRED_CODONS[host_key]
    rare = RARE_CODONS[host_key]
    seq = list(record.sequence)
    fixes: list[FixAction] = []

    cds_seq, pos_map = build_cds_map(
        record.sequence, cds_start=cds_start, cds_intervals=cds_intervals
    )
    inv_pos = {c_idx: r_pos for r_pos, c_idx in pos_map.items()}

    # Precompute nucleotide indices belonging to unwanted restriction motifs
    seq_str = "".join(seq)
    restriction_hits: set[int] = set()
    for motif in RESTRICTION_SITES.values():
        for match in re.finditer(motif, seq_str):
            restriction_hits.update(range(match.start() + 1, match.end() + 1))

    for c0 in range(0, len(cds_seq) - 2, 3):
        codon_positions = [inv_pos[c0], inv_pos[c0 + 1], inv_pos[c0 + 2]]
        # Only swap contiguous codons in DNA coordinates
        if codon_positions != [codon_positions[0], codon_positions[0] + 1, codon_positions[0] + 2]:
            continue
        codon = "".join(seq[p - 1] for p in codon_positions)
        if any(ch not in CANONICAL_DNA for ch in codon):
            continue
        aa = translate_codon(codon, genetic_code=genetic_code)
        if aa in {"X", "*"}:
            continue

        touches_site = any(p in restriction_hits for p in codon_positions)
        target_codon = preferred.get(aa)
        if not target_codon or target_codon == codon:
            # If touching a restriction site and preferred matches current, pick any other syn codon
            if touches_site:
                table = get_codon_table(genetic_code)
                for alt_c, alt_aa in table.items():
                    if alt_aa == aa and alt_c != codon:
                        target_codon = alt_c
                        break
            if not target_codon or target_codon == codon:
                continue

        if codon in rare or touches_site:
            for offset, p in enumerate(codon_positions):
                seq[p - 1] = target_codon[offset]
            fixes.append(
                FixAction(
                    id=next_fix_id(),
                    mode=FixMode.CODON_REPAIR,
                    target_id=f"CODON-{(c0 // 3) + 1}",
                    position=codon_positions[0],
                    end_position=codon_positions[-1],
                    before=codon,
                    after=target_codon,
                    reason=(
                        f"Synonymous codon repair ({aa}): replaced "
                        f"{'restriction-site' if touches_site else f'rare {host_key}'} "
                        f"codon {codon} -> {target_codon}."
                    ),
                )
            )

    repaired = SequenceRecord(
        id=record.id,
        sequence="".join(seq),
        raw_sequence=record.raw_sequence,
        input_format=record.input_format,
        description=record.description,
        qualities=list(record.qualities) if record.qualities is not None else None,
        phred_offset=record.phred_offset,
        cds_intervals=list(record.cds_intervals),
        gene_name=record.gene_name,
        format_warnings=[],
    )
    return repaired, fixes


def _design_crispr_candidates(
    reference: str,
    variants: list[VariantCall],
    cds_start: int,
    cds_intervals: list[tuple[int, int]] | None,
    genetic_code: int,
) -> list[CrisprCandidate]:
    candidates: list[CrisprCandidate] = []
    ref = reference.upper()
    cds_seq, pos_map = build_cds_map(ref, cds_start=cds_start, cds_intervals=cds_intervals)
    table = get_codon_table(genetic_code)

    for v in variants:
        v_pos = v.ref_pos
        best_for_var: list[tuple[int, CrisprCandidate]] = []
        win_start = max(0, v_pos - 36)
        win_end = min(len(ref), v_pos + 36)

        # + strand SpCas9 NGG PAM at index p (0-based): spacer is ref[p-20:p], PAM is ref[p:p+3]
        for p in range(max(20, win_start), min(len(ref) - 2, win_end)):
            pam = ref[p : p + 3]
            if pam[1:3] == "GG" and all(b in CANONICAL_DNA for b in pam):
                spacer = ref[p - 20 : p]
                if len(spacer) == 20 and all(b in CANONICAL_DNA for b in spacer):
                    cut_pos = p - 3 + 1  # 3 bp upstream of PAM, 1-based
                    dist = abs(cut_pos - v_pos)
                    if dist <= 25:
                        hdr, note = _build_hdr_template(ref, v_pos, p, "+", cds_seq, pos_map, table)
                        best_for_var.append(
                            (
                                dist,
                                CrisprCandidate(
                                    variant_id=v.id,
                                    pam=pam,
                                    strand="+",
                                    spacer_20nt=spacer,
                                    cut_site_ref_pos=cut_pos,
                                    distance_to_variant=dist,
                                    hdr_template=hdr,
                                    pam_blocking_note=note,
                                ),
                            )
                        )

        # - strand SpCas9 CCN PAM at index p (0-based): spacer is revcomp(ref[p+3:p+23])
        for p in range(win_start, min(len(ref) - 22, win_end)):
            ccn = ref[p : p + 3]
            if ccn[0:2] == "CC" and all(b in CANONICAL_DNA for b in ccn):
                spacer = reverse_complement(ref[p + 3 : p + 23])
                if len(spacer) == 20 and all(b in CANONICAL_DNA for b in spacer):
                    cut_pos = p + 6 + 1  # 3 bp upstream of PAM on reverse strand
                    dist = abs(cut_pos - v_pos)
                    if dist <= 25:
                        hdr, note = _build_hdr_template(ref, v_pos, p, "-", cds_seq, pos_map, table)
                        best_for_var.append(
                            (
                                dist,
                                CrisprCandidate(
                                    variant_id=v.id,
                                    pam=reverse_complement(ccn),
                                    strand="-",
                                    spacer_20nt=spacer,
                                    cut_site_ref_pos=cut_pos,
                                    distance_to_variant=dist,
                                    hdr_template=hdr,
                                    pam_blocking_note=note,
                                ),
                            )
                        )

        best_for_var.sort(key=lambda item: item[0])
        if best_for_var:
            candidates.append(best_for_var[0][1])
    return candidates


def _build_hdr_template(
    ref: str,
    var_pos_1based: int,
    pam_idx_0based: int,
    strand: str,
    cds_seq: str,
    pos_map: dict[int, int],
    table: dict[str, str],
) -> tuple[str, str]:
    """Create a wild-type HDR template centered on the variant with a silent PAM-blocking edit."""
    half = 45
    start = max(0, (var_pos_1based - 1) - half)
    end = min(len(ref), (var_pos_1based - 1) + half + 1)
    hdr_chars = list(ref[start:end])

    # Attempt synonymous edit to the GG (or CC on '-') PAM bases
    pam_positions_1based = (
        [pam_idx_0based + 2, pam_idx_0based + 3]
        if strand == "+"
        else [pam_idx_0based + 1, pam_idx_0based + 2]
    )
    blocking_note = "Wild-type HDR template (no silent PAM-blocking codon available)."

    for p1 in pam_positions_1based:
        if p1 not in pos_map:
            continue
        c0 = pos_map[p1]
        codon_start = (c0 // 3) * 3
        if codon_start + 3 > len(cds_seq):
            continue
        orig_codon = cds_seq[codon_start : codon_start + 3]
        orig_aa = table.get(orig_codon)
        offset = c0 % 3
        for base in ("A", "C", "G", "T"):
            if base == orig_codon[offset]:
                continue
            cand_codon = orig_codon[:offset] + base + orig_codon[offset + 1 :]
            if table.get(cand_codon) == orig_aa:
                rel_idx = (p1 - 1) - start
                if 0 <= rel_idx < len(hdr_chars):
                    hdr_chars[rel_idx] = base
                    blocking_note = (
                        f"Silent PAM-blocking edit at ref pos {p1} "
                        f"({orig_codon}->{cand_codon}, preserves {orig_aa})."
                    )
                    return "".join(hdr_chars), blocking_note

    return "".join(hdr_chars), blocking_note


def _build_verification(
    pre_errors: list[SequenceError],
    post_errors: list[SequenceError],
    pre_variants: list[VariantCall],
    post_variants: list[VariantCall],
    pre_alignment: AlignmentResult | None,
    post_alignment: AlignmentResult | None,
    orf_before: ORFInfo | None,
    orf_after: ORFInfo | None,
    has_reference: bool,
) -> FixVerification:
    pre_err_n = sum(1 for e in pre_errors if e.severity != Severity.INFO)
    post_err_n = sum(1 for e in post_errors if e.severity != Severity.INFO)
    pre_high = sum(1 for v in pre_variants if v.severity in {Severity.HIGH, Severity.CRITICAL})
    post_high = sum(1 for v in post_variants if v.severity in {Severity.HIGH, Severity.CRITICAL})

    orf_broken_before = bool(
        orf_before and (not orf_before.has_start_codon or orf_before.internal_stop_positions)
    )
    orf_clean_after = bool(
        orf_after and orf_after.has_start_codon and not orf_after.internal_stop_positions
    )
    orf_restored = (orf_broken_before and orf_clean_after) or (
        not orf_broken_before and orf_clean_after
    )

    if has_reference:
        verified = (
            post_err_n <= pre_err_n and post_high == 0 and (orf_after is None or orf_clean_after)
        )
    else:
        verified = post_err_n <= pre_err_n

    id_before = pre_alignment.identity_percent if pre_alignment else None
    id_after = post_alignment.identity_percent if post_alignment else None

    parts = [
        f"Errors: {pre_err_n} -> {post_err_n}",
        f"Variants: {len(pre_variants)} -> {len(post_variants)}",
        f"High-impact variants: {pre_high} -> {post_high}",
    ]
    if id_before is not None and id_after is not None:
        parts.append(f"Reference identity: {id_before}% -> {id_after}%")

    return FixVerification(
        verified=verified,
        pre_fix_errors=pre_err_n,
        post_fix_errors=post_err_n,
        pre_fix_variants=len(pre_variants),
        post_fix_variants=len(post_variants),
        pre_fix_high_severity=pre_high,
        post_fix_high_severity=post_high,
        orf_restored=orf_restored,
        identity_before=id_before,
        identity_after=id_after,
        summary="; ".join(parts),
    )
