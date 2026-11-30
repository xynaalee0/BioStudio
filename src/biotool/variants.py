"""Variant extraction and coding/protein consequence annotation from DNA alignments."""

from __future__ import annotations

from biotool.aligner import align_sequences
from biotool.models import (
    AlignmentResult,
    ConsequenceType,
    Severity,
    VariantCall,
    VariantType,
)
from biotool.translation import (
    aa_1_to_3,
    classify_aa_substitution,
    translate_codon,
    translate_dna,
)


def build_cds_map(
    ref: str,
    cds_start: int = 1,
    cds_intervals: list[tuple[int, int]] | None = None,
) -> tuple[str, dict[int, int]]:
    """Return spliced CDS sequence and 1-based ref_pos -> 0-based CDS index mapping."""
    ref_u = ref.upper()
    intervals = cds_intervals if cds_intervals else [(max(1, cds_start), len(ref_u))]
    cds_chars: list[str] = []
    pos_map: dict[int, int] = {}
    idx = 0
    for start, end in intervals:
        s = max(1, start)
        e = min(len(ref_u), end)
        for ref_pos in range(s, e + 1):
            pos_map[ref_pos] = idx
            cds_chars.append(ref_u[ref_pos - 1])
            idx += 1
    return "".join(cds_chars), pos_map


def call_variants(
    ref: str,
    query: str,
    alignment: AlignmentResult | None = None,
    cds_start: int = 1,
    cds_intervals: list[tuple[int, int]] | None = None,
    genetic_code: int = 1,
) -> list[VariantCall]:
    """Extract and annotate DNA variants between reference and query sequences."""
    ref_u = ref.upper()
    query_u = query.upper()
    aln = alignment or align_sequences(ref_u, query_u)
    cds_seq, cds_map = build_cds_map(ref_u, cds_start=cds_start, cds_intervals=cds_intervals)

    raw_events = _extract_alignment_events(aln.aligned_ref, aln.aligned_query)
    variants: list[VariantCall] = []

    for idx, (vtype, ref_pos, query_pos, ref_allele, alt_allele) in enumerate(raw_events, start=1):
        vid = f"VAR-{idx:03d}"
        variants.append(
            _annotate_event(
                vid=vid,
                vtype=vtype,
                ref_pos=ref_pos,
                query_pos=query_pos,
                ref_allele=ref_allele,
                alt_allele=alt_allele,
                cds_seq=cds_seq,
                cds_map=cds_map,
                genetic_code=genetic_code,
            )
        )
    return variants


def _extract_alignment_events(
    aligned_ref: str,
    aligned_query: str,
) -> list[tuple[VariantType, int, int, str, str]]:
    """Group non-matching alignment columns into SNV, MNV, Insertion, Deletion, or Complex."""
    events: list[tuple[VariantType, int, int, str, str]] = []
    n = len(aligned_ref)
    col = 0
    r_pos = 0
    q_pos = 0

    while col < n:
        r_ch = aligned_ref[col]
        q_ch = aligned_query[col]
        if r_ch == q_ch and r_ch != "-":
            r_pos += 1
            q_pos += 1
            col += 1
            continue

        # Collect contiguous differing columns
        anchor_r = r_pos
        anchor_q = q_pos
        start_r: int | None = None
        start_q: int | None = None
        ref_buf: list[str] = []
        alt_buf: list[str] = []

        while col < n:
            rc = aligned_ref[col]
            qc = aligned_query[col]
            if rc == qc and rc != "-":
                break
            if rc != "-":
                r_pos += 1
                if start_r is None:
                    start_r = r_pos
                ref_buf.append(rc)
            if qc != "-":
                q_pos += 1
                if start_q is None:
                    start_q = q_pos
                alt_buf.append(qc)
            col += 1

        ref_allele = "".join(ref_buf)
        alt_allele = "".join(alt_buf)

        if ref_allele and alt_allele:
            vtype = (
                VariantType.SNV
                if len(ref_allele) == 1 and len(alt_allele) == 1
                else (
                    VariantType.MNV
                    if len(ref_allele) == len(alt_allele)
                    else VariantType.COMPLEX
                )
            )
            events.append(
                (
                    vtype,
                    start_r or max(1, anchor_r),
                    start_q or max(1, anchor_q),
                    ref_allele,
                    alt_allele,
                )
            )
        elif ref_allele and not alt_allele:
            events.append(
                (
                    VariantType.DELETION,
                    start_r or max(1, anchor_r),
                    max(1, anchor_q),
                    ref_allele,
                    "",
                )
            )
        else:
            events.append(
                (
                    VariantType.INSERTION,
                    max(1, anchor_r),
                    start_q or max(1, anchor_q),
                    "",
                    alt_allele,
                )
            )
    return events


def _annotate_event(
    vid: str,
    vtype: VariantType,
    ref_pos: int,
    query_pos: int,
    ref_allele: str,
    alt_allele: str,
    cds_seq: str,
    cds_map: dict[int, int],
    genetic_code: int,
) -> VariantCall:
    if vtype == VariantType.INSERTION:
        # Insertion occurs after ref_pos (between ref_pos and ref_pos + 1)
        left_in = ref_pos in cds_map
        right_in = (ref_pos + 1) in cds_map
        in_cds = left_in and right_in
    else:
        end_pos = ref_pos + max(1, len(ref_allele)) - 1
        in_cds = ref_pos in cds_map and end_pos in cds_map

    if not in_cds:
        hgvs_c = _format_hgvs_dna(vtype, ref_pos, ref_allele, alt_allele, prefix="n.")
        return VariantCall(
            id=vid,
            variant_type=vtype,
            ref_pos=ref_pos,
            query_pos=query_pos,
            ref_allele=ref_allele or "-",
            alt_allele=alt_allele or "-",
            consequence=ConsequenceType.NON_CODING,
            severity=Severity.LOW,
            hgvs_c=hgvs_c,
            hgvs_p="p.?",
            in_cds=False,
            notes="Outside coding sequence (non-coding / UTR / flank).",
        )

    c_start = cds_map[ref_pos] + 1
    hgvs_c = _format_hgvs_dna(vtype, c_start, ref_allele, alt_allele, prefix="c.")

    if any(ch not in "ACGT" for ch in alt_allele):
        return VariantCall(
            id=vid,
            variant_type=vtype,
            ref_pos=ref_pos,
            query_pos=query_pos,
            ref_allele=ref_allele or "-",
            alt_allele=alt_allele or "-",
            consequence=ConsequenceType.NON_CODING,
            severity=Severity.MODERATE,
            hgvs_c=hgvs_c,
            hgvs_p="p.?",
            in_cds=True,
            notes="Alternate allele contains ambiguous IUPAC nucleotide; QC imputation advised.",
        )

    c0 = c_start - 1  # 0-based CDS index
    codon_idx = (c0 // 3) + 1
    codon_start = (c0 // 3) * 3

    if vtype == VariantType.SNV and codon_start + 3 <= len(cds_seq):
        ref_codon = cds_seq[codon_start : codon_start + 3]
        offset = c0 % 3
        alt_codon = ref_codon[:offset] + alt_allele + ref_codon[offset + 1 :]
        ref_aa = translate_codon(ref_codon, genetic_code=genetic_code)
        alt_aa = translate_codon(alt_codon, genetic_code=genetic_code)
        ref_3 = aa_1_to_3(ref_aa)
        alt_3 = aa_1_to_3(alt_aa)

        if codon_idx == 1 and ref_aa == "M" and alt_aa != "M":
            consequence = ConsequenceType.START_LOSS
            severity = Severity.HIGH
            hgvs_p = "p.Met1?"
        elif ref_aa == "*" and alt_aa != "*":
            consequence = ConsequenceType.STOP_LOSS
            severity = Severity.HIGH
            hgvs_p = f"p.Ter{codon_idx}{alt_3}ext*?"
        elif alt_aa == "*" and ref_aa != "*":
            consequence = ConsequenceType.NONSENSE
            severity = Severity.HIGH
            hgvs_p = f"p.{ref_3}{codon_idx}*"
        elif ref_aa == alt_aa:
            consequence = ConsequenceType.SYNONYMOUS
            severity = Severity.LOW
            hgvs_p = f"p.{ref_3}{codon_idx}="
        else:
            consequence = ConsequenceType.MISSENSE
            severity = Severity.MODERATE
            hgvs_p = f"p.{ref_3}{codon_idx}{alt_3}"

        return VariantCall(
            id=vid,
            variant_type=vtype,
            ref_pos=ref_pos,
            query_pos=query_pos,
            ref_allele=ref_allele,
            alt_allele=alt_allele,
            consequence=consequence,
            severity=severity,
            hgvs_c=hgvs_c,
            hgvs_p=hgvs_p,
            codon_change=f"{ref_codon}>{alt_codon}",
            aa_change=f"{ref_aa}>{alt_aa}",
            biochemical_shift=classify_aa_substitution(ref_aa, alt_aa),
            codon_index=codon_idx,
            in_cds=True,
        )

    if vtype in {VariantType.INSERTION, VariantType.DELETION}:
        indel_len = len(alt_allele) if vtype == VariantType.INSERTION else len(ref_allele)
        if indel_len % 3 != 0:
            mutated_cds = (
                cds_seq[:c0 + 1] + alt_allele + cds_seq[c0 + 1 :]
                if vtype == VariantType.INSERTION
                else cds_seq[:c0] + cds_seq[c0 + indel_len :]
            )
            ref_codon = cds_seq[codon_start : codon_start + 3]
            ref_aa = (
                translate_codon(ref_codon, genetic_code=genetic_code)
                if len(ref_codon) == 3
                else "X"
            )
            tail_prot = translate_dna(mutated_cds[codon_start:], frame=1, genetic_code=genetic_code)
            alt_aa = tail_prot[0] if tail_prot else "X"
            stop_idx = tail_prot.find("*")
            fs_suffix = f"fs*{stop_idx + 1}" if stop_idx != -1 else "fs"
            hgvs_p = f"p.{aa_1_to_3(ref_aa)}{codon_idx}{aa_1_to_3(alt_aa)}{fs_suffix}"
            return VariantCall(
                id=vid,
                variant_type=vtype,
                ref_pos=ref_pos,
                query_pos=query_pos,
                ref_allele=ref_allele or "-",
                alt_allele=alt_allele or "-",
                consequence=ConsequenceType.FRAMESHIFT,
                severity=Severity.HIGH,
                hgvs_c=hgvs_c,
                hgvs_p=hgvs_p,
                aa_change=f"{ref_aa}>{alt_aa} (frameshift)",
                biochemical_shift="Frameshift disruption",
                codon_index=codon_idx,
                in_cds=True,
            )

        consequence = (
            ConsequenceType.INFRAME_INSERTION
            if vtype == VariantType.INSERTION
            else ConsequenceType.INFRAME_DELETION
        )
        suffix = (
            f"ins{translate_dna(alt_allele, 1, genetic_code)}"
            if vtype == VariantType.INSERTION
            else "del"
        )
        ref_codon = cds_seq[codon_start : codon_start + 3]
        ref_aa = (
            translate_codon(ref_codon, genetic_code=genetic_code)
            if len(ref_codon) == 3
            else "X"
        )
        return VariantCall(
            id=vid,
            variant_type=vtype,
            ref_pos=ref_pos,
            query_pos=query_pos,
            ref_allele=ref_allele or "-",
            alt_allele=alt_allele or "-",
            consequence=consequence,
            severity=Severity.MODERATE,
            hgvs_c=hgvs_c,
            hgvs_p=f"p.{aa_1_to_3(ref_aa)}{codon_idx}{suffix}",
            biochemical_shift="In-frame length change",
            codon_index=codon_idx,
            in_cds=True,
        )

    # MNV or COMPLEX in CDS
    end_c0 = c0 + len(ref_allele) - 1
    span_start = (c0 // 3) * 3
    span_end = min(len(cds_seq), ((end_c0 // 3) + 1) * 3)
    ref_prot = translate_dna(cds_seq[span_start:span_end], frame=1, genetic_code=genetic_code)
    mut_seg = cds_seq[span_start:c0] + alt_allele + cds_seq[end_c0 + 1 : span_end]
    alt_prot = translate_dna(mut_seg, frame=1, genetic_code=genetic_code)

    if len(ref_allele) != len(alt_allele) and abs(len(ref_allele) - len(alt_allele)) % 3 != 0:
        consequence = ConsequenceType.FRAMESHIFT
        severity = Severity.HIGH
    elif "*" in alt_prot and "*" not in ref_prot:
        consequence = ConsequenceType.NONSENSE
        severity = Severity.HIGH
    elif ref_prot == alt_prot:
        consequence = ConsequenceType.SYNONYMOUS
        severity = Severity.LOW
    else:
        consequence = ConsequenceType.MISSENSE
        severity = Severity.MODERATE

    return VariantCall(
        id=vid,
        variant_type=vtype,
        ref_pos=ref_pos,
        query_pos=query_pos,
        ref_allele=ref_allele or "-",
        alt_allele=alt_allele or "-",
        consequence=consequence,
        severity=severity,
        hgvs_c=hgvs_c,
        hgvs_p=f"p.{codon_idx}_{codon_idx + max(0, len(ref_prot) - 1)}delins{alt_prot or '?'}",
        aa_change=f"{ref_prot}>{alt_prot}",
        biochemical_shift="Multi-nucleotide / complex substitution",
        codon_index=codon_idx,
        in_cds=True,
    )


def _format_hgvs_dna(
    vtype: VariantType,
    pos: int,
    ref_allele: str,
    alt_allele: str,
    prefix: str = "c.",
) -> str:
    if vtype == VariantType.SNV:
        return f"{prefix}{pos}{ref_allele}>{alt_allele}"
    if vtype == VariantType.DELETION:
        if len(ref_allele) == 1:
            return f"{prefix}{pos}del"
        return f"{prefix}{pos}_{pos + len(ref_allele) - 1}del"
    if vtype == VariantType.INSERTION:
        return f"{prefix}{pos}_{pos + 1}ins{alt_allele}"
    end_pos = pos + max(1, len(ref_allele)) - 1
    if pos == end_pos:
        return f"{prefix}{pos}delins{alt_allele}"
    return f"{prefix}{pos}_{end_pos}delins{alt_allele}"
