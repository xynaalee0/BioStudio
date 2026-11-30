"""Standard biological and machine-readable report exporters (VCF, JSON, CSV, FASTA, FASTQ)."""

from __future__ import annotations

import csv
import io
import json

from biotool.models import AnalysisReport, VariantType


def export_json(report: AnalysisReport) -> str:
    """Serialize an AnalysisReport to formatted JSON."""
    return json.dumps(report.to_dict(), indent=2)


def export_csv(report: AnalysisReport) -> str:
    """Export variant calls and annotations to RFC-4180 CSV."""
    buf = io.StringIO()
    fieldnames = [
        "id",
        "variant_type",
        "ref_pos",
        "query_pos",
        "ref_allele",
        "alt_allele",
        "consequence",
        "severity",
        "hgvs_c",
        "hgvs_p",
        "codon_change",
        "aa_change",
        "biochemical_shift",
        "fix_status",
        "notes",
    ]
    writer = csv.DictWriter(buf, fieldnames=fieldnames)
    writer.writeheader()
    for v in report.variants:
        writer.writerow(
            {
                "id": v.id,
                "variant_type": v.variant_type.value,
                "ref_pos": v.ref_pos,
                "query_pos": v.query_pos,
                "ref_allele": v.ref_allele,
                "alt_allele": v.alt_allele,
                "consequence": v.consequence.value,
                "severity": v.severity.value,
                "hgvs_c": v.hgvs_c,
                "hgvs_p": v.hgvs_p,
                "codon_change": v.codon_change,
                "aa_change": v.aa_change,
                "biochemical_shift": v.biochemical_shift,
                "fix_status": v.fix_status,
                "notes": v.notes,
            }
        )
    return buf.getvalue()


def export_vcf(report: AnalysisReport) -> str:
    """Export variant calls as standard VCF v4.2 text."""
    chrom = report.reference_id or "REF"
    ref_seq = report.reference_sequence or ""

    lines = [
        "##fileformat=VCFv4.2",
        "##source=BioTool-v0.1.0",
        f"##reference={chrom}",
        '##INFO=<ID=VT,Number=1,Type=String,Description="Variant type">',
        '##INFO=<ID=CONSQ,Number=1,Type=String,Description="Coding consequence">',
        '##INFO=<ID=SEV,Number=1,Type=String,Description="Impact severity">',
        '##INFO=<ID=HGVSC,Number=1,Type=String,Description="HGVS coding/DNA notation">',
        '##INFO=<ID=HGVSP,Number=1,Type=String,Description="HGVS protein notation">',
        '##INFO=<ID=FIX,Number=1,Type=String,Description="BioTool fix status">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]

    for v in report.variants:
        pos = v.ref_pos
        ref_a = v.ref_allele
        alt_a = v.alt_allele

        # VCF requires non-empty anchor nucleotide for insertions & deletions
        if v.variant_type == VariantType.INSERTION:
            anchor = ref_seq[pos - 1] if ref_seq and 1 <= pos <= len(ref_seq) else "N"
            ref_a = anchor
            alt_a = f"{anchor}{alt_a.lstrip('-')}"
        elif v.variant_type == VariantType.DELETION:
            if pos > 1 and ref_seq and pos - 2 < len(ref_seq):
                anchor = ref_seq[pos - 2]
                pos = pos - 1
                ref_a = f"{anchor}{ref_a.lstrip('-')}"
                alt_a = anchor
            else:
                trail_idx = pos + len(ref_a) - 1
                trail = ref_seq[trail_idx] if ref_seq and trail_idx < len(ref_seq) else "N"
                ref_a = f"{ref_a.lstrip('-')}{trail}"
                alt_a = trail

        info = ";".join(
            [
                f"VT={v.variant_type.value}",
                f"CONSQ={v.consequence.value}",
                f"SEV={v.severity.value}",
                f"HGVSC={v.hgvs_c}",
                f"HGVSP={v.hgvs_p}",
                f"FIX={v.fix_status}",
            ]
        )
        lines.append(f"{chrom}\t{pos}\t{v.id}\t{ref_a}\t{alt_a}\t.\tPASS\t{info}")

    return "\n".join(lines) + "\n"


def export_fasta(
    sequence: str,
    seq_id: str,
    description: str = "",
    line_width: int = 70,
) -> str:
    """Format a DNA sequence as wrapped FASTA."""
    header = f">{seq_id} {description}".strip() if description else f">{seq_id}"
    wrapped = [sequence[i : i + line_width] for i in range(0, len(sequence), line_width)]
    body = "\n".join(wrapped) if wrapped else ""
    return f"{header}\n{body}\n"


def export_fastq(
    seq_id: str,
    sequence: str,
    qualities: list[int] | None = None,
    description: str = "",
    phred_offset: int = 33,
) -> str:
    """Format a DNA sequence and Phred scores as FASTQ."""
    header = f"@{seq_id} {description}".strip() if description else f"@{seq_id}"
    quals = qualities if qualities and len(qualities) == len(sequence) else [35] * len(sequence)
    qual_str = "".join(chr(max(0, min(93, q)) + phred_offset) for q in quals)
    return f"{header}\n{sequence}\n+\n{qual_str}\n"
