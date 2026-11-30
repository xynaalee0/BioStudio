"""Sequence parsers for Raw DNA, FASTA, FASTQ, and GenBank inputs."""

from __future__ import annotations

import re
from pathlib import Path

from biotool.models import InputFormat, SequenceRecord


class ParseError(ValueError):
    """Raised when a sequence input cannot be parsed cleanly."""


def detect_format(text: str) -> InputFormat:
    """Detect sequence format from non-empty text content."""
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise ParseError("Input sequence is empty.")

    first = lines[0]
    if first.startswith("LOCUS "):
        return InputFormat.GENBANK
    if first.startswith(">"):
        return InputFormat.FASTA
    if first.startswith("@") and len(lines) >= 4 and lines[2].startswith("+"):
        return InputFormat.FASTQ
    return InputFormat.RAW


def parse_file(
    path: str | Path,
    default_id: str | None = None,
    format_hint: InputFormat | None = None,
) -> list[SequenceRecord]:
    """Read a sequence file from disk and parse all contained records."""
    file_path = Path(path)
    if not file_path.exists():
        raise ParseError(f"Sequence file not found: {file_path}")
    text = file_path.read_text(encoding="utf-8")
    fallback_id = default_id or file_path.stem or "sample_1"
    return parse_input(text, default_id=fallback_id, format_hint=format_hint)


def parse_input(
    text: str | Path,
    default_id: str = "sample_1",
    format_hint: InputFormat | None = None,
) -> list[SequenceRecord]:
    """Parse raw text or a Path into one or more normalized SequenceRecord objects."""
    if isinstance(text, Path):
        return parse_file(text, default_id=default_id, format_hint=format_hint)

    if not text or not text.strip():
        raise ParseError("Input sequence is empty.")

    fmt = format_hint or detect_format(text)
    if fmt == InputFormat.FASTA:
        return _parse_fasta(text)
    if fmt == InputFormat.FASTQ:
        return _parse_fastq(text)
    if fmt == InputFormat.GENBANK:
        return _parse_genbank(text, default_id=default_id)
    return [_parse_raw(text, default_id=default_id)]


def _normalize_raw_text(raw: str) -> tuple[str, list[str]]:
    warnings: list[str] = []
    if any(ch.isspace() for ch in raw):
        warnings.append("Normalized internal whitespace/line breaks from input sequence.")
    if any(ch.islower() for ch in raw):
        warnings.append("Normalized lowercase nucleotides to uppercase.")
    cleaned = re.sub(r"\s+", "", raw).upper()
    return cleaned, warnings


def _parse_raw(text: str, default_id: str) -> SequenceRecord:
    raw = text.strip()
    seq, warnings = _normalize_raw_text(raw)
    if not seq:
        raise ParseError("Input sequence is empty.")
    return SequenceRecord(
        id=default_id,
        sequence=seq,
        raw_sequence=raw,
        input_format=InputFormat.RAW,
        format_warnings=warnings,
    )


def _parse_fasta(text: str) -> list[SequenceRecord]:
    records: list[SequenceRecord] = []
    current_id: str | None = None
    current_desc = ""
    current_warnings: list[str] = []
    raw_lines: list[str] = []

    def flush() -> None:
        if current_id is None:
            return
        raw_seq = "\n".join(raw_lines).strip()
        if not raw_seq:
            raise ParseError(f"FASTA record '{current_id}' has an empty sequence.")
        seq, warnings = _normalize_raw_text(raw_seq)
        records.append(
            SequenceRecord(
                id=current_id,
                description=current_desc,
                sequence=seq,
                raw_sequence=raw_seq,
                input_format=InputFormat.FASTA,
                format_warnings=[*current_warnings, *warnings],
            )
        )

    seen_ids: set[str] = set()
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(">"):
            flush()
            header = stripped[1:].strip()
            if not header:
                raise ParseError("Encountered FASTA header '>' with no sequence identifier.")
            parts = header.split(maxsplit=1)
            current_id = parts[0]
            current_warnings = (
                [f"Duplicate FASTA record ID detected: {current_id}"]
                if current_id in seen_ids
                else []
            )
            seen_ids.add(current_id)
            current_desc = parts[1] if len(parts) > 1 else ""
            raw_lines = []
        else:
            if current_id is None:
                raise ParseError("Sequence data appeared before the first FASTA header.")
            raw_lines.append(stripped)

    flush()
    if not records:
        raise ParseError("No FASTA records found.")
    return records


def _detect_phred_offset(qual_strings: list[str]) -> int:
    ords = [ord(ch) for q in qual_strings for ch in q]
    if not ords:
        return 33
    min_ord, max_ord = min(ords), max(ords)
    if min_ord < 59:
        return 33
    if max_ord > 75:
        return 64
    return 33


def _parse_fastq(text: str) -> list[SequenceRecord]:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if len(lines) % 4 != 0:
        raise ParseError(
            f"Malformed FASTQ input: expected blocks of 4 lines, got {len(lines)} non-empty lines."
        )

    blocks: list[tuple[str, str, str, str]] = []
    for idx in range(0, len(lines), 4):
        header, seq_raw, plus, qual_raw = lines[idx : idx + 4]
        if not header.startswith("@"):
            raise ParseError(f"Malformed FASTQ header at line {idx + 1}: expected '@'.")
        if not plus.startswith("+"):
            raise ParseError(f"Malformed FASTQ separator at line {idx + 3}: expected '+'.")
        header_body = header[1:].strip()
        if not header_body:
            raise ParseError(f"FASTQ record at line {idx + 1} has an empty identifier.")
        parts = header_body.split(maxsplit=1)
        seq_id = parts[0]
        seq_clean = re.sub(r"\s+", "", seq_raw).upper()
        if len(seq_clean) != len(qual_raw):
            raise ParseError(
                f"FASTQ sequence/quality length mismatch for '{seq_id}': "
                f"{len(seq_clean)} != {len(qual_raw)}"
            )
        blocks.append((header_body, seq_raw, qual_raw, seq_clean))

    offset = _detect_phred_offset([b[2] for b in blocks])
    records: list[SequenceRecord] = []
    for header_body, seq_raw, qual_raw, seq_clean in blocks:
        parts = header_body.split(maxsplit=1)
        seq_id = parts[0]
        desc = parts[1] if len(parts) > 1 else ""
        quals = [ord(ch) - offset for ch in qual_raw]
        if any(q < 0 or q > 93 for q in quals):
            raise ParseError(
                f"FASTQ quality values out of valid Phred+{offset} range for '{seq_id}'."
            )
        warnings: list[str] = []
        if any(ch.islower() for ch in seq_raw):
            warnings.append("Normalized lowercase nucleotides to uppercase.")
        records.append(
            SequenceRecord(
                id=seq_id,
                description=desc,
                sequence=seq_clean,
                raw_sequence=seq_raw,
                input_format=InputFormat.FASTQ,
                qualities=quals,
                phred_offset=offset,
                format_warnings=warnings,
            )
        )
    return records


def _parse_genbank(text: str, default_id: str) -> list[SequenceRecord]:
    locus_match = re.search(r"^LOCUS\s+(\S+)", text, flags=re.MULTILINE)
    seq_id = locus_match.group(1) if locus_match else default_id

    def_match = re.search(
        r"^DEFINITION\s+(.+?)(?=\n[A-Z]+\s|\Z)",
        text,
        flags=re.MULTILINE | re.DOTALL,
    )
    description = re.sub(r"\s+", " ", def_match.group(1)).strip() if def_match else ""

    warnings: list[str] = []
    cds_intervals: list[tuple[int, int]] = []
    cds_match = re.search(r"^\s+CDS\s+([^\n]+)", text, flags=re.MULTILINE)
    if cds_match:
        loc_expr = cds_match.group(1).strip()
        if "complement" in loc_expr:
            warnings.append(
                "GenBank CDS uses complement(); coordinates extracted as forward intervals."
            )
        for start_str, end_str in re.findall(r"(\d+)\.\.(\d+)", loc_expr):
            cds_intervals.append((int(start_str), int(end_str)))

    gene_match = re.search(r'/gene="([^"]+)"', text)
    gene_name = gene_match.group(1) if gene_match else None

    origin_match = re.search(r"^ORIGIN\s*\n(.*?)(?:^//|\Z)", text, flags=re.MULTILINE | re.DOTALL)
    if not origin_match:
        raise ParseError(f"GenBank record '{seq_id}' is missing an ORIGIN sequence block.")

    raw_origin = origin_match.group(1).strip()
    seq = re.sub(r"[\s0-9]+", "", raw_origin).upper()
    if not seq:
        raise ParseError(f"GenBank record '{seq_id}' has an empty ORIGIN sequence.")

    return [
        SequenceRecord(
            id=seq_id,
            description=description,
            sequence=seq,
            raw_sequence=raw_origin,
            input_format=InputFormat.GENBANK,
            cds_intervals=cds_intervals,
            gene_name=gene_name,
            format_warnings=warnings,
        )
    ]
