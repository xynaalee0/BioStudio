"""DNA translation, reverse complement, ORF detection, and amino acid annotation."""

from __future__ import annotations

from biotool.models import ORFInfo

STANDARD_CODON_TABLE: dict[str, str] = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

MITO_VERTEBRATE_OVERRIDES: dict[str, str] = {
    "AGA": "*",
    "AGG": "*",
    "ATA": "M",
    "TGA": "W",
}

GENETIC_CODES: dict[int, dict[str, str]] = {
    1: STANDARD_CODON_TABLE,
    2: {**STANDARD_CODON_TABLE, **MITO_VERTEBRATE_OVERRIDES},
}

COMPLEMENT_MAP = str.maketrans(
    "ACGTRYSWKMBDHVNUacgtryswkmbdhvnu-",
    "TGCAYRSWMKVHDBNAtgcayrswmkvhdbna-",
)

AA_3_LETTER: dict[str, str] = {
    "A": "Ala",
    "R": "Arg",
    "N": "Asn",
    "D": "Asp",
    "C": "Cys",
    "Q": "Gln",
    "E": "Glu",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "L": "Leu",
    "K": "Lys",
    "M": "Met",
    "F": "Phe",
    "P": "Pro",
    "S": "Ser",
    "T": "Thr",
    "W": "Trp",
    "Y": "Tyr",
    "V": "Val",
    "*": "Ter",
    "X": "Xaa",
}

AA_BIOCHEM_CLASS: dict[str, str] = {
    "A": "Hydrophobic",
    "V": "Hydrophobic",
    "I": "Hydrophobic",
    "L": "Hydrophobic",
    "M": "Hydrophobic",
    "F": "Hydrophobic",
    "W": "Hydrophobic",
    "P": "Hydrophobic",
    "S": "Polar",
    "T": "Polar",
    "N": "Polar",
    "Q": "Polar",
    "Y": "Polar",
    "C": "Polar",
    "K": "Basic (+)",
    "R": "Basic (+)",
    "H": "Basic (+)",
    "D": "Acidic (-)",
    "E": "Acidic (-)",
    "G": "Special (Gly)",
    "*": "Stop",
    "X": "Ambiguous",
}


def get_codon_table(genetic_code: int = 1) -> dict[str, str]:
    """Return codon-to-amino-acid table for the requested NCBI genetic code ID."""
    if genetic_code not in GENETIC_CODES:
        raise ValueError(f"Unsupported genetic code ID: {genetic_code}. Supported: 1, 2.")
    return GENETIC_CODES[genetic_code]


def reverse_complement(seq: str) -> str:
    """Return reverse complement supporting full IUPAC nucleotide codes."""
    return seq.translate(COMPLEMENT_MAP)[::-1]


def translate_codon(codon: str, genetic_code: int = 1) -> str:
    """Translate a single 3-nucleotide DNA codon (or 'X' if ambiguous)."""
    table = get_codon_table(genetic_code)
    norm = codon.upper().replace("U", "T")
    if len(norm) != 3:
        return "X"
    return table.get(norm, "X")


def translate_dna(seq: str, frame: int = 1, genetic_code: int = 1) -> str:
    """Translate DNA in reading frame 1, 2, or 3 using the selected genetic code."""
    if frame not in {1, 2, 3}:
        raise ValueError(f"Frame must be 1, 2, or 3; got {frame}.")
    norm = seq.upper().replace("U", "T")
    offset = frame - 1
    table = get_codon_table(genetic_code)
    aas: list[str] = []
    for idx in range(offset, len(norm) - 2, 3):
        codon = norm[idx : idx + 3]
        aas.append(table.get(codon, "X"))
    return "".join(aas)


def aa_1_to_3(aa: str) -> str:
    """Convert single-letter amino acid code to 3-letter HGVS symbol."""
    return AA_3_LETTER.get(aa.upper(), "Xaa")


def classify_aa_substitution(ref_aa: str, alt_aa: str) -> str:
    """Describe biochemical shift between reference and alternate amino acids."""
    r = ref_aa.upper()
    a = alt_aa.upper()
    if r == a:
        return "Synonymous"
    if a == "*":
        return "Truncation (Stop gained)"
    if r == "*":
        return "Readthrough (Stop lost)"
    cls_r = AA_BIOCHEM_CLASS.get(r, "Unknown")
    cls_a = AA_BIOCHEM_CLASS.get(a, "Unknown")
    if cls_r == cls_a:
        return f"Conservative ({cls_r} -> {cls_a})"
    return f"Radical ({cls_r} -> {cls_a})"


def find_primary_orf(
    seq: str,
    forced_frame: int | None = None,
    cds_intervals: list[tuple[int, int]] | None = None,
    genetic_code: int = 1,
) -> ORFInfo:
    """Analyze the primary coding frame for start/stop integrity and internal stops."""
    norm = seq.upper().replace("U", "T")

    if cds_intervals:
        spliced = "".join(norm[s - 1 : e] for s, e in cds_intervals if 1 <= s <= e <= len(norm))
        start_pos = cds_intervals[0][0]
        end_pos = cds_intervals[-1][1]
        protein = translate_dna(spliced, frame=1, genetic_code=genetic_code)
        internal_stops = [i + 1 for i, aa in enumerate(protein[:-1]) if aa == "*"]
        return ORFInfo(
            frame=1,
            start_pos=start_pos,
            end_pos=end_pos,
            protein=protein,
            has_start_codon=spliced[:3] == "ATG",
            has_terminal_stop=protein.endswith("*"),
            internal_stop_positions=internal_stops,
        )

    if forced_frame is not None:
        protein = translate_dna(norm, frame=forced_frame, genetic_code=genetic_code)
        offset = forced_frame - 1
        usable_bases = (len(norm) - offset) // 3 * 3
        end_pos = offset + usable_bases if usable_bases > 0 else len(norm)
        internal_stops = [i + 1 for i, aa in enumerate(protein[:-1]) if aa == "*"]
        return ORFInfo(
            frame=forced_frame,
            start_pos=forced_frame,
            end_pos=end_pos,
            protein=protein,
            has_start_codon=norm[offset : offset + 3] == "ATG",
            has_terminal_stop=protein.endswith("*"),
            internal_stop_positions=internal_stops,
        )

    # Auto-detect best forward reading frame: prefer intact ATG ORF, else fewest internal stops
    best_score: tuple[int, int, int] = (-1, -1, -1)
    best_orf: ORFInfo | None = None
    for frame in (1, 2, 3):
        offset = frame - 1
        sub = norm[offset:]
        protein = translate_dna(norm, frame=frame, genetic_code=genetic_code)
        atg_idx = sub.find("ATG")
        # Scan codon-aligned ATG occurrences in this frame
        longest_intact = 0
        intact_start = frame
        intact_end = frame
        intact_prot = ""
        intact_has_stop = False
        for pos in range(0, len(sub) - 2, 3):
            if sub[pos : pos + 3] == "ATG":
                aa_start = pos // 3
                stop_rel = protein.find("*", aa_start)
                if stop_rel != -1:
                    span_aa = stop_rel - aa_start + 1
                    if span_aa > longest_intact:
                        longest_intact = span_aa
                        intact_start = offset + pos + 1
                        intact_end = offset + (stop_rel + 1) * 3
                        intact_prot = protein[aa_start : stop_rel + 1]
                        intact_has_stop = True
                else:
                    span_aa = len(protein) - aa_start
                    if span_aa > longest_intact:
                        longest_intact = span_aa
                        intact_start = offset + pos + 1
                        intact_end = offset + len(protein) * 3
                        intact_prot = protein[aa_start:]
                        intact_has_stop = False

        if longest_intact > 0:
            score = (2 if intact_has_stop else 1, longest_intact, -frame)
            candidate = ORFInfo(
                frame=frame,
                start_pos=intact_start,
                end_pos=intact_end,
                protein=intact_prot,
                has_start_codon=True,
                has_terminal_stop=intact_has_stop,
                internal_stop_positions=[],
            )
        else:
            internal_stops = [i + 1 for i, aa in enumerate(protein[:-1]) if aa == "*"]
            usable = (len(norm) - offset) // 3 * 3
            score = (0, -len(internal_stops), len(protein) - (0 if atg_idx == -1 else 0))
            candidate = ORFInfo(
                frame=frame,
                start_pos=frame,
                end_pos=offset + usable if usable > 0 else len(norm),
                protein=protein,
                has_start_codon=False,
                has_terminal_stop=protein.endswith("*"),
                internal_stop_positions=internal_stops,
            )

        if score > best_score:
            best_score = score
            best_orf = candidate

    assert best_orf is not None
    return best_orf
