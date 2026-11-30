"""Typed domain models for BioTool sequence analysis, error detection, repair, and reporting."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import StrEnum
from typing import Any


class InputFormat(StrEnum):
    RAW = "raw"
    FASTA = "fasta"
    FASTQ = "fastq"
    GENBANK = "genbank"


class Severity(StrEnum):
    CRITICAL = "CRITICAL"
    HIGH = "HIGH"
    MODERATE = "MODERATE"
    LOW = "LOW"
    INFO = "INFO"


class ErrorCategory(StrEnum):
    INVALID_CHARACTER = "INVALID_CHARACTER"
    RNA_BASE_IN_DNA = "RNA_BASE_IN_DNA"
    AMBIGUOUS_BASE = "AMBIGUOUS_BASE"
    LOW_QUALITY_BASE = "LOW_QUALITY_BASE"
    LOW_QUALITY_TAIL = "LOW_QUALITY_TAIL"
    ADAPTER_CONTAMINATION = "ADAPTER_CONTAMINATION"
    HOMOPOLYMER_ANOMALY = "HOMOPOLYMER_ANOMALY"
    FORMAT_WARNING = "FORMAT_WARNING"
    ORF_DISRUPTION = "ORF_DISRUPTION"


class VariantType(StrEnum):
    SNV = "SNV"
    MNV = "MNV"
    INSERTION = "INSERTION"
    DELETION = "DELETION"
    COMPLEX = "COMPLEX"


class ConsequenceType(StrEnum):
    SYNONYMOUS = "SYNONYMOUS"
    MISSENSE = "MISSENSE"
    NONSENSE = "NONSENSE"
    FRAMESHIFT = "FRAMESHIFT"
    INFRAME_INSERTION = "INFRAME_INSERTION"
    INFRAME_DELETION = "INFRAME_DELETION"
    START_LOSS = "START_LOSS"
    STOP_LOSS = "STOP_LOSS"
    NON_CODING = "NON_CODING"


class FixMode(StrEnum):
    QC_CLEAN = "qc_clean"
    REVERT_VARIANTS = "revert_variants"
    CODON_REPAIR = "codon_repair"
    CRISPR_DESIGN = "crispr_design"


@dataclass(slots=True)
class SequenceRecord:
    id: str
    sequence: str
    raw_sequence: str
    input_format: InputFormat
    description: str = ""
    qualities: list[int] | None = None
    phred_offset: int | None = None
    cds_intervals: list[tuple[int, int]] = field(default_factory=list)
    gene_name: str | None = None
    format_warnings: list[str] = field(default_factory=list)


@dataclass(slots=True)
class QualitySummary:
    length: int
    gc_percent: float
    ambiguous_count: int
    ambiguous_percent: float
    invalid_char_count: int
    mean_phred: float | None = None
    min_phred: int | None = None
    low_quality_count: int = 0
    qc_status: str = "PASS"


@dataclass(slots=True)
class SequenceError:
    id: str
    category: ErrorCategory
    severity: Severity
    position: int
    end_position: int
    length: int
    bases: str
    message: str
    auto_fixable: bool = True
    suggested_fix: str = ""


@dataclass(slots=True)
class AlignmentResult:
    aligned_ref: str
    aligned_query: str
    cigar: str
    identity_percent: float
    matches: int
    mismatches: int
    insertions: int
    deletions: int
    score: int


@dataclass(slots=True)
class VariantCall:
    id: str
    variant_type: VariantType
    ref_pos: int
    query_pos: int
    ref_allele: str
    alt_allele: str
    consequence: ConsequenceType
    severity: Severity
    hgvs_c: str
    hgvs_p: str
    codon_change: str = ""
    aa_change: str = ""
    biochemical_shift: str = ""
    codon_index: int | None = None
    in_cds: bool = True
    fix_status: str = "UNFIXED"
    notes: str = ""


@dataclass(slots=True)
class FixAction:
    id: str
    mode: FixMode
    target_id: str
    position: int
    end_position: int
    before: str
    after: str
    reason: str
    applied: bool = True


@dataclass(slots=True)
class CrisprCandidate:
    variant_id: str
    pam: str
    strand: str
    spacer_20nt: str
    cut_site_ref_pos: int
    distance_to_variant: int
    hdr_template: str
    pam_blocking_note: str


@dataclass(slots=True)
class ORFInfo:
    frame: int
    start_pos: int
    end_pos: int
    protein: str
    has_start_codon: bool
    has_terminal_stop: bool
    internal_stop_positions: list[int] = field(default_factory=list)


@dataclass(slots=True)
class FixVerification:
    verified: bool
    pre_fix_errors: int
    post_fix_errors: int
    pre_fix_variants: int
    post_fix_variants: int
    pre_fix_high_severity: int
    post_fix_high_severity: int
    orf_restored: bool
    identity_before: float | None = None
    identity_after: float | None = None
    summary: str = ""


@dataclass(slots=True)
class AnalysisReport:
    sample_id: str
    reference_id: str | None
    generated_at: str
    original_sequence: str
    fixed_sequence: str
    reference_sequence: str | None
    quality_summary: QualitySummary
    fixed_quality_summary: QualitySummary | None = None
    errors: list[SequenceError] = field(default_factory=list)
    post_fix_errors: list[SequenceError] = field(default_factory=list)
    alignment: AlignmentResult | None = None
    post_fix_alignment: AlignmentResult | None = None
    variants: list[VariantCall] = field(default_factory=list)
    post_fix_variants: list[VariantCall] = field(default_factory=list)
    fixes: list[FixAction] = field(default_factory=list)
    crispr_candidates: list[CrisprCandidate] = field(default_factory=list)
    orf_before: ORFInfo | None = None
    orf_after: ORFInfo | None = None
    verification: FixVerification | None = None
    parameters: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        """Serialize the report to nested JSON-compatible primitives."""
        return asdict(self)
