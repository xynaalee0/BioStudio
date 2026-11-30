export type FixMode =
  | "qc_clean"
  | "revert_variants"
  | "codon_repair"
  | "crispr_design";

export interface PresetCase {
  id: string;
  title: string;
  description: string;
  reference_id: string;
  reference: string;
  sample: string;
  cds_start: number;
  modes: FixMode[];
}

export interface QualitySummary {
  length: number;
  gc_percent: number;
  ambiguous_count: number;
  ambiguous_percent: number;
  invalid_char_count: number;
  mean_phred: number | null;
  min_phred: number | null;
  low_quality_count: number;
  qc_status: string;
}

export interface SequenceError {
  id: string;
  category: string;
  severity: string;
  position: number;
  end_position: number;
  length: number;
  bases: string;
  message: string;
  auto_fixable: boolean;
  suggested_fix: string;
}

export interface AlignmentResult {
  aligned_ref: string;
  aligned_query: string;
  cigar: string;
  identity_percent: number;
  matches: number;
  mismatches: number;
  insertions: number;
  deletions: number;
  score: number;
}

export interface VariantCall {
  id: string;
  variant_type: string;
  ref_pos: number;
  query_pos: number;
  ref_allele: string;
  alt_allele: string;
  consequence: string;
  severity: string;
  hgvs_c: string;
  hgvs_p: string;
  codon_change: string;
  aa_change: string;
  biochemical_shift: string;
  codon_index: number | null;
  in_cds: boolean;
  fix_status: string;
  notes: string;
}

export interface FixAction {
  id: string;
  mode: FixMode;
  target_id: string;
  position: number;
  end_position: number;
  before: string;
  after: string;
  reason: string;
  applied: boolean;
}

export interface CrisprCandidate {
  variant_id: string;
  pam: string;
  strand: string;
  spacer_20nt: string;
  cut_site_ref_pos: number;
  distance_to_variant: number;
  hdr_template: string;
  pam_blocking_note: string;
}

export interface ORFInfo {
  frame: number;
  start_pos: number;
  end_pos: number;
  protein: string;
  has_start_codon: boolean;
  has_terminal_stop: boolean;
  internal_stop_positions: number[];
}

export interface FixVerification {
  verified: boolean;
  pre_fix_errors: number;
  post_fix_errors: number;
  pre_fix_variants: number;
  post_fix_variants: number;
  pre_fix_high_severity: number;
  post_fix_high_severity: number;
  orf_restored: boolean;
  identity_before: number | null;
  identity_after: number | null;
  summary: string;
}

export interface AnalysisResponse {
  sample_id: string;
  reference_id: string | null;
  generated_at: string;
  original_sequence: string;
  fixed_sequence: string;
  reference_sequence: string | null;
  quality_summary: QualitySummary;
  fixed_quality_summary: QualitySummary | null;
  errors: SequenceError[];
  post_fix_errors: SequenceError[];
  alignment: AlignmentResult | null;
  post_fix_alignment: AlignmentResult | null;
  variants: VariantCall[];
  post_fix_variants: VariantCall[];
  fixes: FixAction[];
  crispr_candidates: CrisprCandidate[];
  orf_before: ORFInfo | null;
  orf_after: ORFInfo | null;
  verification: FixVerification | null;
  lollipop_svg: string;
  phred_svg: string;
}
