# Task Checklist: BioTool

## Task 1: Project Scaffold & Sequence Parsers
- [x] `pyproject.toml` configures Python project, `pytest`, `ruff`, and optional FastAPI/Uvicorn web extras
- [x] Parsers return structured `SequenceRecord` objects for Raw, FASTA, FASTQ, and GenBank formats
- [x] Tests pass: `uv run pytest tests/test_parsers.py`

## Task 2: Sequencing & Structural Error Detector
- [x] Identifies non-IUPAC symbols, RNA `U` bases, ambiguous runs, low-Phred tails/bases, adapters, and homopolymers
- [x] Computes GC%, ambiguous base %, and mean/min Phred metrics
- [x] Tests pass: `uv run pytest tests/test_errors.py`

## Task 3: Banded Sequence Aligner & Translation/ORF Engine
- [x] Aligns SNVs, indels, and multi-kb sequences cleanly via k-mer anchoring + banded Gotoh DP
- [x] Translates standard (NCBI 1) and vertebrate mitochondrial (NCBI 2) codes and checks ORF integrity
- [x] Tests pass: `uv run pytest tests/test_aligner_translation.py`

## Task 4: Variant Caller & Consequence Annotator
- [x] Extracts SNVs, MNVs, insertions, deletions, and complex events across CDS intervals
- [x] Annotates consequences (`SYNONYMOUS`, `MISSENSE`, `NONSENSE`, `FRAMESHIFT`, `INFRAME_*`, `START_LOSS`, `STOP_LOSS`) with HGVS `c.`/`p.` notation
- [x] Tests pass: `uv run pytest tests/test_variants.py`

## Task 5: Auditable Variant & Error Fixer + Post-Fix Verifier
- [x] Implements `qc_clean`, `revert_variants`, `codon_repair`, and `crispr_design` modes with audit log
- [x] Automatically re-verifies post-fix errors, variants, alignment identity, and ORF restoration
- [x] Tests pass: `uv run pytest tests/test_fixer.py`

## Task 6: Multi-Format Mutation Report Generator
- [x] Generates offline interactive HTML report with embedded SVG lollipop & Phred plots + print CSS
- [x] Exports VCF v4.2, JSON, CSV, and repaired FASTA/FASTQ
- [x] Tests pass: `uv run pytest tests/test_reports.py`

## Task 7: Unified CLI & Curated Biological Demo Suite
- [x] Exposes `analyze`, `fix`, `report`, `demo`, and `serve` subcommands in `biotool`
- [x] `uv run biotool demo --out ./demo_out` verified across *TP53*, *HBB*, and *CFTR* cases
- [x] Tests pass: `uv run pytest tests/test_cli.py`

## Task 8: FastAPI Local Server & REST API
- [x] `/api/health`, `/api/presets`, `/api/analyze`, `/api/fix`, and `/api/report/export` validated with Pydantic schemas
- [x] Tests pass: `uv run pytest tests/test_api.py`

## Task 9: React + Vite Interactive Web Studio
- [x] `frontend/` builds clean into `src/biotool/static/` via `npm run build`
- [x] Live Chrome verification passed across presets, tabs, SVG charts, clipboard copy, exports, and responsive mobile layout
