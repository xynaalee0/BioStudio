# Implementation Plan: BioTool — DNA Sequence Analysis, Variant Repair & Mutation Reporting

## Overview
Built an offline-capable DNA sequence analysis tool (`BioTool`) in Python 3.12 (`uv`) that parses DNA inputs (Raw, FASTA, FASTQ, GenBank), detects sequencing and structural errors, aligns sequences against a reference to call and annotate variants (HGVS-style `c.`/`p.`), applies auditable variant/error fixes with post-fix verification, and generates standalone HTML/SVG, VCF v4.2, JSON, CSV, and fixed FASTA/FASTQ reports — exposed through both a unified CLI (`biotool`) and a local FastAPI + React/Vite Web Studio (`biotool serve`).

## Task List

### Phase 1: Foundation & Error Detection
- [x] Task 1: Project Scaffold & Sequence Parsers (`pyproject.toml`, `src/biotool/models.py`, `src/biotool/parsers.py`, `tests/test_parsers.py`)
- [x] Task 2: Sequencing & Structural Error Detector (`src/biotool/errors.py`, `tests/test_errors.py`)

### Checkpoint: Foundation & Error Detection
- [x] `uv run pytest && uv run ruff check` passes with clean parser & QC error test coverage

### Phase 2: Alignment, Variant Calling & Repair Engine
- [x] Task 3: Banded Sequence Aligner & Translation/ORF Engine (`src/biotool/aligner.py`, `src/biotool/translation.py`, `tests/test_aligner_translation.py`)
- [x] Task 4: Variant Caller & Consequence Annotator (`src/biotool/variants.py`, `tests/test_variants.py`)
- [x] Task 5: Auditable Variant & Error Fixer + Post-Fix Verifier (`src/biotool/fixer.py`, `tests/test_fixer.py`)

### Checkpoint: Core Bioinformatics Pipeline
- [x] End-to-end parse -> error scan -> align -> call variants -> fix -> post-fix verify passes (`uv run pytest`)

### Phase 3: High-Quality Mutation Reports & CLI
- [x] Task 6: Multi-Format Mutation Report Generator (`src/biotool/reports/html_report.py`, `src/biotool/reports/svg_charts.py`, `src/biotool/reports/exporters.py`, `tests/test_reports.py`)
- [x] Task 7: Unified CLI & Curated Biological Demo Suite (`src/biotool/cli.py`, `src/biotool/pipeline.py`, `examples/samples/`, `tests/test_cli.py`)

### Checkpoint: CLI & Reporting Complete
- [x] `uv run biotool demo --out ./demo_out` generates valid HTML, VCF, JSON, CSV, and fixed FASTA files

### Phase 4: Interactive Local Web Studio
- [x] Task 8: FastAPI Local Server & REST API (`src/biotool/api/app.py`, `src/biotool/api/schemas.py`, `tests/test_api.py`)
- [x] Task 9: React + Vite Interactive Web Studio (`frontend/`, static bundle served via `biotool serve`)

### Checkpoint: Complete
- [x] All 36 Python tests pass (`uv run pytest`), linter passes (`uv run ruff check src tests`), frontend builds clean (`npm run build`), browser verification completed, and `README.md` documented
