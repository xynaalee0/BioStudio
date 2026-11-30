# BioStudio (BioTool)

Offline-capable DNA sequence analysis, error detection, auditable variant repair, and publication-grade mutation reporting tool.

## Features

- **Multi-Format Input Parsing**: Raw DNA, FASTA (single & multi-record), FASTQ (auto-detects Phred+33 / Phred+64), and GenBank (`CDS` / `join(...)` intervals + `ORIGIN`).
- **Sequencing & Structural Error Detection**: Detects invalid non-IUPAC symbols, RNA uracil (`U`) bases, ambiguous IUPAC runs (`N`, `R`, `Y`, ...), Phred quality drop-offs & 5'/3' low-quality tails, adapter contamination (Illumina/Nextera + custom), and anomalous homopolymer runs.
- **Anchored & Banded Alignment + Translation**: Pure-Python k-mer anchored, banded affine-gap Gotoh global aligner; NCBI Standard (`1`) & Vertebrate Mitochondrial (`2`) translation; ORF integrity checks; HGVS-like `c.` / `p.` variant annotation (`SYNONYMOUS`, `MISSENSE` conservative/radical, `NONSENSE`, `FRAMESHIFT`, `INFRAME_INSERTION`, `INFRAME_DELETION`, `START_LOSS`, `STOP_LOSS`).
- **Auditable Variant & Error Repair**:
  - `qc_clean`: Strip invalid chars, convert `U->T`, trim adapters and low-Q tails, and impute `N`/low-Q bases from reference.
  - `revert_variants`: Selectively or automatically revert deleterious variants back to wild-type reference, with automatic post-fix alignment & ORF verification.
  - `codon_repair`: Synonymous codon optimization (`human` or `ecoli`) & restriction-site cleanup preserving exact protein output.
  - `crispr_design`: SpCas9 (`NGG`) sgRNA spacer + centered HDR donor oligo templates with silent PAM-blocking edits.
- **High-Quality Reports & Local Web Studio**: Self-contained interactive HTML reports (with inline SVG lollipop & Phred plots + print/PDF styling), VCF v4.2, JSON, CSV, fixed FASTA/FASTQ, CLI (`biotool`), and a local FastAPI + React/Vite Web Studio (`biotool serve`).

## Setup

```powershell
uv sync --extra web
```

## CLI Usage

```powershell
# Run curated TP53, HBB, and CFTR biological demo cases
uv run biotool demo --out ./demo_out

# Analyze a sample against a reference (read-only)
uv run biotool analyze sample.fasta --ref reference.fasta --cds-start 1

# Fix errors & variants and export full report bundle
uv run biotool fix sample.fastq --ref reference.fasta --mode qc_clean,revert_variants,crispr_design --out-dir ./reports_out

# Launch the interactive local Web Studio
uv run biotool serve --host 127.0.0.1 --port 8000
```

## Development & Verification

```powershell
# Python unit & API tests + linter
uv run pytest
uv run ruff check src tests

# Frontend Web Studio production build (outputs to src/biotool/static/)
cd frontend
npm install
npm run build
```

## Deploying on Render (Docker / Quick Blueprint)

This repository includes a multi-stage [Dockerfile](Dockerfile), [.dockerignore](.dockerignore), and Render Blueprint [render.yaml](render.yaml).

- **Quick Deploy via Blueprint:** In Render, choose **New + -> Blueprint**, select `xynaalee0/BioStudio` (it reads `render.yaml` automatically with zero manual build/start configuration), or open:
  `https://render.com/deploy?repo=https://github.com/xynaalee0/BioStudio`
- **Manual Web Service:** Choose **New + -> Web Service**, set **Language** to **Docker**, and set **Health Check Path** to `/api/health`.
- **Test locally with Docker:**
  ```powershell
  docker build -t biostudio .
  docker run -p 10000:10000 -e PORT=10000 biostudio
  ```
