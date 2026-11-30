"""FastAPI server exposing DNA sequence analysis, fixing, reporting, and static Web Studio."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException, Response
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles

from biotool import __version__
from biotool.api.schemas import AnalyzeRequest, ExportRequest
from biotool.models import AnalysisReport
from biotool.parsers import ParseError
from biotool.pipeline import run_pipeline
from biotool.reports.exporters import export_csv, export_fasta, export_json, export_vcf
from biotool.reports.html_report import render_html_report
from biotool.reports.svg_charts import render_lollipop_svg, render_phred_svg


def _load_presets() -> list[dict[str, Any]]:
    demo_path = Path(__file__).resolve().parents[3] / "examples" / "samples" / "demo_cases.json"
    if not demo_path.exists():
        return []
    data = json.loads(demo_path.read_text(encoding="utf-8"))
    return list(data.get("cases", []))


def _serialize_with_charts(report: AnalysisReport) -> dict[str, Any]:
    payload = report.to_dict()
    ref_len = (
        len(report.reference_sequence)
        if report.reference_sequence
        else len(report.original_sequence)
    )
    payload["lollipop_svg"] = render_lollipop_svg(
        seq_length=ref_len,
        variants=report.variants,
        errors=report.errors,
        cds_intervals=report.parameters.get("cds_intervals"),
    )
    quals = report.parameters.get("qualities")
    min_phred = int(report.parameters.get("min_phred", 20))
    payload["phred_svg"] = (
        render_phred_svg(quals, min_phred=min_phred) if isinstance(quals, list) and quals else ""
    )
    return payload


def create_app() -> FastAPI:
    """Create and configure the BioTool FastAPI application."""
    app = FastAPI(
        title="BioTool DNA Sequence Studio",
        version=__version__,
        description="DNA error detection, variant repair, and mutation report API.",
    )
    app.add_middleware(
        CORSMiddleware,
        allow_origins=["http://127.0.0.1:5173", "http://localhost:5173"],
        allow_methods=["GET", "POST"],
        allow_headers=["Content-Type"],
    )

    @app.get("/api/health")
    def health() -> dict[str, str]:
        return {"status": "ok", "version": __version__}

    @app.get("/api/presets")
    def presets() -> dict[str, list[dict[str, Any]]]:
        return {"cases": _load_presets()}

    @app.post("/api/analyze")
    def analyze(req: AnalyzeRequest) -> dict[str, Any]:
        try:
            report = run_pipeline(
                sample_text=req.sample_text,
                reference_text=req.reference_text,
                modes=[],
                min_phred=req.min_phred,
                homopolymer_threshold=req.homopolymer_threshold,
                adapters=req.adapters,
                cds_start=req.cds_start,
                genetic_code=req.genetic_code,
                host=req.host,
                sample_id=req.sample_id,
                reference_id=req.reference_id,
            )
            return _serialize_with_charts(report)
        except (ParseError, ValueError) as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/fix")
    def fix(req: AnalyzeRequest) -> dict[str, Any]:
        try:
            report = run_pipeline(
                sample_text=req.sample_text,
                reference_text=req.reference_text,
                modes=req.modes,
                variant_ids=req.variant_ids,
                min_phred=req.min_phred,
                homopolymer_threshold=req.homopolymer_threshold,
                adapters=req.adapters,
                cds_start=req.cds_start,
                genetic_code=req.genetic_code,
                host=req.host,
                sample_id=req.sample_id,
                reference_id=req.reference_id,
            )
            return _serialize_with_charts(report)
        except (ParseError, ValueError) as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/report/export")
    def export_report(req: ExportRequest) -> Response:
        try:
            report = run_pipeline(
                sample_text=req.sample_text,
                reference_text=req.reference_text,
                modes=req.modes,
                variant_ids=req.variant_ids,
                min_phred=req.min_phred,
                homopolymer_threshold=req.homopolymer_threshold,
                adapters=req.adapters,
                cds_start=req.cds_start,
                genetic_code=req.genetic_code,
                host=req.host,
                sample_id=req.sample_id,
                reference_id=req.reference_id,
            )
        except (ParseError, ValueError) as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

        safe_stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in report.sample_id)
        if req.format == "html":
            return Response(
                content=render_html_report(report),
                media_type="text/html; charset=utf-8",
                headers={"Content-Disposition": f'attachment; filename="{safe_stem}_report.html"'},
            )
        if req.format == "vcf":
            return Response(
                content=export_vcf(report),
                media_type="text/plain; charset=utf-8",
                headers={"Content-Disposition": f'attachment; filename="{safe_stem}.vcf"'},
            )
        if req.format == "csv":
            return Response(
                content=export_csv(report),
                media_type="text/csv; charset=utf-8",
                headers={"Content-Disposition": f'attachment; filename="{safe_stem}_variants.csv"'},
            )
        if req.format == "fasta":
            return Response(
                content=export_fasta(report.fixed_sequence, report.sample_id, "repaired"),
                media_type="text/plain; charset=utf-8",
                headers={"Content-Disposition": f'attachment; filename="{safe_stem}_fixed.fasta"'},
            )
        return Response(
            content=export_json(report),
            media_type="application/json; charset=utf-8",
            headers={"Content-Disposition": f'attachment; filename="{safe_stem}_report.json"'},
        )

    static_dir = Path(__file__).resolve().parents[1] / "static"
    if static_dir.exists() and (static_dir / "index.html").exists():
        app.mount("/", StaticFiles(directory=str(static_dir), html=True), name="static")

    return app
