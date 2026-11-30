"""Tests for BioTool FastAPI REST endpoints."""

from fastapi.testclient import TestClient

from biotool.api.app import create_app


def test_health_and_presets_endpoints() -> None:
    client = TestClient(create_app())

    home = client.get("/")
    assert home.status_code == 200
    assert "BioStudio" in home.text or "BioTool" in home.text

    health = client.get("/api/health")
    assert health.status_code == 200
    assert health.json()["status"] == "ok"

    presets = client.get("/api/presets")
    assert presets.status_code == 200
    cases = presets.json()["cases"]
    assert len(cases) >= 3
    assert any(c["id"] == "hbb_sickle_cell_snv" for c in cases)


def test_analyze_fix_and_report_export_endpoints() -> None:
    client = TestClient(create_app())
    payload = {
        "sample_text": ">S1\nATGGCTGAGTAGTGA\n",
        "reference_text": ">R1\nATGGCTGTGCAGTGA\n",
        "modes": ["qc_clean", "revert_variants", "crispr_design"],
        "cds_start": 1,
    }

    analyze_resp = client.post("/api/analyze", json=payload)
    assert analyze_resp.status_code == 200
    analyze_data = analyze_resp.json()
    assert len(analyze_data["variants"]) == 2
    assert analyze_data["fixed_sequence"] == "ATGGCTGAGTAGTGA"

    fix_resp = client.post("/api/fix", json=payload)
    assert fix_resp.status_code == 200
    fix_data = fix_resp.json()
    assert fix_data["fixed_sequence"] == "ATGGCTGTGCAGTGA"
    assert fix_data["verification"]["verified"] is True
    assert "<svg" in fix_data["lollipop_svg"]

    for fmt, expected_substr in [
        ("html", "<!DOCTYPE html>"),
        ("vcf", "##fileformat=VCFv4.2"),
        ("csv", "hgvs_c"),
        ("fasta", ">S1 repaired"),
        ("json", '"sample_id": "S1"'),
    ]:
        exp_resp = client.post("/api/report/export", json={**payload, "format": fmt})
        assert exp_resp.status_code == 200
        assert expected_substr in exp_resp.text


def test_empty_or_malformed_payload_returns_422_or_400() -> None:
    client = TestClient(create_app())
    resp = client.post("/api/analyze", json={"sample_text": "   "})
    assert resp.status_code in {400, 422}
