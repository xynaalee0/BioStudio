"""Pydantic request schemas for the BioTool REST API."""

from __future__ import annotations

from pydantic import BaseModel, Field, field_validator

from biotool.models import FixMode


class AnalyzeRequest(BaseModel):
    sample_text: str = Field(..., min_length=1, max_length=250_000)
    reference_text: str | None = Field(default=None, max_length=250_000)
    modes: list[FixMode] = Field(
        default_factory=lambda: [FixMode.QC_CLEAN, FixMode.REVERT_VARIANTS]
    )
    variant_ids: list[str] | None = None
    min_phred: int = Field(default=20, ge=0, le=60)
    homopolymer_threshold: int = Field(default=8, ge=4, le=50)
    adapters: list[str] | None = None
    cds_start: int = Field(default=1, ge=1)
    genetic_code: int = Field(default=1)
    host: str = Field(default="human")
    sample_id: str = Field(default="web_sample", max_length=128)
    reference_id: str | None = Field(default="reference", max_length=128)

    @field_validator("sample_text")
    @classmethod
    def check_sample_non_blank(cls, value: str) -> str:
        if not value.strip():
            raise ValueError("sample_text must not be empty or whitespace.")
        return value

    @field_validator("genetic_code")
    @classmethod
    def check_genetic_code(cls, value: int) -> int:
        if value not in {1, 2}:
            raise ValueError("genetic_code must be 1 (Standard) or 2 (Vertebrate Mitochondrial).")
        return value


class ExportRequest(AnalyzeRequest):
    format: str = Field(default="html", pattern="^(html|vcf|json|csv|fasta)$")
