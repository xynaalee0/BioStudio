import { useState } from "react";
import type { SequenceError, VariantCall } from "../types";

interface VariantTableProps {
  variants: VariantCall[];
  errors: SequenceError[];
  selectedVariantIds: string[];
  onToggleVariantId: (id: string) => void;
  onSelectAllVariants: () => void;
  onClearVariantSelection: () => void;
}

const SPECIAL_LABELS: Record<string, string> = {
  RNA_BASE_IN_DNA: "RNA Base in DNA",
  AMBIGUOUS_BASE: "Ambiguous IUPAC Base",
  ADAPTER_CONTAMINATION: "Adapter Contamination",
  LOW_QUALITY_TAIL: "Low-Quality Tail",
  LOW_QUALITY_BASE: "Low-Quality Base",
  INVALID_CHARACTER: "Invalid Symbol",
  HOMOPOLYMER_ANOMALY: "Homopolymer Run",
  FORMAT_WARNING: "Format Notice",
  QC_FIXED: "QC Fixed",
  REVERTED: "Reverted",
  CRISPR_TARGETED: "CRISPR Guide",
  CODON_REPAIRED: "Codon Repaired",
  UNFIXED: "Unfixed",
};

function formatLabel(raw: string): string {
  if (SPECIAL_LABELS[raw]) return SPECIAL_LABELS[raw];
  return raw
    .toLowerCase()
    .split("_")
    .map((part) => part.charAt(0).toUpperCase() + part.slice(1))
    .join(" ");
}

export function VariantTable({
  variants,
  errors,
  selectedVariantIds,
  onToggleVariantId,
  onSelectAllVariants,
  onClearVariantSelection,
}: VariantTableProps) {
  const [sevFilter, setSevFilter] = useState<string>("ALL");
  const [query, setQuery] = useState<string>("");

  const filtered = variants.filter((v) => {
    const sevMatch =
      sevFilter === "ALL" ||
      v.severity === sevFilter ||
      (sevFilter === "HIGH" && v.severity === "CRITICAL");
    const q = query.trim().toLowerCase();
    const textMatch =
      !q ||
      v.id.toLowerCase().includes(q) ||
      v.hgvs_c.toLowerCase().includes(q) ||
      v.hgvs_p.toLowerCase().includes(q) ||
      v.consequence.toLowerCase().includes(q);
    return sevMatch && textMatch;
  });

  return (
    <div>
      <div className="btn-row" style={{ marginBlockEnd: "0.85rem", alignItems: "center" }}>
        {["ALL", "HIGH", "MODERATE", "LOW"].map((sev) => (
          <button
            key={sev}
            type="button"
            className="preset-chip"
            aria-pressed={sevFilter === sev}
            onClick={() => setSevFilter(sev)}
          >
            {sev === "ALL" ? "All" : formatLabel(sev)}
          </button>
        ))}
        <button type="button" className="btn" onClick={onSelectAllVariants}>
          Select All
        </button>
        <button type="button" className="btn" onClick={onClearVariantSelection}>
          Auto (High/Mod)
        </button>
        <div style={{ flex: "1 1 200px" }}>
          <label htmlFor="variant-filter-input" className="visually-hidden">
            Filter variants
          </label>
          <input
            id="variant-filter-input"
            type="search"
            placeholder="Filter HGVS, consequence..."
            value={query}
            onChange={(e) => setQuery(e.target.value)}
          />
        </div>
      </div>

      <div
        tabIndex={0}
        role="region"
        aria-labelledby="var-table-cap"
        className="table-wrapper"
      >
        <table className="data-table responsive-variants">
          <caption id="var-table-cap" className="visually-hidden">
            Detected DNA variants against reference sequence
          </caption>
          <thead>
            <tr>
              <th scope="col">Fix</th>
              <th scope="col">Variant</th>
              <th scope="col">Impact &amp; Consequence</th>
              <th scope="col">HGVS Notation</th>
              <th scope="col">Status</th>
            </tr>
          </thead>
          <tbody>
            {filtered.length === 0 ? (
              <tr>
                <td colSpan={5}>No matching variants detected.</td>
              </tr>
            ) : (
              filtered.map((v) => {
                const resolved =
                  v.fix_status === "REVERTED" ||
                  v.fix_status === "QC_FIXED" ||
                  v.fix_status === "CODON_REPAIRED";
                return (
                  <tr key={v.id}>
                    <td data-label="Select">
                      <input
                        type="checkbox"
                        aria-label={`Select ${v.id} for repair`}
                        checked={selectedVariantIds.includes(v.id)}
                        onChange={() => onToggleVariantId(v.id)}
                      />
                    </td>
                    <th scope="row">
                      <div className="cell-stack">
                        <span className="mono-chip">{v.id}</span>
                        <span className="cell-sub">
                          Pos {v.ref_pos} · {v.ref_allele} &rarr; {v.alt_allele}
                        </span>
                      </div>
                    </th>
                    <td data-label="Impact">
                      <div className="cell-stack">
                        <div>
                          <span className={`badge sev-${v.severity}`}>
                            {formatLabel(v.severity)}
                          </span>
                        </div>
                        <span>{formatLabel(v.consequence)}</span>
                      </div>
                    </td>
                    <td data-label="HGVS">
                      <div className="cell-stack">
                        <span className="mono-chip">{v.hgvs_c}</span>
                        <span className="cell-sub mono-chip">{v.hgvs_p}</span>
                      </div>
                    </td>
                    <td data-label="Status">
                      <span className={`badge ${resolved ? "badge-ok" : "sev-INFO"}`}>
                        {formatLabel(v.fix_status)}
                      </span>
                    </td>
                  </tr>
                );
              })
            )}
          </tbody>
        </table>
      </div>

      <h3>Sequence Error &amp; Quality Diagnostics ({errors.length})</h3>
      <div
        tabIndex={0}
        role="region"
        aria-labelledby="err-table-cap"
        className="table-wrapper"
      >
        <table className="data-table responsive-variants">
          <caption id="err-table-cap" className="visually-hidden">
            Detected formatting, quality, and structural DNA errors
          </caption>
          <thead>
            <tr>
              <th scope="col">ID &amp; Span</th>
              <th scope="col">Category</th>
              <th scope="col">Severity</th>
              <th scope="col">Diagnosis &amp; Suggested Fix</th>
            </tr>
          </thead>
          <tbody>
            {errors.length === 0 ? (
              <tr>
                <td colSpan={4}>No sequencing or structural errors found.</td>
              </tr>
            ) : (
              errors.map((err) => (
                <tr key={err.id}>
                  <th scope="row">
                    <div className="cell-stack">
                      <span className="mono-chip">{err.id}</span>
                      <span className="cell-sub">
                        {err.position}..{err.end_position} bp
                      </span>
                    </div>
                  </th>
                  <td data-label="Category">{formatLabel(err.category)}</td>
                  <td data-label="Severity">
                    <span className={`badge sev-${err.severity}`}>
                      {formatLabel(err.severity)}
                    </span>
                  </td>
                  <td data-label="Diagnosis">
                    <div className="cell-stack">
                      <span>{err.message}</span>
                      <span className="cell-sub">{err.suggested_fix}</span>
                    </div>
                  </td>
                </tr>
              ))
            )}
          </tbody>
        </table>
      </div>
    </div>
  );
}
