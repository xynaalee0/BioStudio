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
      <div className="btn-row" style={{ marginBlockEnd: "0.75rem", alignItems: "center" }}>
        {["ALL", "HIGH", "MODERATE", "LOW"].map((sev) => (
          <button
            key={sev}
            type="button"
            className={`preset-chip`}
            aria-pressed={sevFilter === sev}
            onClick={() => setSevFilter(sev)}
          >
            {sev}
          </button>
        ))}
        <button type="button" className="btn" onClick={onSelectAllVariants}>
          Select All
        </button>
        <button type="button" className="btn" onClick={onClearVariantSelection}>
          Auto (High/Mod)
        </button>
        <div style={{ flex: "1 1 180px" }}>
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
              <th scope="col">ID</th>
              <th scope="col">Pos</th>
              <th scope="col">Change</th>
              <th scope="col">Consequence</th>
              <th scope="col">Severity</th>
              <th scope="col">HGVS</th>
              <th scope="col">Status</th>
            </tr>
          </thead>
          <tbody>
            {filtered.length === 0 ? (
              <tr>
                <td colSpan={8}>No matching variants detected.</td>
              </tr>
            ) : (
              filtered.map((v) => (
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
                    <code>{v.id}</code>
                  </th>
                  <td data-label="Pos">{v.ref_pos}</td>
                  <td data-label="Change">
                    <code>
                      {v.ref_allele} &rarr; {v.alt_allele}
                    </code>
                  </td>
                  <td data-label="Consequence">{v.consequence}</td>
                  <td data-label="Severity">
                    <span className={`badge sev-${v.severity}`}>{v.severity}</span>
                  </td>
                  <td data-label="HGVS">
                    <code>{v.hgvs_c}</code>
                    <br />
                    <code>{v.hgvs_p}</code>
                  </td>
                  <td data-label="Status">
                    <strong>{v.fix_status}</strong>
                  </td>
                </tr>
              ))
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
              <th scope="col">ID</th>
              <th scope="col">Span</th>
              <th scope="col">Category</th>
              <th scope="col">Severity</th>
              <th scope="col">Diagnosis &amp; Suggested Fix</th>
            </tr>
          </thead>
          <tbody>
            {errors.length === 0 ? (
              <tr>
                <td colSpan={5}>No sequencing or structural errors found.</td>
              </tr>
            ) : (
              errors.map((err) => (
                <tr key={err.id}>
                  <th scope="row">
                    <code>{err.id}</code>
                  </th>
                  <td data-label="Span">
                    {err.position}..{err.end_position}
                  </td>
                  <td data-label="Category">{err.category}</td>
                  <td data-label="Severity">
                    <span className={`badge sev-${err.severity}`}>{err.severity}</span>
                  </td>
                  <td data-label="Diagnosis">
                    {err.message} <em>{err.suggested_fix}</em>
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
