import type { AnalysisResponse } from "../types";

interface FixAuditPanelProps {
  data: AnalysisResponse;
  exporting: string | null;
  onExport: (format: "html" | "vcf" | "json" | "csv" | "fasta") => void;
}

export function FixAuditPanel({ data, exporting, onExport }: FixAuditPanelProps) {
  const ver = data.verification;

  return (
    <div>
      {ver && (
        <div
          className={`status-banner ${ver.verified ? "status-ok" : "status-error"}`}
          role="status"
        >
          <strong>{ver.verified ? "VERIFIED REPAIRED: " : "REVIEW REQUIRED: "}</strong>
          {ver.summary}
        </div>
      )}

      <div style={{ marginBlockEnd: "1rem" }}>
        <h3>Download High-Quality Reports &amp; Repaired Sequence</h3>
        <div className="btn-row">
          {(
            [
              ["html", "HTML Report (Print/PDF Ready)"],
              ["vcf", "VCF v4.2"],
              ["fasta", "Fixed FASTA"],
              ["json", "Full JSON"],
              ["csv", "Variants CSV"],
            ] as const
          ).map(([fmt, label]) => (
            <button
              key={fmt}
              type="button"
              className={fmt === "html" ? "btn btn-primary" : "btn"}
              disabled={exporting !== null}
              onClick={() => onExport(fmt)}
            >
              {exporting === fmt ? "Exporting..." : label}
            </button>
          ))}
        </div>
      </div>

      {data.orf_before && data.orf_after && (
        <div className="kpi-grid">
          <div className="kpi-card">
            <div className="kpi-label">ORF Before (Frame {data.orf_before.frame})</div>
            <div className="kpi-value orf-value">
              {data.orf_before.protein.slice(0, 36)}
              {data.orf_before.protein.length > 36 ? "..." : ""}
            </div>
          </div>
          <div className="kpi-card">
            <div className="kpi-label">ORF After (Frame {data.orf_after.frame})</div>
            <div className="kpi-value orf-value">
              {data.orf_after.protein.slice(0, 36)}
              {data.orf_after.protein.length > 36 ? "..." : ""}
            </div>
          </div>
        </div>
      )}

      <h3>Applied Fix Audit Trail ({data.fixes.length})</h3>
      <div
        tabIndex={0}
        role="region"
        aria-labelledby="fix-table-cap"
        className="table-wrapper"
      >
        <table className="data-table responsive-variants">
          <caption id="fix-table-cap" className="visually-hidden">
            Chronological log of applied sequence repairs
          </caption>
          <thead>
            <tr>
              <th scope="col">Fix ID</th>
              <th scope="col">Mode</th>
              <th scope="col">Target</th>
              <th scope="col">Pos</th>
              <th scope="col">Change</th>
              <th scope="col">Reason</th>
            </tr>
          </thead>
          <tbody>
            {data.fixes.length === 0 ? (
              <tr>
                <td colSpan={6}>No sequence edits applied yet. Click &ldquo;Analyze &amp; Fix Variants&rdquo; to apply selected modes.</td>
              </tr>
            ) : (
              data.fixes.map((f) => (
                <tr key={f.id}>
                  <th scope="row">
                    <code>{f.id}</code>
                  </th>
                  <td data-label="Mode">
                    <code>{f.mode}</code>
                  </td>
                  <td data-label="Target">
                    <code>{f.target_id}</code>
                  </td>
                  <td data-label="Pos">
                    {f.position}..{f.end_position}
                  </td>
                  <td data-label="Change">
                    <code>
                      {f.before || "∅"} &rarr; {f.after || "∅"}
                    </code>
                  </td>
                  <td data-label="Reason">{f.reason}</td>
                </tr>
              ))
            )}
          </tbody>
        </table>
      </div>

      {data.crispr_candidates.length > 0 && (
        <div style={{ marginBlockStart: "1rem" }}>
          <h3>CRISPR SpCas9 sgRNA &amp; HDR Donor Candidates ({data.crispr_candidates.length})</h3>
          <div
            tabIndex={0}
            role="region"
            aria-labelledby="crispr-table-cap"
            className="table-wrapper"
          >
            <table className="data-table responsive-variants">
              <caption id="crispr-table-cap" className="visually-hidden">
                CRISPR HDR repair templates
              </caption>
              <thead>
                <tr>
                  <th scope="col">Target</th>
                  <th scope="col">Strand / PAM</th>
                  <th scope="col">20-nt Spacer</th>
                  <th scope="col">Cut Dist</th>
                  <th scope="col">HDR Oligo Template &amp; PAM Block</th>
                </tr>
              </thead>
              <tbody>
                {data.crispr_candidates.map((c) => (
                  <tr key={`${c.variant_id}-${c.cut_site_ref_pos}`}>
                    <th scope="row">
                      <code>{c.variant_id}</code>
                    </th>
                    <td data-label="PAM">
                      {c.strand} (<code>{c.pam}</code>)
                    </td>
                    <td data-label="Spacer">
                      <code>{c.spacer_20nt}</code>
                    </td>
                    <td data-label="Distance">{c.distance_to_variant} bp</td>
                    <td data-label="HDR">
                      <code style={{ wordBreak: "break-all" }}>{c.hdr_template}</code>
                      <div className="hint">{c.pam_blocking_note}</div>
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      )}
    </div>
  );
}
