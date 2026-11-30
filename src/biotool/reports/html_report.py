"""Self-contained, offline, print/PDF-ready HTML mutation report generator."""

from __future__ import annotations

import html

from biotool.aligner import align_sequences
from biotool.models import AlignmentResult, AnalysisReport, Severity
from biotool.reports.svg_charts import render_lollipop_svg, render_phred_svg
from biotool.translation import translate_dna


def render_html_report(report: AnalysisReport) -> str:
    """Render a standalone interactive HTML mutation, QC, and repair report."""
    sample_id = html.escape(report.sample_id)
    ref_id = html.escape(report.reference_id or "No Reference (QC-Only Mode)")
    generated = html.escape(report.generated_at)

    ver = report.verification
    status_label = (
        "VERIFIED REPAIRED"
        if (ver and ver.verified)
        else (
            "QC PASS"
            if report.quality_summary.qc_status == "PASS" and not report.variants
            else "NEEDS REVIEW"
        )
    )
    status_cls = (
        "badge-pass"
        if (ver and ver.verified)
        or (report.quality_summary.qc_status == "PASS" and not report.variants)
        else "badge-warn"
    )

    ref_len = (
        len(report.reference_sequence)
        if report.reference_sequence
        else len(report.original_sequence)
    )
    cds_intervals = report.parameters.get("cds_intervals")
    lollipop_svg = render_lollipop_svg(
        seq_length=ref_len,
        variants=report.variants,
        errors=report.errors,
        cds_intervals=cds_intervals,
    )

    quals = report.parameters.get("qualities")
    min_phred = int(report.parameters.get("min_phred", 20))
    phred_section = ""
    if isinstance(quals, list) and quals:
        phred_svg = render_phred_svg(quals, min_phred=min_phred)
        phred_section = (
            f'<section class="card"><h2>Base Quality Profile (Phred)</h2>{phred_svg}</section>'
        )

    id_before = f"{report.alignment.identity_percent}%" if report.alignment else "N/A"
    id_after = (
        f"{report.post_fix_alignment.identity_percent}%" if report.post_fix_alignment else "N/A"
    )
    pre_err = (
        ver.pre_fix_errors
        if ver
        else len([e for e in report.errors if e.severity != Severity.INFO])
    )
    post_err = ver.post_fix_errors if ver else pre_err
    high_before = ver.pre_fix_high_severity if ver else 0
    high_after = ver.post_fix_high_severity if ver else 0

    orf_status = "N/A"
    if report.orf_before and report.orf_after:
        b_ok = report.orf_before.has_start_codon and not report.orf_before.internal_stop_positions
        a_ok = report.orf_after.has_start_codon and not report.orf_after.internal_stop_positions
        if not b_ok and a_ok:
            orf_status = "Disrupted -> Restored"
        elif a_ok:
            orf_status = "Intact"
        else:
            orf_status = "Disrupted"

    variant_rows = _render_variant_rows(report)
    error_rows = _render_error_rows(report)
    fix_rows = _render_fix_rows(report)
    crispr_section = _render_crispr_section(report)
    alignment_block = _render_alignment_block(report)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>BioTool Mutation Report — {sample_id}</title>
<style>
  :root {{
    --ink: #0f172a;
    --muted: #475569;
    --line: #e2e8f0;
    --bg: #f8fafc;
    --card: #ffffff;
    --accent: #0f766e;
    --high: #dc2626;
    --mod: #d97706;
    --low: #0d9488;
    --purple: #7c3aed;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 28px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    color: var(--ink);
    background: var(--bg);
    line-height: 1.5;
  }}
  .wrap {{ max-width: 1120px; margin: 0 auto; display: flex; flex-direction: column; gap: 20px; }}
  header.banner {{
    background: var(--card);
    border: 1px solid var(--line);
    border-left: 5px solid var(--accent);
    border-radius: 10px;
    padding: 20px 24px;
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    gap: 16px;
    flex-wrap: wrap;
  }}
  h1 {{ margin: 0 0 6px; font-size: 1.45rem; letter-spacing: -0.02em; }}
  h2 {{ margin: 0 0 14px; font-size: 1.05rem; color: var(--ink); border-bottom: 1px solid var(--line); padding-bottom: 8px; }}
  .meta {{ color: var(--muted); font-size: 0.88rem; display: flex; flex-wrap: wrap; gap: 16px; }}
  .badge {{
    padding: 6px 12px; border-radius: 999px; font-size: 0.78rem;
    font-weight: 700; letter-spacing: 0.03em; display: inline-block;
  }}
  .badge-pass {{ background: #dcfce7; color: #166534; border: 1px solid #86efac; }}
  .badge-warn {{ background: #fef3c7; color: #92400e; border: 1px solid #fcd34d; }}
  .sev-CRITICAL, .sev-HIGH {{ background: #fee2e2; color: #991b1b; }}
  .sev-MODERATE {{ background: #fef3c7; color: #92400e; }}
  .sev-LOW {{ background: #ccfbf1; color: #115e59; }}
  .sev-INFO {{ background: #f1f5f9; color: #475569; }}
  .kpi-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(170px, 1fr));
    gap: 12px;
  }}
  .kpi {{
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 8px;
    padding: 14px 16px;
  }}
  .kpi-label {{ font-size: 0.76rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }}
  .kpi-val {{ font-size: 1.25rem; font-weight: 700; margin-top: 4px; font-variant-numeric: tabular-nums; }}
  .card {{
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 10px;
    padding: 20px 24px;
    overflow-x: auto;
  }}
  .controls {{ display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 12px; align-items: center; }}
  .filter-btn {{
    border: 1px solid var(--line); background: #fff; color: var(--ink);
    padding: 5px 11px; border-radius: 6px; cursor: pointer; font-size: 0.82rem; font-weight: 600;
  }}
  .filter-btn.active {{ background: var(--accent); color: #fff; border-color: var(--accent); }}
  .search-input {{
    margin-left: auto; padding: 6px 10px; border: 1px solid var(--line);
    border-radius: 6px; font-size: 0.85rem; min-width: 220px;
  }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.86rem; }}
  th, td {{ text-align: left; padding: 9px 10px; border-bottom: 1px solid var(--line); vertical-align: top; }}
  th {{ font-size: 0.75rem; text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted); background: #f8fafc; }}
  code, pre.aln {{ font-family: ui-monospace, SFMono-Regular, Consolas, monospace; font-size: 0.82rem; }}
  pre.aln {{
    background: #0f172a; color: #e2e8f0; padding: 14px 16px; border-radius: 8px;
    overflow-x: auto; line-height: 1.55; margin: 0;
  }}
  .hl-diff {{ background: #dc2626; color: #ffffff; font-weight: 700; border-radius: 2px; }}
  .hl-fix {{ background: #0d9488; color: #ffffff; font-weight: 700; border-radius: 2px; }}
  @media print {{
    body {{ padding: 0; background: #fff; }}
    .card, header.banner {{ break-inside: avoid; box-shadow: none; }}
    .controls {{ display: none; }}
  }}
</style>
</head>
<body>
<div class="wrap">
  <header class="banner">
    <div>
      <h1>BioTool DNA Sequence Analysis &amp; Mutation Report</h1>
      <div class="meta">
        <span><strong>Sample:</strong> <code>{sample_id}</code></span>
        <span><strong>Reference:</strong> <code>{ref_id}</code></span>
        <span><strong>Generated:</strong> {generated}</span>
      </div>
    </div>
    <span class="badge {status_cls}">{status_label}</span>
  </header>

  <section class="kpi-grid">
    <div class="kpi"><div class="kpi-label">Length (Orig &rarr; Fixed)</div><div class="kpi-val">{len(report.original_sequence)} &rarr; {len(report.fixed_sequence)} bp</div></div>
    <div class="kpi"><div class="kpi-label">GC Content</div><div class="kpi-val">{report.quality_summary.gc_percent}%</div></div>
    <div class="kpi"><div class="kpi-label">Reference Identity</div><div class="kpi-val">{id_before} &rarr; {id_after}</div></div>
    <div class="kpi"><div class="kpi-label">QC Errors</div><div class="kpi-val">{pre_err} &rarr; {post_err}</div></div>
    <div class="kpi"><div class="kpi-label">Variants (High Impact)</div><div class="kpi-val">{len(report.variants)} ({high_before} &rarr; {high_after})</div></div>
    <div class="kpi"><div class="kpi-label">ORF Integrity</div><div class="kpi-val">{html.escape(orf_status)}</div></div>
  </section>

  <section class="card">
    <h2>Genomic / Transcript Mutation &amp; QC Map</h2>
    {lollipop_svg}
  </section>

  {phred_section}

  <section class="card">
    <h2>Variant Calls &amp; Protein Consequences</h2>
    <div class="controls">
      <button class="filter-btn active" data-sev="ALL">All ({len(report.variants)})</button>
      <button class="filter-btn" data-sev="HIGH">High / Critical</button>
      <button class="filter-btn" data-sev="MODERATE">Moderate</button>
      <button class="filter-btn" data-sev="LOW">Low</button>
      <input type="search" id="varSearch" class="search-input" placeholder="Filter HGVS, consequence, allele...">
    </div>
    <table id="varTable">
      <thead>
        <tr>
          <th>ID</th><th>Pos</th><th>Alleles</th><th>Type</th>
          <th>Consequence</th><th>Severity</th><th>HGVS c. / p.</th>
          <th>Biochemical Shift</th><th>Status</th>
        </tr>
      </thead>
      <tbody>{variant_rows}</tbody>
    </table>
  </section>

  <section class="card">
    <h2>Sequence Error &amp; Quality Diagnostics</h2>
    <table>
      <thead>
        <tr><th>ID</th><th>Pos</th><th>Category</th><th>Severity</th><th>Bases</th><th>Diagnosis &amp; Suggested Fix</th></tr>
      </thead>
      <tbody>{error_rows}</tbody>
    </table>
  </section>

  <section class="card">
    <h2>Applied Fixes &amp; Verification Audit Trail</h2>
    <p style="margin-top:0;color:var(--muted);font-size:0.88rem;">{html.escape(ver.summary if ver else "No fix pass executed.")}</p>
    <table>
      <thead>
        <tr><th>Fix ID</th><th>Mode</th><th>Target</th><th>Pos</th><th>Before &rarr; After</th><th>Reason</th></tr>
      </thead>
      <tbody>{fix_rows}</tbody>
    </table>
  </section>

  {crispr_section}

  <section class="card">
    <h2>Sequence Alignment &amp; Translation Diff (Ref vs Original vs Fixed)</h2>
    {alignment_block}
  </section>
</div>
<script>
(function () {{
  const buttons = document.querySelectorAll('.filter-btn');
  const search = document.getElementById('varSearch');
  const rows = Array.from(document.querySelectorAll('#varTable tbody tr[data-sev]'));
  let activeSev = 'ALL';
  function applyFilters() {{
    const q = (search && search.value || '').toLowerCase();
    for (const row of rows) {{
      const sev = row.getAttribute('data-sev') || '';
      const text = (row.textContent || '').toLowerCase();
      const sevMatch = activeSev === 'ALL' || sev === activeSev || (activeSev === 'HIGH' && sev === 'CRITICAL');
      const textMatch = !q || text.includes(q);
      row.style.display = (sevMatch && textMatch) ? '' : 'none';
    }}
  }}
  buttons.forEach(function (btn) {{
    btn.addEventListener('click', function () {{
      buttons.forEach(function (b) {{ b.classList.remove('active'); }});
      btn.classList.add('active');
      activeSev = btn.getAttribute('data-sev') || 'ALL';
      applyFilters();
    }});
  }});
  if (search) search.addEventListener('input', applyFilters);
}})();
</script>
</body>
</html>
"""


def _render_variant_rows(report: AnalysisReport) -> str:
    if not report.variants:
        return '<tr><td colspan="9" style="color:var(--muted);">No variants detected against reference.</td></tr>'
    out: list[str] = []
    for v in report.variants:
        sev = html.escape(v.severity.value)
        out.append(
            f'<tr data-sev="{sev}">'
            f"<td><code>{html.escape(v.id)}</code></td>"
            f"<td>{v.ref_pos}</td>"
            f"<td><code>{html.escape(v.ref_allele)} &rarr; {html.escape(v.alt_allele)}</code></td>"
            f"<td>{html.escape(v.variant_type.value)}</td>"
            f"<td>{html.escape(v.consequence.value)}</td>"
            f'<td><span class="badge sev-{sev}">{sev}</span></td>'
            f"<td><code>{html.escape(v.hgvs_c)}</code><br><code>{html.escape(v.hgvs_p)}</code></td>"
            f"<td>{html.escape(v.biochemical_shift or '-')}</td>"
            f"<td><strong>{html.escape(v.fix_status)}</strong></td>"
            "</tr>"
        )
    return "\n".join(out)


def _render_error_rows(report: AnalysisReport) -> str:
    if not report.errors:
        return '<tr><td colspan="6" style="color:var(--muted);">No formatting, quality, or structural errors detected.</td></tr>'
    out: list[str] = []
    for e in report.errors:
        sev = html.escape(e.severity.value)
        bases = html.escape(e.bases) if e.bases else "-"
        out.append(
            "<tr>"
            f"<td><code>{html.escape(e.id)}</code></td>"
            f"<td>{e.position}..{e.end_position}</td>"
            f"<td>{html.escape(e.category.value)}</td>"
            f'<td><span class="badge sev-{sev}">{sev}</span></td>'
            f"<td><code>{bases}</code></td>"
            f"<td>{html.escape(e.message)} <em>{html.escape(e.suggested_fix)}</em></td>"
            "</tr>"
        )
    return "\n".join(out)


def _render_fix_rows(report: AnalysisReport) -> str:
    if not report.fixes:
        return (
            '<tr><td colspan="6" style="color:var(--muted);">No sequence edits applied.</td></tr>'
        )
    out: list[str] = []
    for f in report.fixes:
        before = html.escape(f.before) if f.before else "&empty;"
        after = html.escape(f.after) if f.after else "&empty;"
        out.append(
            "<tr>"
            f"<td><code>{html.escape(f.id)}</code></td>"
            f"<td><code>{html.escape(f.mode.value)}</code></td>"
            f"<td><code>{html.escape(f.target_id)}</code></td>"
            f"<td>{f.position}..{f.end_position}</td>"
            f"<td><code>{before} &rarr; {after}</code></td>"
            f"<td>{html.escape(f.reason)}</td>"
            "</tr>"
        )
    return "\n".join(out)


def _render_crispr_section(report: AnalysisReport) -> str:
    if not report.crispr_candidates:
        return ""
    rows: list[str] = []
    for c in report.crispr_candidates:
        rows.append(
            "<tr>"
            f"<td><code>{html.escape(c.variant_id)}</code></td>"
            f"<td>{html.escape(c.strand)} (PAM <code>{html.escape(c.pam)}</code>)</td>"
            f"<td><code>{html.escape(c.spacer_20nt)}</code></td>"
            f"<td>{c.cut_site_ref_pos} ({c.distance_to_variant} bp away)</td>"
            f"<td><code style='word-break:break-all;'>{html.escape(c.hdr_template)}</code>"
            f"<br><small style='color:var(--muted);'>{html.escape(c.pam_blocking_note)}</small></td>"
            "</tr>"
        )
    return (
        '<section class="card"><h2>CRISPR / HDR Repair Design Candidates</h2>'
        "<table><thead><tr><th>Target</th><th>Strand / PAM</th><th>20-nt sgRNA Spacer</th>"
        "<th>Cut Site</th><th>HDR Donor Oligo &amp; PAM Note</th></tr></thead>"
        f"<tbody>{''.join(rows)}</tbody></table></section>"
    )


def _project_three_way_alignment(
    pre_ref: str,
    pre_q: str,
    post_ref: str,
    post_q: str,
) -> tuple[str, str, str]:
    """Align pre-fix and post-fix pairwise alignments onto one shared column grid."""
    out_ref: list[str] = []
    out_orig: list[str] = []
    out_fixed: list[str] = []
    i_pre = 0
    i_post = 0
    n_pre = len(pre_ref)
    n_post = len(post_ref)

    while i_pre < n_pre or i_post < n_post:
        if i_post < n_post and post_ref[i_post] == "-":
            out_ref.append("-")
            out_orig.append("-")
            out_fixed.append(post_q[i_post])
            i_post += 1
        elif i_pre < n_pre and pre_ref[i_pre] == "-":
            out_ref.append("-")
            out_orig.append(pre_q[i_pre])
            out_fixed.append("-")
            i_pre += 1
        elif i_pre < n_pre and i_post < n_post:
            out_ref.append(pre_ref[i_pre])
            out_orig.append(pre_q[i_pre])
            out_fixed.append(post_q[i_post])
            i_pre += 1
            i_post += 1
        elif i_pre < n_pre:
            out_ref.append(pre_ref[i_pre])
            out_orig.append(pre_q[i_pre])
            out_fixed.append("-")
            i_pre += 1
        else:
            out_ref.append(post_ref[i_post])
            out_orig.append("-")
            out_fixed.append(post_q[i_post])
            i_post += 1

    return "".join(out_ref), "".join(out_orig), "".join(out_fixed)


def _render_alignment_block(report: AnalysisReport) -> str:
    if not report.reference_sequence or not report.alignment:
        seq = html.escape(report.fixed_sequence)
        return f'<pre class="aln">Fixed sequence ({len(report.fixed_sequence)} bp):\n{seq}</pre>'

    orig_aln: AlignmentResult = report.alignment
    fixed_aln: AlignmentResult = report.post_fix_alignment or align_sequences(
        report.reference_sequence, report.fixed_sequence
    )
    cds_start = int(report.parameters.get("cds_start", 1))
    genetic_code = int(report.parameters.get("genetic_code", 1))
    ref_aa = translate_dna(
        report.reference_sequence,
        frame=((cds_start - 1) % 3) + 1,
        genetic_code=genetic_code,
    )

    has_changes = report.fixed_sequence != report.original_sequence
    if has_changes:
        r_str, q_str, f_q_str = _project_three_way_alignment(
            orig_aln.aligned_ref,
            orig_aln.aligned_query,
            fixed_aln.aligned_ref,
            fixed_aln.aligned_query,
        )
    else:
        r_str, q_str, f_q_str = orig_aln.aligned_ref, orig_aln.aligned_query, ""

    block_size = 60
    lines: list[str] = []
    max_len = len(r_str)
    for start in range(0, max_len, block_size):
        end = min(max_len, start + block_size)
        r_slice = r_str[start:end]
        q_slice = q_str[start:end]
        match_slice = "".join(
            "|" if (rc == qc and rc != "-") else (" " if (rc == "-" or qc == "-") else "*")
            for rc, qc in zip(r_slice, q_slice, strict=True)
        )
        q_html_parts: list[str] = []
        for rc, qc in zip(r_slice, q_slice, strict=True):
            esc_q = html.escape(qc)
            if rc == qc:
                q_html_parts.append(esc_q)
            else:
                q_html_parts.append(f'<span class="hl-diff">{esc_q}</span>')

        lines.append(
            f"Pos {start + 1:>5}..{end:<5}\n"
            f"Ref  : {html.escape(r_slice)}\n"
            f"Match: {match_slice}\n"
            f"Orig : {''.join(q_html_parts)}"
        )
        if has_changes:
            f_slice = f_q_str[start:end]
            f_parts: list[str] = []
            for rc, fqc in zip(r_slice, f_slice, strict=True):
                esc_f = html.escape(fqc)
                f_parts.append(esc_f if rc == fqc else f'<span class="hl-fix">{esc_f}</span>')
            lines.append(f"Fixed: {''.join(f_parts)}")
        lines.append("")

    aa_preview = html.escape(ref_aa[:120] + ("..." if len(ref_aa) > 120 else ""))
    lines.append(f"Ref Protein ({len(ref_aa)} aa): {aa_preview}")
    return f'<pre class="aln">{chr(10).join(lines)}</pre>'
