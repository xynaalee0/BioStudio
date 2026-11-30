"""Inline vector SVG charts for mutation lollipop tracks and Phred quality profiles."""

from __future__ import annotations

import html

from biotool.models import SequenceError, Severity, VariantCall

_SEV_COLORS: dict[Severity, str] = {
    Severity.CRITICAL: "var(--svg-high,#dc2626)",
    Severity.HIGH: "var(--svg-high,#dc2626)",
    Severity.MODERATE: "var(--svg-mod,#d97706)",
    Severity.LOW: "var(--svg-low,#0d9488)",
    Severity.INFO: "var(--svg-muted,#64748b)",
}


def render_lollipop_svg(
    seq_length: int,
    variants: list[VariantCall],
    errors: list[SequenceError],
    cds_intervals: list[tuple[int, int]] | None = None,
    width: int = 920,
    height: int = 235,
) -> str:
    """Render a crisp inline SVG mutation & error distribution lollipop track."""
    span = max(1, seq_length)
    pad_l = 60
    pad_r = 60
    track_w = width - pad_l - pad_r
    base_y = height - 48

    def x_at(pos: int) -> float:
        clamped = max(1, min(span, pos))
        if span == 1:
            return pad_l + track_w / 2
        return pad_l + ((clamped - 1) / (span - 1)) * track_w

    parts: list[str] = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" height="{height}" '
        'role="img" aria-label="Mutation and Error Distribution Lollipop Track" '
        'xmlns="http://www.w3.org/2000/svg" '
        'style="background:var(--svg-bg,#f8fafc);border:1px solid var(--svg-border,#e2e8f0);'
        'border-radius:14px;">',
        # Backbone line
        f'<line x1="{pad_l}" y1="{base_y}" x2="{width - pad_r}" y2="{base_y}" '
        'stroke="var(--svg-track,#cbd5e1)" stroke-width="8" stroke-linecap="round"/>',
    ]

    # CDS intervals highlight
    if cds_intervals:
        for s, e in cds_intervals:
            x1 = x_at(s)
            x2 = max(x1 + 4, x_at(e))
            parts.append(
                f'<rect x="{x1:.1f}" y="{base_y - 7}" width="{x2 - x1:.1f}" height="14" '
                'rx="6" fill="var(--svg-cds,#0f766e)" opacity="0.28">'
                f"<title>CDS {s}..{e} bp</title></rect>"
            )
    else:
        parts.append(
            f'<rect x="{pad_l}" y="{base_y - 6}" width="{track_w}" height="12" '
            'rx="6" fill="var(--svg-cds,#0f766e)" opacity="0.24">'
            "<title>Sequence Span</title></rect>"
        )

    # Coordinate ticks
    tick_count = min(6, max(2, span))
    for t in range(tick_count):
        pos = 1 + round((t / (tick_count - 1)) * (span - 1)) if tick_count > 1 else 1
        tx = x_at(pos)
        parts.append(
            f'<line x1="{tx:.1f}" y1="{base_y + 8}" x2="{tx:.1f}" y2="{base_y + 14}" '
            'stroke="var(--svg-muted,#64748b)" stroke-width="1.5"/>'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{base_y + 29}" text-anchor="middle" '
            'font-family="ui-monospace,Consolas,monospace" font-size="12" font-weight="600" '
            'fill="var(--svg-muted,#475569)">'
            f"{pos} bp</text>"
        )

    # Plot QC errors below/above baseline as purple diamonds
    non_info_errors = [e for e in errors if e.severity != Severity.INFO]
    for idx, err in enumerate(non_info_errors):
        ex = x_at(err.position)
        stem_y = base_y - (36 + (idx % 3) * 20)
        tip = html.escape(f"{err.id}: {err.category.value} @ {err.position} ({err.message})")
        parts.append(
            f'<line x1="{ex:.1f}" y1="{base_y - 5}" x2="{ex:.1f}" y2="{stem_y}" '
            'stroke="var(--svg-err,#7c3aed)" stroke-width="1.8" stroke-dasharray="3,2"/>'
        )
        parts.append(
            f'<polygon points="{ex:.1f},{stem_y - 7} {ex + 6:.1f},{stem_y} '
            f'{ex:.1f},{stem_y + 7} {ex - 6:.1f},{stem_y}" '
            'fill="var(--svg-err,#7c3aed)" stroke="var(--svg-hollow,#ffffff)" stroke-width="1.5">'
            f"<title>{tip}</title></polygon>"
        )

    # Plot variants with staggered stem heights to reduce collisions
    tiers = [66, 102, 138, 84, 120]
    for idx, var in enumerate(variants):
        vx = x_at(var.ref_pos)
        top_y = base_y - tiers[idx % len(tiers)]
        color = _SEV_COLORS.get(var.severity, "var(--svg-low,#0d9488)")
        repaired = var.fix_status == "REVERTED"
        stroke_dash = 'stroke-dasharray="4,2"' if repaired else ""
        fill = "var(--svg-hollow,#ffffff)" if repaired else color
        tip = html.escape(
            f"{var.id} ({var.fix_status}): {var.consequence.value} | "
            f"{var.hgvs_c} {var.hgvs_p}"
        )
        parts.append(
            f'<line x1="{vx:.1f}" y1="{base_y - 5}" x2="{vx:.1f}" y2="{top_y}" '
            f'stroke="{color}" stroke-width="2.2" {stroke_dash}/>'
        )
        parts.append(
            f'<circle cx="{vx:.1f}" cy="{top_y}" r="7.5" fill="{fill}" '
            f'stroke="{color}" stroke-width="2.5"><title>{tip}</title></circle>'
        )
        if len(variants) <= 18:
            label = html.escape(var.hgvs_p if var.hgvs_p != "p.?" else var.hgvs_c)
            anchor = (
                "start"
                if vx < pad_l + 75
                else ("end" if vx > width - pad_r - 75 else "middle")
            )
            parts.append(
                f'<text x="{vx:.1f}" y="{top_y - 12}" text-anchor="{anchor}" '
                'font-family="ui-monospace,Consolas,monospace" font-size="11.5" font-weight="600" '
                'fill="var(--svg-text,#1e293b)">'
                f"{label}</text>"
            )

    # Legend
    legend_items = [
        ("High Impact", "var(--svg-high,#dc2626)"),
        ("Moderate", "var(--svg-mod,#d97706)"),
        ("Low Impact", "var(--svg-low,#0d9488)"),
        ("QC Error", "var(--svg-err,#7c3aed)"),
    ]
    lx = pad_l
    for label, color in legend_items:
        parts.append(f'<circle cx="{lx}" cy="20" r="5.5" fill="{color}"/>')
        parts.append(
            f'<text x="{lx + 11}" y="24" font-family="system-ui,sans-serif" '
            f'font-size="12" font-weight="600" fill="var(--svg-legend,#334155)">{label}</text>'
        )
        lx += 135

    parts.append("</svg>")
    return "\n".join(parts)


def render_phred_svg(
    qualities: list[int],
    min_phred: int = 20,
    width: int = 920,
    height: int = 140,
) -> str:
    """Render per-base or binned Phred quality profile SVG with Q threshold line."""
    if not qualities:
        return ""

    pad_l = 44
    pad_r = 20
    pad_t = 18
    pad_b = 26
    plot_w = width - pad_l - pad_r
    plot_h = height - pad_t - pad_b
    max_q = max(42, max(qualities) + 2)

    # Bin into <= 120 bars so long reads render crisply
    bins = min(len(qualities), 120)
    step = len(qualities) / bins
    bar_vals: list[float] = []
    for b in range(bins):
        s = int(b * step)
        e = max(s + 1, int((b + 1) * step))
        chunk = qualities[s:e]
        bar_vals.append(sum(chunk) / len(chunk))

    bar_w = plot_w / len(bar_vals)
    q_line_y = pad_t + plot_h * (1 - min(max_q, min_phred) / max_q)

    parts: list[str] = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" height="{height}" '
        'role="img" aria-label="Phred Base Quality Profile" '
        'xmlns="http://www.w3.org/2000/svg" '
        'style="background:var(--svg-bg,#f8fafc);border:1px solid var(--svg-border,#e2e8f0);'
        'border-radius:12px;">',
    ]

    for idx, q in enumerate(bar_vals):
        bh = max(2.0, (q / max_q) * plot_h)
        bx = pad_l + idx * bar_w
        by = pad_t + plot_h - bh
        color = "var(--svg-low,#0d9488)" if q >= min_phred else "var(--svg-high,#dc2626)"
        parts.append(
            f'<rect x="{bx:.1f}" y="{by:.1f}" width="{max(1.5, bar_w - 1):.1f}" '
            f'height="{bh:.1f}" fill="{color}" opacity="0.82">'
            f"<title>Bin {idx + 1}: mean Q{q:.1f}</title></rect>"
        )

    parts.append(
        f'<line x1="{pad_l}" y1="{q_line_y:.1f}" x2="{width - pad_r}" y2="{q_line_y:.1f}" '
        'stroke="var(--svg-qline,#b91c1c)" stroke-width="1.3" stroke-dasharray="4,3"/>'
    )
    parts.append(
        f'<text x="6" y="{q_line_y + 4:.1f}" font-family="ui-monospace,monospace" '
        f'font-size="10" fill="var(--svg-qline,#b91c1c)">Q{min_phred}</text>'
    )
    parts.append(
        f'<text x="{pad_l}" y="{height - 7}" font-family="system-ui,sans-serif" '
        f'font-size="10" fill="var(--svg-muted,#475569)">'
        f"Read Position (1 .. {len(qualities)} bp)</text>"
    )
    parts.append("</svg>")
    return "\n".join(parts)
