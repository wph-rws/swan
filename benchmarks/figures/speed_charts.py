#!/usr/bin/env python3
"""Draw two charts of the speed of the fork against upstream SWAN 41.51.

Reads the 6-core upstream comparison directly from
benchmarks/windows/results/suite-2026-12-01/C-upstream-6 so Chart 1 matches the
measured CSVs exactly. Chart 2 uses the verified alternating 6-core runs from
benchmarks/speed-vs-upstream.md.
"""
from __future__ import annotations

import csv
import html
import statistics
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SUITE_C6 = REPO / "benchmarks" / "windows" / "results" / "suite-2026-12-01" / "C-upstream-6"
OUT_DIR = Path(__file__).resolve().parent


def load_c6_medians() -> dict[str, tuple[float, float, float]]:
    """Return {deck: (upstream_s, fork_s, factor)} for 6-worker runs."""
    result: dict[str, tuple[float, float, float]] = {}
    # The option decks ran with NPNTS=101 in this series, so every run made
    # all its iterations; benchmarks/speed-vs-upstream.md leaves them out.
    option_decks = {"s_stopc", "s_stopc_freeze0", "s_anderson", "s_coarse"}
    for deck_dir in sorted(p for p in SUITE_C6.iterdir() if p.is_dir()):
        if deck_dir.name in option_decks:
            continue
        csvs = list(deck_dir.glob("runs-*.csv"))
        if not csvs:
            continue
        times: dict[str, list[float]] = {"upstream": [], "fork": []}
        with csvs[0].open(encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                if row["exit_code"] == "0" and int(row["workers"]) == 6:
                    if row["build"] in times:
                        times[row["build"]].append(float(row["seconds"]))
        if times["upstream"] and times["fork"]:
            u = statistics.median(times["upstream"])
            fk = statistics.median(times["fork"])
            result[deck_dir.name] = (u, fk, u / fk)
    return result


from decimal import Decimal, ROUND_HALF_UP


def round_half_up(val: float, decimals: int = 1) -> str:
    q = Decimal("1" if decimals == 0 else "0." + "0" * (decimals - 1) + "1")
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def fmt_sec(s: float) -> str:
    if s >= 100:
        return f"{round_half_up(s, 0)} s"
    if s >= 1.5:
        return f"{round_half_up(s, 1)} s"
    return f"{round_half_up(s, 2)} s"


def esc(text: str) -> str:
    return html.escape(text, quote=True)


def build_chart1_svg(meds: dict[str, tuple[float, float, float]]) -> str:
    """Horizontal bar chart of speedup on six OpenMP threads, both at -O3."""
    groups = [
        (
            "Unstructured meshes*",
            "#0D9488",  # teal-600
            "#CCFBF1",  # teal-100
            [
                ("un_500", "Unstructured 500 m, nonstationary"),
                ("u_200", "Unstructured 200 m (114k vertices)"),
                ("u_500", "Unstructured 500 m, stationary"),
            ],
        ),
        (
            "Nonstationary structured",
            "#0284C7",  # sky-600
            "#E0F2FE",  # sky-100
            [
                ("n_mud", "S&L + changing water level + mud"),
                ("n_calm", "Calm sea propagation (no wind)"),
                ("n_bsbt", "BSBT scheme"),
                ("n_sl", "S&L scheme"),
                ("n_sl_wlev_obst", "S&L + water level + obstacles"),
                ("n_sl_current", "S&L + current"),
            ],
        ),
        (
            "Stationary structured",
            "#1E40AF",  # blue-800
            "#DBEAFE",  # blue-100
            [
                ("s_current", "Strong current"),
                ("s_komen", "Voordelta baseline (Komen)"),
                ("s_obstacles", "Obstacles (3 lines)"),
                ("s_triad_spb", "Triad SPB"),
                ("s_spherical", "Spherical coordinates"),
                ("s_st6", "ST6 source terms"),
                ("s_westhuysen", "Van der Westhuysen (41.51 default)"),
                ("s_quad3_ftim", "Quadruplets (IQUAD=3) + FTIM"),
                ("s_setup", "Wave-induced set-up"),
            ],
        ),
    ]

    W = 1200
    left_margin = 330
    right_margin = 205
    plot_w = W - left_margin - right_margin
    max_val = 20.0

    # Vertical layout
    y_cursor = 148
    row_h = 34
    group_header_h = 26
    group_gap = 18

    # Pre-calculate total height
    total_rows = sum(len(items) for _, _, _, items in groups)
    plot_h = (
        total_rows * row_h
        + len(groups) * group_header_h
        + (len(groups) - 1) * group_gap
    )
    axis_y = y_cursor + plot_h + 10
    H = axis_y + 102

    def x_pos(val: float) -> float:
        return left_margin + (val / max_val) * plot_w

    parts: list[str] = []
    parts.append(f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
  <defs>
    <style>
      text {{ font-family: 'Inter', 'DejaVu Sans', sans-serif; }}
      .title {{ font-size: 26px; font-weight: 700; fill: #0F172A; letter-spacing: -0.4px; }}
      .subtitle {{ font-size: 14.5px; font-weight: 400; fill: #475569; }}
      .group-lbl {{ font-size: 12.5px; font-weight: 700; letter-spacing: 0.6px; text-transform: uppercase; }}
      .row-lbl {{ font-size: 13.5px; font-weight: 500; fill: #1E293B; }}
      .factor-lbl {{ font-size: 14px; font-weight: 700; fill: #0F172A; }}
      .time-lbl {{ font-size: 12px; font-weight: 400; fill: #64748B; }}
      .axis-lbl {{ font-size: 12px; font-weight: 500; fill: #64748B; }}
      .axis-title {{ font-size: 12.5px; font-weight: 600; fill: #475569; }}
      .footer {{ font-size: 11.5px; font-weight: 400; fill: #64748B; }}
      .badge-txt {{ font-size: 12px; font-weight: 600; fill: #0F766E; }}
    </style>
  </defs>

  <!-- Background -->
  <rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>
  <!-- Top accent stripe -->
  <rect x="0" y="0" width="{W}" height="6" fill="#0D9488"/>

  <!-- Header -->
  <text x="48" y="54" class="title">SWAN 41.51 Acceleration: Fork vs. Upstream</text>
  <text x="48" y="80" class="subtitle">Speedup factor on {total_rows} of the {len(meds)} decks of the speed suite (6 OpenMP threads, both compiled with gfortran 16.2 at -O3)</text>

  <!-- Callout pill top-right -->
  <rect x="{W - 266}" y="28" width="218" height="32" rx="16" fill="#F0FDFA" stroke="#99F6E4" stroke-width="1"/>
  <text x="{W - 157}" y="48.5" text-anchor="middle" class="badge-txt">{min(f for _, _, f in meds.values()):.1f}× to {max(f for _, _, f in meds.values()):.1f}× across {len(meds)} decks</text>

  <!-- Divider -->
  <line x1="48" y1="100" x2="{W - 48}" y2="100" stroke="#E2E8F0" stroke-width="1"/>
''')

    # Vertical gridlines
    ticks = [0, 1, 5, 10, 15, 20]
    parts.append('  <!-- Gridlines -->')
    for t in ticks:
        gx = x_pos(t)
        if t == 1:
            parts.append(
                f'  <line x1="{gx:.1f}" y1="126" x2="{gx:.1f}" y2="{axis_y}" '
                f'stroke="#94A3B8" stroke-width="1.5" stroke-dasharray="4 3"/>'
            )
            parts.append(
                f'  <text x="{gx:.1f}" y="120" text-anchor="middle" '
                f'style="font-size: 11px; font-weight: 600; fill: #64748B;">1× (upstream)</text>'
            )
        elif t == 0:
            parts.append(
                f'  <line x1="{gx:.1f}" y1="126" x2="{gx:.1f}" y2="{axis_y}" '
                f'stroke="#CBD5E1" stroke-width="1.2"/>'
            )
        else:
            parts.append(
                f'  <line x1="{gx:.1f}" y1="126" x2="{gx:.1f}" y2="{axis_y}" '
                f'stroke="#F1F5F9" stroke-width="1.2"/>'
            )

    # Bars by group
    y = y_cursor
    for g_idx, (g_title, color, tint, items) in enumerate(groups):
        # Group header
        parts.append(f'  <!-- Group: {esc(g_title)} -->')
        parts.append(
            f'  <rect x="48" y="{y - 14}" width="10" height="10" rx="2.5" fill="{color}"/>'
        )
        parts.append(
            f'  <text x="66" y="{y - 4.5}" class="group-lbl" fill="{color}">{esc(g_title)}</text>'
        )
        y += group_header_h

        for deck_key, label in sorted(items, key=lambda it: -meds[it[0]][2]):
            u_s, f_s, fac = meds[deck_key]
            bar_x = x_pos(0)
            bar_w = max(4.0, x_pos(fac) - bar_x)
            bar_y = y - 15
            bar_h = 22

            # Subtle alternating/track bar background
            parts.append(
                f'  <rect x="{bar_x:.1f}" y="{bar_y}" width="{plot_w:.1f}" height="{bar_h}" '
                f'rx="4" fill="#F8FAFC"/>'
            )
            # Actual speedup bar
            parts.append(
                f'  <rect x="{bar_x:.1f}" y="{bar_y}" width="{bar_w:.1f}" height="{bar_h}" '
                f'rx="4" fill="{color}"/>'
            )
            # Left label
            parts.append(
                f'  <text x="{left_margin - 14}" y="{y + 1}" text-anchor="end" class="row-lbl">{esc(label)}</text>'
            )
            # Right value: factor + exact times
            val_x = bar_x + bar_w + 10
            time_str = f"({fmt_sec(u_s)} → {fmt_sec(f_s)})"
            fac_str = f"{fac:.1f}×"
            time_offset = 50 if fac >= 10.0 else 42
            parts.append(
                f'  <text x="{val_x:.1f}" y="{y + 1}" class="factor-lbl">{fac_str}</text>'
            )
            parts.append(
                f'  <text x="{val_x + time_offset:.1f}" y="{y + 0.5}" class="time-lbl">{esc(time_str)}</text>'
            )
            y += row_h

        if g_idx < len(groups) - 1:
            y += group_gap

    # Bottom axis line & ticks
    parts.append(
        f'  <line x1="{left_margin}" y1="{axis_y}" x2="{left_margin + plot_w}" y2="{axis_y}" '
        f'stroke="#CBD5E1" stroke-width="1.2"/>'
    )
    for t in [0, 5, 10, 15, 20]:
        gx = x_pos(t)
        parts.append(
            f'  <text x="{gx:.1f}" y="{axis_y + 18}" text-anchor="middle" class="axis-lbl">{t}×</text>'
        )
    parts.append(
        f'  <text x="{left_margin + plot_w / 2:.1f}" y="{axis_y + 38}" text-anchor="middle" class="axis-title">'
        f'Speedup over upstream TU Delft SWAN 41.51 (-O3)</text>'
    )

    # Footer
    foot_y = axis_y + 62
    parts.append(
        f'  <line x1="48" y1="{foot_y - 12}" x2="{W - 48}" y2="{foot_y - 12}" stroke="#E2E8F0" stroke-width="1"/>'
    )
    parts.append(
        f'  <text x="48" y="{foot_y + 6}" class="footer">'
        f'Measured on native Windows · Intel Core Ultra 9 185H (6 P-cores) · MSYS2 gfortran 16.2 · fork 6cfde02 vs. upstream 43e9bbb · median of 3 alternating runs.'
        f'</text>'
    )
    parts.append(
        f'  <text x="48" y="{foot_y + 24}" class="footer">'
        f'*On unstructured OpenMP grids, upstream output varies between runs (BF-17); the fork is deterministic. Source: github.com/wph-rws/swan'
        f'</text>'
    )

    parts.append("</svg>\n")
    return "\n".join(parts)


def build_chart2_svg() -> str:
    """Before/after visual for 4 realistic coastal & validation workloads (6 OpenMP threads, -O3)."""
    # Every entry is an exact alternating 6-core comparison against upstream 43e9bbb (-O3)
    # from benchmarks/speed-vs-upstream.md:
    # 1. Operational so-rp (23 Nov, d596a10): 192.9 s -> 23.4 s (8.24x)
    # 2. Columbia River chain (24 Nov, 70e397a, mean of 2 rounds): 2069.4 s (34.5 min) -> 428.2 s (7.1 min) (4.83x)
    # 3. Puerto Rico La Parguera (24 Nov, 70e397a, median of 3): 75.37 s -> 16.26 s (4.64x)
    # 4. Voordelta unstructured 200 m (1-2 Dec, 6cfde02, median of 3): 142.98 s -> 8.55 s (16.72x)
    cases = [
        {
            "title": "Voordelta Unstructured (200 m)",
            "detail": "114,426 vertices · stationary · OpenMP",
            "up_s": 142.977,
            "fk_s": 8.549,
            "up_lbl": "2 min 23 s (143.0 s)",
            "fk_lbl": "8.5 s",
            "factor": 16.7,
            "accent": "#0D9488",
        },
        {
            "title": "Eastern Scheldt (so-rp)",
            "detail": "249 × 578 curvilinear · 38 iters · Eastern Scheldt Barrier",
            "up_s": 192.9,
            "fk_s": 23.4,
            "up_lbl": "3 min 13 s (192.9 s)",
            "fk_lbl": "23.4 s",
            "factor": 8.2,
            "accent": "#0D9488",
        },
        {
            "title": "Columbia River Validation Chain",
            "detail": "21 h × 4 nested grids (84 runs) · buoy validation",
            "up_s": 2069.4,
            "fk_s": 428.2,
            "up_lbl": "34 min 29 s",
            "fk_lbl": "7 min 08 s",
            "factor": 4.8,
            "accent": "#0D9488",
        },
        {
            "title": "La Parguera, Puerto Rico",
            "detail": "284 × 450 curvilinear (6 m) · 12 h nonstationary + tide",
            "up_s": 75.37,
            "fk_s": 16.26,
            "up_lbl": "1 min 15 s (75.4 s)",
            "fk_lbl": "16.3 s",
            "factor": 4.6,
            "accent": "#0D9488",
        },
    ]

    W = 1200
    H = 680
    card_x = 48
    card_w = W - 96
    bar_x = 440
    bar_max_w = 500

    parts: list[str] = []
    parts.append(f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
  <defs>
    <style>
      text {{ font-family: 'Inter', 'DejaVu Sans', sans-serif; }}
      .title {{ font-size: 26px; font-weight: 700; fill: #0F172A; letter-spacing: -0.4px; }}
      .subtitle {{ font-size: 14.5px; font-weight: 400; fill: #475569; }}
      .case-title {{ font-size: 16px; font-weight: 700; fill: #0F172A; }}
      .case-detail {{ font-size: 12.5px; font-weight: 400; fill: #64748B; }}
      .bar-tag {{ font-size: 11.5px; font-weight: 600; fill: #475569; }}
      .time-val {{ font-size: 13px; font-weight: 600; fill: #334155; }}
      .time-val-fk {{ font-size: 13.5px; font-weight: 700; fill: #0F172A; }}
      .speedup-num {{ font-size: 28px; font-weight: 800; letter-spacing: -0.6px; }}
      .speedup-sub {{ font-size: 11.5px; font-weight: 600; fill: #64748B; text-transform: uppercase; letter-spacing: 0.6px; }}
      .legend {{ font-size: 13px; font-weight: 500; fill: #334155; }}
      .footer {{ font-size: 11.5px; font-weight: 400; fill: #64748B; }}
    </style>
  </defs>

  <rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>
  <rect x="0" y="0" width="{W}" height="6" fill="#0D9488"/>

  <text x="48" y="54" class="title">Real-World Coastal Runs: Wall-Clock Time Cut by 78–94%</text>
  <text x="48" y="80" class="subtitle">Direct alternating runs against upstream SWAN 41.51 (6 OpenMP threads on performance cores, gfortran 16.2, both at -O3)</text>

  <!-- Legend -->
  <rect x="48" y="102" width="14" height="14" rx="3" fill="#CBD5E1"/>
  <text x="70" y="114" class="legend">Upstream SWAN 41.51 (-O3) — scaled to 100% per case</text>
  <rect x="445" y="102" width="14" height="14" rx="3" fill="#0D9488"/>
  <text x="467" y="114" class="legend">Fork (wph-rws/swan, -O3)</text>

  <line x1="48" y1="130" x2="{W - 48}" y2="130" stroke="#E2E8F0" stroke-width="1"/>
''')

    y = 148
    card_h = 104
    card_gap = 14

    for c in cases:
        ratio = c["fk_s"] / c["up_s"]
        fk_w = max(10.0, bar_max_w * ratio)
        saved_pct = (1.0 - ratio) * 100.0
        accent = c["accent"]

        parts.append(f'''  <!-- Case: {esc(c["title"])} -->
  <rect x="{card_x}" y="{y}" width="{card_w}" height="{card_h}" rx="10" fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1"/>
  <rect x="{card_x}" y="{y}" width="5" height="{card_h}" rx="2.5" fill="{accent}"/>

  <text x="{card_x + 22}" y="{y + 42}" class="case-title">{esc(c["title"])}</text>
  <text x="{card_x + 22}" y="{y + 64}" class="case-detail">{esc(c["detail"])}</text>

  <!-- Upstream bar (100%) -->
  <rect x="{bar_x}" y="{y + 22}" width="{bar_max_w}" height="24" rx="4" fill="#CBD5E1"/>
  <text x="{bar_x + bar_max_w - 10}" y="{y + 38.5}" text-anchor="end" class="time-val">{esc(c["up_lbl"])}</text>

  <!-- Fork bar (proportional) -->
  <rect x="{bar_x}" y="{y + 56}" width="{bar_max_w}" height="24" rx="4" fill="#F1F5F9"/>
  <rect x="{bar_x}" y="{y + 56}" width="{fk_w:.1f}" height="24" rx="4" fill="{accent}"/>
  <text x="{bar_x + fk_w + 10:.1f}" y="{y + 72.5}" class="time-val-fk">{esc(c["fk_lbl"])}  <tspan style="font-weight: 500; fill: #64748B;">(−{saved_pct:.0f}% time)</tspan></text>

  <!-- Speedup callout on right -->
  <line x1="{W - 208}" y1="{y + 18}" x2="{W - 208}" y2="{y + card_h - 18}" stroke="#E2E8F0" stroke-width="1"/>
  <text x="{W - 128}" y="{y + 55}" text-anchor="middle" class="speedup-num" fill="{accent}">{c["factor"]:.1f}×</text>
  <text x="{W - 128}" y="{y + 76}" text-anchor="middle" class="speedup-sub">faster</text>
''')
        y += card_h + card_gap

    foot_y = H - 40
    parts.append(
        f'  <line x1="48" y1="{foot_y - 16}" x2="{W - 48}" y2="{foot_y - 16}" stroke="#E2E8F0" stroke-width="1"/>'
    )
    parts.append(
        f'  <text x="48" y="{foot_y + 2}" class="footer">'
        f'Native Windows · Intel Core Ultra 9 185H (6 P-cores) · MSYS2 gfortran 16.2 · commits d596a10 (so-rp), 70e397a (Columbia River, Puerto Rico), 6cfde02 (unstructured).'
        f'</text>'
    )
    parts.append(
        f'  <text x="48" y="{foot_y + 20}" class="footer">'
        f'All fork outputs verified against upstream (mm-level rms in Hs, aside from documented bug fixes) and independent of thread count. github.com/wph-rws/swan'
        f'</text>'
    )
    parts.append("</svg>\n")
    return "\n".join(parts)


def render_png(svg_path: Path, png_path: Path, width: int = 2400) -> None:
    cmd = [
        "Rscript",
        "-e",
        f'rsvg::rsvg_png("{svg_path}", "{png_path}", width = {width})',
    ]
    subprocess.run(cmd, check=True)


def main() -> None:
    meds = load_c6_medians()
    if not meds:
        raise SystemExit(f"No CSVs found in {SUITE_C6}")


    png = "--png" in sys.argv[1:]
    for name, svg in (("speed_suite", build_chart1_svg(meds)),
                      ("speed_real_cases", build_chart2_svg())):
        path = OUT_DIR / f"{name}.svg"
        path.write_text(svg, encoding="utf-8")
        print(f"Wrote {path}")
        if png:
            render_png(path, path.with_suffix(".png"), width=2400)
            print(f"Wrote {path.with_suffix('.png')}")


if __name__ == "__main__":
    main()
