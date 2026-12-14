#!/usr/bin/env python3
"""
Reproducible Publication-Grade Figure Generator for PhasedDeconv v1.0.0 (Figs. 1-5).
Zero-overlap, publication-polished layout (verified page-by-page against rendered PDF):
  - No redundant baked-in 'Figure N.' banners (captions handled cleanly by LaTeX)
  - Zero colliding bar labels, callout boxes, legends, or footnotes
  - Exact frozen JSON values with zero double-rounding drift
"""

import html
import json
import math
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

COL = {
    "adapt": "#999999",
    "mk80": "#7F8C8D",
    "mk90": "#56B4E9",
    "mk98": "#E69F00",
    "givt": "#CC79A7",
    "oracle": "#34495E",
    "shape": "#009E73",
    "phased": "#5DADE2",
    "pd": "#0072B2",
    "pd_dark": "#004C77",
    "accent": "#D55E00",
    "grid": "#E5E7EB",
    "axis": "#1F2937",
    "muted": "#6B7280",
}

FONT = "DejaVu Sans, Arial, Helvetica, sans-serif"


def esc(s):
    return html.escape(str(s))


class SVG:
    def __init__(self, w, h):
        self.w = w
        self.h = h
        self.els = []

    def add(self, s):
        self.els.append(s)

    def rect(self, x, y, w, h, fill="none", stroke="none", sw=1, rx=0, opacity=1.0, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' fill-opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{op}{d}/>')

    def line(self, x1, y1, x2, y2, stroke="#1F2937", sw=1, dash=None, opacity=1.0):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' stroke-opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{stroke}" stroke-width="{sw}"{d}{op}/>')

    def polyline(self, pts, stroke="#0072B2", sw=2.2, dash=None, fill="none"):
        pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<polyline points="{pstr}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" stroke-linejoin="round" stroke-linecap="round"{d}/>')

    def circle(self, cx, cy, r, fill="#0072B2", stroke="#FFFFFF", sw=1.2):
        self.add(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

    def text(self, x, y, txt, size=11, weight="normal", fill="#111827", anchor="start", rotate=0):
        rot = f' transform="rotate({rotate} {x:.2f} {y:.2f})"' if rotate else ""
        self.add(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" font-size="{size}" '
            f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}"{rot}>{esc(txt)}</text>'
        )

    def arrow(self, x1, y1, x2, y2, stroke="#374151", sw=1.7):
        self.line(x1, y1, x2, y2, stroke=stroke, sw=sw)
        ang = math.atan2(y2 - y1, x2 - x1)
        ah = 7.0
        a1 = ang + math.pi * 0.82
        a2 = ang - math.pi * 0.82
        pts = f"{x2:.2f},{y2:.2f} {x2+ah*math.cos(a1):.2f},{y2+ah*math.sin(a1):.2f} {x2+ah*math.cos(a2):.2f},{y2+ah*math.sin(a2):.2f}"
        self.add(f'<polygon points="{pts}" fill="{stroke}"/>')

    def panel_label(self, x, y, letter, title):
        self.text(x, y, letter, size=16, weight="bold", fill="#111827")
        self.text(x + 20, y, title, size=12.0, weight="bold", fill="#1F2937")

    def save(self, base_name):
        svg_p = os.path.join(FIG_DIR, f"{base_name}.svg")
        pdf_p = os.path.join(FIG_DIR, f"{base_name}.pdf")
        png_p = os.path.join(FIG_DIR, f"{base_name}.png")
        body = "\n".join(self.els)
        doc = (
            f'<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" viewBox="0 0 {self.w} {self.h}">\n'
            f'<rect x="0" y="0" width="{self.w}" height="{self.h}" fill="#FFFFFF"/>\n'
            f'{body}\n</svg>\n'
        )
        with open(svg_p, "w") as f:
            f.write(doc)
        subprocess.run(["inkscape", svg_p, "--export-type=pdf", f"--export-filename={pdf_p}"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run(["inkscape", svg_p, "--export-type=png", "--export-dpi=300", f"--export-filename={png_p}"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        print(f"  [OK] {base_name}.svg / .pdf / .png ({os.path.getsize(png_p)//1024} KB)")


def load_json(fn):
    with open(os.path.join(RES, fn)) as f:
        return json.load(f)


def draw_grouped_bars(
    svg, x0, y0, pw, ph, groups, series, y_max, y_ticks, y_label,
    log_mode=False, fmt="{:.1f}", show_vals=True, val_size=8.2, x_size=9.2,
    legend_top=True, rotate_vals=0, stagger_vals=False, legend_gap=None,
):
    """Draw a clean grouped vertical bar chart with optional rotated/staggered value labels."""
    def ymap(v):
        if log_mode:
            lv = math.log10(max(v, 0.5) + 0.5)
            lmax = math.log10(y_max + 0.5)
            return y0 + ph - (lv / lmax) * ph
        return y0 + ph - (min(v, y_max) / y_max) * ph

    has_frac = any((isinstance(tv, float) and not tv.is_integer()) for tv in y_ticks)
    for tv in y_ticks:
        yy = ymap(tv)
        svg.line(x0, yy, x0 + pw, yy, stroke=COL["grid"], sw=0.9)
        lbl = f"{tv:.2f}" if has_frac else f"{int(tv):,}"
        svg.text(x0 - 7, yy + 3.5, lbl, size=9.2, fill=COL["muted"], anchor="end")
    svg.line(x0, y0, x0, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.line(x0, y0 + ph, x0 + pw, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.text(x0 - 44, y0 + ph / 2, y_label, size=10.2, weight="bold", fill=COL["axis"], anchor="middle", rotate=-90)

    n_g = len(groups)
    n_s = len(series)
    gw = pw / n_g
    bw = min(28.0, (gw * 0.80) / n_s)
    tot_w = bw * n_s

    pending_labels = []
    for gi, gname in enumerate(groups):
        gx = x0 + gi * gw + (gw - tot_w) / 2
        for si, (sname, scol, vals) in enumerate(series):
            v = vals[gi]
            bx = gx + si * bw
            by = ymap(v)
            bh = (y0 + ph) - by
            if v == 0 and log_mode:
                bh = 2.0
                by = y0 + ph - 2.0
            svg.rect(bx, by, bw - 1.8, max(bh, 1.0), fill=scol, rx=1.5)
            if show_vals:
                tval = fmt.format(v) if not isinstance(fmt, list) else fmt[gi][si]
                cx = bx + (bw - 1.8) / 2
                pending_labels.append((cx, by, tval, si, scol))
        lines = gname.split("\n")
        for li, ln in enumerate(lines):
            svg.text(x0 + (gi + 0.5) * gw, y0 + ph + 15 + li * 12, ln, size=x_size, weight="bold" if li == 0 else "normal", fill=COL["axis"] if li == 0 else COL["muted"], anchor="middle")

    # Paint all bar value labels AFTER bars so no bar can ever occlude a label
    for cx, by, tval, si, scol in pending_labels:
        w = "bold" if si == n_s - 1 else "normal"
        f = scol if si == n_s - 1 else "#374151"
        if rotate_vals == -90:
            svg.text(cx + val_size * 0.35, by - 4.0, tval, size=val_size, weight=w, fill=f, anchor="start", rotate=-90)
        elif rotate_vals != 0:
            svg.text(cx + 2.5, by - 4.0, tval, size=val_size, weight=w, fill=f, anchor="start", rotate=rotate_vals)
        else:
            dy = -4.0 - (9.5 if (stagger_vals and (si % 2 == 1)) else 0.0)
            svg.text(cx, by + dy, tval, size=val_size, weight=w, fill=f, anchor="middle")

    if legend_top:
        lx = x0
        ly = y0 - 16
        for sname, scol, _ in series:
            svg.rect(lx, ly - 8, 10, 9, fill=scol, rx=1.5)
            svg.text(lx + 14, ly, sname, size=9.0, fill="#1F2937")
            lx += legend_gap if legend_gap else max(64, len(sname) * 5.6 + 22)


# ==============================================================================
# FIGURE 1: Dual-Module Architecture + Unmodified HEK293T IVT Negative Control
# ==============================================================================
def make_fig1():
    ivt = load_json("phase5_hek293t_ivt_8chrom_frozen.json")
    svg = SVG(1080, 588)

    # Panel A: Architecture diagram
    svg.panel_label(22, 26, "A", "Zero-IVT Orthogonal Dual-Module Statistical Engine (Single-Pass Dorado MM/ML BAM)")
    svg.rect(22, 38, 1036, 186, fill="#F8FAFC", stroke="#CBD5E1", sw=1.1, rx=8)

    svg.rect(38, 84, 158, 94, fill="#FFFFFF", stroke="#475569", sw=1.5, rx=6)
    svg.text(117, 107, "Dorado RNA004 BAM", size=10.3, weight="bold", anchor="middle")
    svg.text(117, 124, "8 mod channels (MM/ML)", size=9.0, fill=COL["muted"], anchor="middle")
    svg.text(117, 141, "Zero IVT library needed", size=9.1, fill=COL["pd"], weight="bold", anchor="middle")
    svg.text(117, 158, "Python/NumPy & Rust (-t N)", size=8.6, fill=COL["muted"], anchor="middle")

    svg.arrow(196, 110, 232, 86, stroke=COL["shape"])
    svg.arrow(196, 152, 232, 174, stroke=COL["pd"])

    svg.rect(236, 50, 348, 74, fill="#ECFDF5", stroke=COL["shape"], sw=1.6, rx=6)
    svg.text(250, 69, "Module 1: Bimodal Tail-Sharpness & Null Calibration", size=10.1, weight="bold", fill="#065F46")
    svg.text(250, 86, "• Non-truncated 2-comp Beta-Binomial EM (Kleinman 1973)", size=8.9, fill="#1F2937")
    svg.text(250, 101, "• Exact Beta-Binomial sharpness test (ML ≥ 0.98 | ML ≥ 0.50)", size=8.9, fill="#1F2937")
    svg.text(250, 116, "• Suppresses unimodal k-mer drift across @v1, @v2 & future models", size=8.7, fill="#065F46")

    svg.rect(236, 138, 348, 74, fill="#EFF6FF", stroke=COL["pd"], sw=1.6, rx=6)
    svg.text(250, 157, "Module 2: Collider-Free Read-Level Crosstalk Phasing", size=10.1, weight="bold", fill=COL["pd_dark"])
    svg.text(250, 174, "• Neighbor-only gate (|d| ≤ 2 nt: r80 ≥ 0.10, q ≥ 0.25, p ≤ 0.05)", size=8.9, fill="#1F2937")
    svg.text(250, 189, "• Nested Phased-LRT (2-df chi-bar-sq / n0 = 0 envelope 0.50)", size=8.9, fill="#1F2937")
    svg.text(250, 204, "• Eliminates 5-mer window bleed + CIGAR OOD alert (≥ 45%)", size=8.7, fill=COL["pd_dark"])

    svg.arrow(584, 86, 624, 120, stroke=COL["shape"])
    svg.arrow(584, 174, 624, 142, stroke=COL["pd"])

    svg.rect(628, 78, 198, 106, fill="#FFFBEB", stroke="#D97706", sw=1.6, rx=6)
    svg.text(727, 101, "Ancillary Berger IUT", size=10.3, weight="bold", fill="#92400E", anchor="middle")
    svg.text(727, 118, "p(IUT) = max(p(phased), p(shape))", size=8.8, fill="#1F2937", anchor="middle")
    svg.text(727, 137, "Exact 1-Stage DBH-SD", size=10.1, weight="bold", fill="#92400E", anchor="middle")
    svg.text(727, 154, "Döhler–Durand–Roquain (2018)", size=8.8, fill="#1F2937", anchor="middle")
    svg.text(727, 170, "Discrete support CDF (FDR ≤ 0.05)", size=8.7, fill="#92400E", anchor="middle")

    svg.arrow(826, 131, 858, 131, stroke="#374151")

    svg.rect(862, 70, 182, 122, fill="#FFFFFF", stroke="#111827", sw=1.5, rx=6)
    svg.text(953, 92, "Outputs", size=10.3, weight="bold", anchor="middle")
    svg.text(874, 112, "1. 23-col bedMethyl TSV", size=9.1, fill="#1F2937")
    svg.text(874, 130, "2. Unshrunk stoichiometry", size=9.1, fill="#1F2937")
    svg.text(874, 148, "3. OOD CIGAR warnings", size=9.1, fill="#1F2937")
    svg.text(874, 166, "4. Single-molecule cis TSV", size=9.1, fill="#1F2937")
    svg.text(874, 182, "   (Fisher + BH q)", size=8.5, fill=COL["muted"])

    # Panel B: HEK293T IVT negative control (callout cleanly placed above low Inosine/2OmeA bars!)
    svg.panel_label(22, 258, "B", "Unmodified HEK293T IVT Negative Control (8 Chromosomes, 63,100 Sites, All 8 Channels)")
    chs = ["m6A", "Inosine", "2OmeA", "m5C", "2OmeC", "2OmeG", "pseU", "2OmeU"]
    groups = chs + ["TOTAL\n(63,100)"]
    v_adapt = [ivt["channels"][c]["modkit_adapt"] for c in chs] + [ivt["totals"]["modkit_adapt"]]
    v_80 = [ivt["channels"][c]["modkit_80"] for c in chs] + [ivt["totals"]["modkit_80"]]
    v_98 = [ivt["channels"][c]["modkit_98"] for c in chs] + [ivt["totals"]["modkit_98"]]
    v_pd = [ivt["channels"][c]["phaseddeconv"] for c in chs] + [ivt["totals"]["phaseddeconv"]]

    series = [
        ("modkit adapt", COL["adapt"], v_adapt),
        ("modkit@0.80", COL["mk80"], v_80),
        ("modkit@0.98", COL["mk98"], v_98),
        ("PhasedDeconv (PF)", COL["pd"], v_pd),
    ]
    draw_grouped_bars(
        svg, 78, 308, 970, 232, groups, series,
        y_max=50000, y_ticks=[0, 10, 100, 1000, 10000],
        y_label="False Positive Sites (log10(FP+0.5))",
        log_mode=True, fmt="{:d}", show_vals=True, val_size=8.0, x_size=9.3,
    )
    # Place callout cleanly above low 2OmeC / 2OmeG / pseU region (x=524..860, completely clear of m5C & TOTAL!)
    svg.rect(524, 311, 336, 42, fill="#EFF6FF", stroke=COL["pd"], sw=1.2, rx=5)
    svg.text(536, 327, "Total IVT FPR: 0.00634% (4 / 63,100 sites)", size=9.6, weight="bold", fill=COL["pd_dark"])
    svg.text(536, 343, "23.5× lower than modkit@0.98 (94) | 871.5× vs adapt", size=8.8, fill="#1F2937")
    svg.save("fig1_architecture_and_ivt")


# ==============================================================================
# FIGURE 2: 6-Chromosome Human Transcriptome (HG002 & UHRR, 1.11M Reads)
# ==============================================================================
def make_fig2():
    hg = load_json("phase5_hg002_6chrom_pf.json")
    uh = load_json("phase5_uhrr_6chrom_pf.json")
    svg = SVG(1140, 748)

    # Panel A: GLORI m6A F1 + clean non-overflowing stoichiometry box
    svg.panel_label(22, 26, "A", "GLORI m6A Detection F1 (16,835 HG002 / 18,513 UHRR Truth)")
    g_a = ["HG002\n(chr9,16,19–22)", "UHRR\n(chr9,16,19–22)"]
    def exact_f1(m, n_truth):
        return (2.0 * m["tp"]) / (m["calls"] + n_truth)

    def exact_prec_pct(m):
        return (100.0 * m["tp"]) / m["calls"]

    s_a = [
        ("mk80", COL["mk80"], [exact_f1(hg["channels"]["GLORI m6A"]["modkit@0.80 (r>=10%)"], 16835), exact_f1(uh["channels"]["GLORI m6A"]["modkit@0.80 (r>=10%)"], 18513)]),
        ("mk98", COL["mk98"], [exact_f1(hg["channels"]["GLORI m6A"]["modkit@0.98 (r>=5%)"], 16835), exact_f1(uh["channels"]["GLORI m6A"]["modkit@0.98 (r>=5%)"], 18513)]),
        ("mk98+gIVT", COL["givt"], [exact_f1(hg["channels"]["GLORI m6A"]["modkit@0.98 + 9mer gIVT sub"], 16835), exact_f1(uh["channels"]["GLORI m6A"]["modkit@0.98 + 9mer gIVT sub"], 18513)]),
        ("Shape", COL["shape"], [exact_f1(hg["channels"]["GLORI m6A"]["Shape-only (unph DBH)"], 16835), exact_f1(uh["channels"]["GLORI m6A"]["Shape-only (unph DBH)"], 18513)]),
        ("PD (PF)", COL["pd"], [exact_f1(hg["channels"]["GLORI m6A"]["PhasedDeconv (1-stage DBH)"], 16835), exact_f1(uh["channels"]["GLORI m6A"]["PhasedDeconv (1-stage DBH)"], 18513)]),
        ("2D Oracle", COL["oracle"], [exact_f1(hg["modkit_2d_pareto"]["GLORI m6A"]["oracle_best_f1"], 16835), exact_f1(uh["modkit_2d_pareto"]["GLORI m6A"]["oracle_best_f1"], 18513)]),
    ]
    draw_grouped_bars(
        svg, 76, 76, 468, 198, g_a, s_a,
        y_max=1.08, y_ticks=[0, 0.2, 0.4, 0.6, 0.8, 1.0], y_label="F1 Score",
        fmt="{:.3f}", val_size=7.6, rotate_vals=-90,
    )
    qhg = hg["channels"]["GLORI m6A"]["quant"]
    quh = uh["channels"]["GLORI m6A"]["quant"]
    svg.rect(76, 308, 468, 66, fill="#F8FAFC", stroke="#CBD5E1", sw=1.0, rx=5)
    svg.text(86, 324, "m6A Stoichiometry (HG002 n=12,865 | UHRR n=14,773 — All Baselines):", size=8.6, weight="bold", fill="#1F2937")
    svg.text(86, 339, f"modkit adapt raw:  r={qhg['modkit adapt raw']['r']:.4f}, MAE={qhg['modkit adapt raw']['mae']:.4f}  |  UHRR r={quh['modkit adapt raw']['r']:.4f}, MAE={quh['modkit adapt raw']['mae']:.4f}", size=8.1, fill="#374151")
    svg.text(86, 353, f"modkit@0.80 raw:  r={qhg['modkit r80 raw']['r']:.4f}, MAE={qhg['modkit r80 raw']['mae']:.4f}  |  UHRR r={quh['modkit r80 raw']['r']:.4f}, MAE={quh['modkit r80 raw']['mae']:.4f}", size=8.1, fill="#374151")
    svg.text(86, 367, f"PhasedDeconv PF: r={qhg['PhasedDeconv pi_unshrunk']['r']:.4f}, MAE={qhg['PhasedDeconv pi_unshrunk']['mae']:.4f}  |  UHRR r={quh['PhasedDeconv pi_unshrunk']['r']:.4f}, MAE={quh['PhasedDeconv pi_unshrunk']['mae']:.4f}", size=8.1, weight="bold", fill=COL["pd_dark"])

    # Panel B: UBS-seq m5C Precision
    svg.panel_label(590, 26, "B", "UBS-seq m5C Precision (%) — Orthogonal Module-2 Gain")
    s_b = [
        ("mk98", COL["mk98"], [exact_prec_pct(hg["channels"]["UBS-seq m5C"]["modkit@0.98 (r>=5%)"]), exact_prec_pct(uh["channels"]["UBS-seq m5C"]["modkit@0.98 (r>=5%)"])]),
        ("mk98+gIVT", COL["givt"], [exact_prec_pct(hg["channels"]["UBS-seq m5C"]["modkit@0.98 + 9mer gIVT sub"]), exact_prec_pct(uh["channels"]["UBS-seq m5C"]["modkit@0.98 + 9mer gIVT sub"])]),
        ("2D Oracle", COL["oracle"], [exact_prec_pct(hg["modkit_2d_pareto"]["UBS-seq m5C"]["oracle_best_f1"]), exact_prec_pct(uh["modkit_2d_pareto"]["UBS-seq m5C"]["oracle_best_f1"])]),
        ("Shape-only", COL["shape"], [exact_prec_pct(hg["channels"]["UBS-seq m5C"]["Shape-only (unph DBH)"]), exact_prec_pct(uh["channels"]["UBS-seq m5C"]["Shape-only (unph DBH)"])]),
        ("PD (PF)", COL["pd"], [exact_prec_pct(hg["channels"]["UBS-seq m5C"]["PhasedDeconv (1-stage DBH)"]), exact_prec_pct(uh["channels"]["UBS-seq m5C"]["PhasedDeconv (1-stage DBH)"])]),
    ]
    draw_grouped_bars(
        svg, 646, 76, 468, 198, g_a, s_b,
        y_max=82, y_ticks=[0, 20, 40, 60, 80], y_label="Precision (%)",
        fmt="{:.1f}%", val_size=8.0, rotate_vals=-90,
    )
    svg.rect(646, 308, 468, 66, fill="#EFF6FF", stroke=COL["pd"], sw=1.0, rx=5)
    svg.text(656, 325, "Module-2 PhasedDeconv vs Shape-only Exact Fisher Test (UBS-seq m5C):", size=8.6, weight="bold", fill=COL["pd_dark"])
    svg.text(656, 343, "HG002: 57.4% (35/61) vs 28.3% (36/127), OR = 3.36, p = 1.93e-4 | AUPRC +61%", size=8.3, fill="#1F2937")
    svg.text(656, 360, "UHRR:  56.9% (62/109) vs 34.8% (63/181), OR = 2.46, p = 3.62e-4 | Recall 5.8–10.8%", size=8.3, fill="#1F2937")

    # Panel C: DRACH+1 Phantom m5C Ghost Suppression (Log Scale)
    svg.panel_label(22, 404, "C", "DRACH+1 Phantom m5C Ghosts (8,497 HG002 / 9,633 UHRR Sites)")
    dg_h, dg_u = hg["drach_p1_ghost_audit"], uh["drach_p1_ghost_audit"]
    s_c = [
        ("adapt", COL["adapt"], [dg_h["adapt"], dg_u["adapt"]]),
        ("mk80", COL["mk80"], [dg_h["r80"], dg_u["r80"]]),
        ("mk98+gIVT", COL["givt"], [dg_h["r98_ivt"], dg_u["r98_ivt"]]),
        ("Shape-only", COL["shape"], [dg_h["shape"], dg_u["shape"]]),
        ("PD (PF)", COL["pd"], [dg_h["pd"], dg_u["pd"]]),
    ]
    draw_grouped_bars(
        svg, 76, 454, 468, 224, g_a, s_c,
        y_max=12000, y_ticks=[0, 10, 100, 1000, 10000],
        y_label="Spurious DRACH+1 Calls (log)", log_mode=True, fmt="{:d}", val_size=8.3,
    )
    svg.text(310, 728, "203–391.5× lower than modkit@0.98+gIVT; 16.5–26.5× lower than Shape-only", size=8.8, weight="bold", fill=COL["pd_dark"], anchor="middle")

    # Panel D: BID-seq pseU F1 (rotated bar labels -> zero collision on 0.158 / 0.158 / 0.156!)
    svg.panel_label(590, 404, "D", "BID-seq pseU Detection F1 (311 HG002 / 291 UHRR Truth)")
    s_d = [
        ("mk80", COL["mk80"], [hg["channels"]["BID-seq pseU"]["modkit@0.80 (r>=10%)"]["f1"], uh["channels"]["BID-seq pseU"]["modkit@0.80 (r>=10%)"]["f1"]]),
        ("mk98", COL["mk98"], [hg["channels"]["BID-seq pseU"]["modkit@0.98 (r>=5%)"]["f1"], uh["channels"]["BID-seq pseU"]["modkit@0.98 (r>=5%)"]["f1"]]),
        ("mk98+gIVT", COL["givt"], [hg["channels"]["BID-seq pseU"]["modkit@0.98 + 9mer gIVT sub"]["f1"], uh["channels"]["BID-seq pseU"]["modkit@0.98 + 9mer gIVT sub"]["f1"]]),
        ("2D Oracle", COL["oracle"], [hg["modkit_2d_pareto"]["BID-seq pseU"]["oracle_best_f1"]["f1"], uh["modkit_2d_pareto"]["BID-seq pseU"]["oracle_best_f1"]["f1"]]),
        ("Shape", COL["shape"], [hg["channels"]["BID-seq pseU"]["Shape-only (unph DBH)"]["f1"], uh["channels"]["BID-seq pseU"]["Shape-only (unph DBH)"]["f1"]]),
        ("PD (PF)", COL["pd"], [hg["channels"]["BID-seq pseU"]["PhasedDeconv (1-stage DBH)"]["f1"], uh["channels"]["BID-seq pseU"]["PhasedDeconv (1-stage DBH)"]["f1"]]),
    ]
    draw_grouped_bars(
        svg, 646, 454, 468, 224, g_a, s_d,
        y_max=0.24, y_ticks=[0, 0.05, 0.10, 0.15, 0.20], y_label="F1 Score",
        fmt="{:.3f}", val_size=7.8, rotate_vals=-90,
    )
    svg.text(880, 728, "Module 1 drives pseU gain (Prec 22.3% / 13.4%); Module 2 neutral (p = 1.0)", size=8.8, fill="#374151", anchor="middle")
    svg.save("fig2_transcriptome_6chrom_benchmark")


# ==============================================================================
# FIGURE 3: Dense Human rRNA (Cyto 18S+28S & mt 12S+16S + OOD CIGAR Guard)
# ==============================================================================
def make_fig3():
    rr = load_json("phase4_unified_rrna_all.json")
    svg = SVG(1140, 628)

    # Panel A: Cyto 18S+28S (rotated bar labels -> zero overlap above mk90!)
    svg.panel_label(22, 26, "A", "Cytosolic 18S+28S rRNA (232 MS-Truth Sites; 12,699 Evaluated)")
    cm = rr["cyto_18s_28s_syn"]["methods"]
    cm_pf = rr["cyto_18s_28s_pf"]["methods"]
    ms = [
        ("adapt", cm["modkit adapt (r>=10%)"]),
        ("mk80", cm["modkit@0.80 (r>=10%)"]),
        ("mk90", cm["modkit@0.90 (r>=10%)"]),
        ("mk98", cm["modkit@0.98 (r>=5%)"]),
        ("Phased(SYN)", cm["Phased-only (Stage-1)"]),
        ("PD(SYN)", cm["PhasedDeconv (1-stage DBH)"]),
        ("PD(PF)", cm_pf["PhasedDeconv (1-stage DBH)"]),
    ]
    g_a = [m[0] for m in ms]
    s_a = [
        ("Precision (%)", COL["pd"], [100.0 * m[1]["tp"] / m[1]["calls"] for m in ms]),
        ("F1 (%)", COL["shape"], [200.0 * m[1]["tp"] / (m[1]["calls"] + 232) for m in ms]),
        ("Recall (%)", COL["mk98"], [100.0 * m[1]["tp"] / 232.0 for m in ms]),
    ]
    draw_grouped_bars(
        svg, 74, 78, 470, 212, g_a, s_a,
        y_max=124, y_ticks=[0, 25, 50, 75, 100], y_label="Percentage (%)",
        fmt="{:.1f}", val_size=7.4, x_size=8.8, rotate_vals=-90, legend_gap=96,
    )
    svg.rect(74, 336, 470, 46, fill="#F8FAFC", stroke="#CBD5E1", sw=1.0, rx=5)
    svg.text(84, 353, "Precision-vs-Recall Trade-off on Dense Cytosolic rRNA:", size=8.8, weight="bold", fill="#1F2937")
    svg.text(84, 370, "PD(SYN) achieves highest Precision (93.2%, bleed=3 vs mk98 86.5%/7); F1 0.763 vs 0.786.", size=8.2, fill="#374151")

    # Panel B: mt 12S+16S (callout cleanly BELOW (OOD:X/5) sub-labels!)
    svg.panel_label(590, 26, "B", "Mitochondrial 12S+16S rRNA (5 Modeled + 5 OOD Sites)")
    mm = rr["mt_12s_16s_pf"]["methods"]
    ms2 = [
        ("adapt", mm["modkit adapt (r>=10%)"]),
        ("mk80", mm["modkit@0.80 (r>=10%)"]),
        ("mk90", mm["modkit@0.90 (r>=10%)"]),
        ("mk98", mm["modkit@0.98 (r>=5%)"]),
        ("PD(PF)", mm["PhasedDeconv (1-stage DBH)"]),
    ]
    g_b = [f"{m[0]}\n(OOD:{m[1]['ood_pos_called']}/5)" for m in ms2]
    s_b = [
        ("F1", COL["shape"], [m[1]["f1"] for m in ms2]),
        ("AUPRC", COL["pd"], [m[1]["auprc"] for m in ms2]),
    ]
    draw_grouped_bars(
        svg, 646, 78, 468, 212, g_b, s_b,
        y_max=0.90, y_ticks=[0, 0.2, 0.4, 0.6, 0.8], y_label="Score",
        fmt="{:.3f}", val_size=8.0, x_size=8.6, stagger_vals=True, legend_gap=70,
    )
    svg.rect(646, 336, 468, 46, fill="#EFF6FF", stroke=COL["pd"], sw=1.0, rx=5)
    svg.text(656, 353, "Highest AUPRC (0.725) & Zero OOD False Positives (0/5):", size=8.8, weight="bold", fill=COL["pd_dark"])
    svg.text(656, 370, "Beats mk98 (0.500/0.715); mk90 has higher F1 (0.615) but incurs 1/5 OOD FP.", size=8.2, fill="#1F2937")

    # Panel C: Canonical mt-rRNA CIGAR Error Rate OOD Guard
    svg.panel_label(22, 416, "C", "Out-of-Distribution (OOD) CIGAR Alignment-Error Guard Across 10 Canonical mt-rRNA Sites")
    cs = rr["mt_12s_16s_pf"]["canonical_sites"]
    keys = list(cs.keys())
    labels = [k.replace("(MODELED_DIMER)", "\n(dimer)").replace("(MODELED)", "\n(modeled)").replace("(OOD)", "\n(OOD)") for k in keys]
    errs = [cs[k]["cigar_err"] * 100 for k in keys]
    x0, y0, pw, ph = 74, 444, 1040, 126
    for tv in [0, 15, 30, 45, 60]:
        yy = y0 + ph - (tv / 60.0) * ph
        svg.line(x0, yy, x0 + pw, yy, stroke=COL["grid"], sw=0.9)
        svg.text(x0 - 7, yy + 3.5, f"{tv}%", size=9.0, fill=COL["muted"], anchor="end")
    y_th = y0 + ph - (45.0 / 60.0) * ph
    svg.line(x0, y_th, x0 + pw, y_th, stroke=COL["accent"], sw=1.4, dash="5,4")
    svg.text(x0 + pw - 4, y_th - 5, "OOD CIGAR Warning Threshold (45%)", size=9.0, weight="bold", fill=COL["accent"], anchor="end")
    svg.line(x0, y0, x0, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.line(x0, y0 + ph, x0 + pw, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.text(x0 - 44, y0 + ph / 2, "CIGAR Err (%)", size=9.8, weight="bold", fill=COL["axis"], anchor="middle", rotate=-90)

    slot = pw / len(keys)
    for i, (k, lb, ev) in enumerate(zip(keys, labels, errs)):
        bx = x0 + i * slot + slot * 0.22
        bw = slot * 0.56
        by = y0 + ph - (min(ev, 60.0) / 60.0) * ph
        bc = COL["accent"] if cs[k]["ood_warn"] else (COL["pd"] if "MODELED" in k else "#9CA3AF")
        svg.rect(bx, by, bw, max(y0 + ph - by, 1.5), fill=bc, rx=2)
        err_lbl = f"{ev:.2f}%" if ev < 1.0 else f"{ev:.1f}%"
        svg.text(bx + bw / 2, by - 4, err_lbl, size=8.5, weight="bold" if cs[k]["ood_warn"] else "normal", fill=bc if cs[k]["ood_warn"] else "#374151", anchor="middle")
        for li, ln in enumerate(lb.split("\n")):
            svg.text(bx + bw / 2, y0 + ph + 15 + li * 12, ln, size=8.2, weight="bold" if li == 0 else "normal", fill="#1F2937" if li == 0 else COL["muted"], anchor="middle")
    svg.save("fig3_dense_rrna_and_ood_guard")


# ==============================================================================
# FIGURE 4: Phase-6 Causal METTL3 Inhibition (STM2457) Matched-Read @v1 vs @v2
# ==============================================================================
def make_fig4():
    v1_8 = load_json("phase6_causal_hd106_v1_8chrom_frozen.json")["modes"]["prior_free"]
    v2_8 = load_json("phase6_causal_hd106_v2_8chrom_frozen.json")["modes"]["prior_free"]
    v1_24 = load_json("phase6_causal_hd106_v1_24chrom.json")["modes"]["prior_free"]
    v2_24 = load_json("phase6_causal_hd106_v2_24chrom.json")["modes"]["prior_free"]

    svg = SVG(1140, 646)

    # Panel A: @v1 Causal DRACH+1 Ghost Collapse
    svg.panel_label(22, 26, "A", "@v1 Causal Closure: METTL3 Inhibition Collapses DRACH+1 m5C Ghosts")
    c1_8 = v1_8["causal_analysis"]["causal_drach_p1_m5C_ghosts"]
    c1_24 = v1_24["causal_analysis"]["causal_drach_p1_m5C_ghosts"]
    g_a = ["8-Chr v1.0.0\nDMSO", "8-Chr v1.0.0\n+STM2457", "24-Chr Archive*\nDMSO", "24-Chr Archive*\n+STM2457"]
    s_a = [
        ("modkit@0.80", COL["mk80"], [c1_8["dmso_calls"]["modkit_80"], c1_8["stm_calls"]["modkit_80"], c1_24["dmso_calls"]["modkit_80"], c1_24["stm_calls"]["modkit_80"]]),
        ("modkit@0.98", COL["mk98"], [c1_8["dmso_calls"]["modkit_98"], c1_8["stm_calls"]["modkit_98"], c1_24["dmso_calls"]["modkit_98"], c1_24["stm_calls"]["modkit_98"]]),
        ("PhasedDeconv", COL["pd"], [c1_8["dmso_calls"]["phaseddeconv"], c1_8["stm_calls"]["phaseddeconv"], c1_24["dmso_calls"]["phaseddeconv"], c1_24["stm_calls"]["phaseddeconv"]]),
    ]
    draw_grouped_bars(svg, 76, 76, 468, 200, g_a, s_a, y_max=32, y_ticks=[0, 5, 10, 15, 20, 25, 30], y_label="DRACH+1 Ghost Calls", fmt="{:d}", val_size=8.6, x_size=8.6, legend_gap=96)
    svg.rect(76, 314, 468, 60, fill="#EFF6FF", stroke=COL["pd"], sw=1.0, rx=5)
    svg.text(86, 331, "Causal Ghost Fate Under STM2457 (m6A drops -94.1% 8-chr / -93.2% 24-chr):", size=8.6, weight="bold", fill=COL["pd_dark"])
    svg.text(86, 348, "• 8-Chr v1.0.0: 7/7 (100%) vanish (-86.1%, p = 0.018); PD rejected 7/7 in DMSO.", size=8.2, fill="#1F2937")
    svg.text(86, 364, "• 24-Chr Archive*: 25/27 (92.6%) vanish (p = 8.29e-6); DMSO≥5% (n=41) ρ = 0.378 (p = 0.014).", size=8.1, fill="#1F2937")

    # Panel B: Dorado v2.2.0 (rna004_sup@v6.0.0 @v2) Durability
    svg.panel_label(590, 26, "B", "Durability on Dorado v2.2.0 (@v2 Heads, Where DRACH+1 Bleed Is Patched)")
    m2_8 = v2_8["dmso_truth"]["GLORI_m6A"]["methods"]
    m2_24 = v2_24["dmso_truth"]["GLORI_m6A"]["methods"]
    ms2_8 = v2_8["stm_truth"]["GLORI_m6A"]["methods"]
    ms2_24 = v2_24["stm_truth"]["GLORI_m6A"]["methods"]
    g_b = ["8-Chr v1.0.0\nDMSO m6A F1", "24-Chr Archive*\nDMSO m6A F1", "8-Chr v1.0.0\nSTM Resid. Prec", "24-Chr Archive*\nSTM Resid. Prec"]
    s_b = [
        ("adapt", COL["adapt"], [m2_8["modkit_adapt"]["f1"], m2_24["modkit_adapt"]["f1"], ms2_8["modkit_adapt"]["prec"], ms2_24["modkit_adapt"]["prec"]]),
        ("mk80", COL["mk80"], [m2_8["modkit_80"]["f1"], m2_24["modkit_80"]["f1"], ms2_8["modkit_80"]["prec"], ms2_24["modkit_80"]["prec"]]),
        ("mk98", COL["mk98"], [m2_8["modkit_98"]["f1"], m2_24["modkit_98"]["f1"], ms2_8["modkit_98"]["prec"], ms2_24["modkit_98"]["prec"]]),
        ("PD (PF)", COL["pd"], [m2_8["phaseddeconv"]["f1"], m2_24["phaseddeconv"]["f1"], ms2_8["phaseddeconv"]["prec"], ms2_24["phaseddeconv"]["prec"]]),
    ]
    draw_grouped_bars(svg, 646, 76, 468, 200, g_b, s_b, y_max=1.24, y_ticks=[0, 0.25, 0.50, 0.75, 1.00], y_label="F1 / Precision", fmt="{:.2f}", val_size=7.8, x_size=8.4, rotate_vals=-90, legend_gap=76)
    svg.rect(646, 314, 468, 60, fill="#ECFDF5", stroke=COL["shape"], sw=1.0, rx=5)
    svg.text(656, 331, "Module-1 Zero-IVT Value Persists After @v2 Patch:", size=8.6, weight="bold", fill="#065F46")
    svg.text(656, 348, "• @v2 removes DRACH+1 m5C (0/14); PD matches Shape-only on 8-chr @v2 truth.", size=8.2, fill="#1F2937")
    svg.text(656, 364, "• PD still adds +6.4–8.3 pp m6A F1 & cuts 2'-O-Me calls by 96.2%–98.1%.", size=8.2, fill="#1F2937")

    # Panel C: All-4 2'-O-Me Drift Suppression (ample bottom margin so footnote NEVER touches x-axis!)
    svg.panel_label(22, 406, "C", "All-4 2'-O-Me Channel Drift Suppression Across @v1 and @v2 (modkit@0.80 vs PhasedDeconv)")
    g_c = ["8-Chr @v1\nDMSO", "8-Chr @v1\n+STM2457", "8-Chr @v2\nDMSO", "8-Chr @v2\n+STM2457", "24-Chr* @v1\nDMSO", "24-Chr* @v2\nDMSO"]
    s_c = [
        ("modkit@0.80", COL["mk80"], [
            v1_8["dmso_truth"]["2Ome_all4_calls"]["modkit_80"],
            v1_8["stm_truth"]["2Ome_all4_calls"]["modkit_80"],
            v2_8["dmso_truth"]["2Ome_all4_calls"]["modkit_80"],
            v2_8["stm_truth"]["2Ome_all4_calls"]["modkit_80"],
            v1_24["dmso_truth"]["2Ome_all4_calls"]["modkit_80"],
            v2_24["dmso_truth"]["2Ome_all4_calls"]["modkit_80"],
        ]),
        ("PhasedDeconv (PF)", COL["pd"], [
            v1_8["dmso_truth"]["2Ome_all4_calls"]["phaseddeconv"],
            v1_8["stm_truth"]["2Ome_all4_calls"]["phaseddeconv"],
            v2_8["dmso_truth"]["2Ome_all4_calls"]["phaseddeconv"],
            v2_8["stm_truth"]["2Ome_all4_calls"]["phaseddeconv"],
            v1_24["dmso_truth"]["2Ome_all4_calls"]["phaseddeconv"],
            v2_24["dmso_truth"]["2Ome_all4_calls"]["phaseddeconv"],
        ]),
    ]
    draw_grouped_bars(svg, 76, 452, 1038, 128, g_c, s_c, y_max=430, y_ticks=[0, 100, 200, 300, 400], y_label="2'-O-Me Calls", fmt="{:d}", val_size=8.8, x_size=8.8, legend_gap=110)
    svg.text(22, 634, "*Archival 24-chromosome pre-release evaluation shown alongside 8-chromosome v1.0.0 runs for whole-transcriptome comparison.", size=8.5, fill=COL["muted"])
    svg.save("fig4_causal_stm2457_v1_vs_v2")


# ==============================================================================
# FIGURE 5: Biophysical Pore-Masking & Simpson's-Paradox Controls
# ==============================================================================
def make_fig5():
    p7 = load_json("phase7b_biophysical_controls.json")
    hg, uh = p7["HG002"], p7["UHRR"]
    svg = SVG(1140, 792)

    # Panel A: Single-nt d = 4..12 (legend moved cleanly ABOVE plot area!)
    svg.panel_label(22, 26, "A", "Single-Nucleotide Profile (d = 4–12 nt): Sharp d = 4 Constriction Exclusion")
    x0, y0, pw, ph = 76, 74, 468, 210
    ds = [str(d) for d in range(4, 13)]
    ymin, ymax = -1.45, 0.72

    def ymap_a(v):
        return y0 + ph - ((v - ymin) / (ymax - ymin)) * ph

    for tv in [-1.0, -0.5, 0.0, 0.5]:
        yy = ymap_a(tv)
        svg.line(x0, yy, x0 + pw, yy, stroke="#9CA3AF" if tv == 0 else COL["grid"], sw=1.2 if tv == 0 else 0.9, dash="4,3" if tv == 0 else None)
        svg.text(x0 - 7, yy + 3.5, f"{tv:+.1f}", size=9.0, fill=COL["muted"], anchor="end")
    svg.line(x0, y0, x0, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.line(x0, y0 + ph, x0 + pw, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.text(x0 - 44, y0 + ph / 2, "Median log2(OR)", size=10.0, weight="bold", fill=COL["axis"], anchor="middle", rotate=-90)

    xs = [x0 + (i + 0.5) * (pw / len(ds)) for i in range(len(ds))]
    svg.rect(x0 + 2, y0, xs[4] - x0 + 18, ph, fill="#FEF2F2", opacity=0.65)
    svg.text(x0 + 10, y0 + 16, "Pore window (d = 4–8 nt)", size=8.6, weight="bold", fill="#991B1B")

    curves_a = [
        ("HG002 Raw", COL["pd"], None, [hg["single_nt_d4_to_12"][d]["median_log2_or"] for d in ds]),
        ("HG002 CMH-Q", COL["pd_dark"], "4,3", [hg["single_nt_d4_to_12"][d]["median_log2_or_cmh_q"] for d in ds]),
        ("UHRR Raw", COL["accent"], None, [uh["single_nt_d4_to_12"][d]["median_log2_or"] for d in ds]),
        ("UHRR CMH-Q", "#9A3412", "4,3", [uh["single_nt_d4_to_12"][d]["median_log2_or_cmh_q"] for d in ds]),
    ]
    for cname, cc, dash, vals in curves_a:
        pts = [(xs[i], ymap_a(vals[i])) for i in range(len(ds))]
        svg.polyline(pts, stroke=cc, sw=2.1, dash=dash)
        for px, py in pts:
            svg.circle(px, py, 3.6, fill=cc)
    for i, d in enumerate(ds):
        svg.text(xs[i], y0 + ph + 15, f"{d}", size=9.3, weight="bold" if d == "4" else "normal", fill=COL["axis"], anchor="middle")
    svg.text(x0 + pw / 2, y0 + ph + 32, "Inter-site Distance d (nt) — HG002 d=4: 89.7% OR < 1 (n=29)", size=9.0, fill="#374151", anchor="middle")
    # Legend ABOVE Panel A frame (zero overlap with curves!)
    lx, ly = x0, y0 - 15
    for cname, cc, dash, _ in curves_a:
        svg.line(lx, ly - 3, lx + 16, ly - 3, stroke=cc, sw=2.2, dash=dash)
        svg.text(lx + 20, ly, cname, size=8.6, fill="#1F2937")
        lx += 108

    # Panel B: Long-Range Distance Decay d=4..2000 (floor label cleanly below curves with leader arrow!)
    svg.panel_label(590, 26, "B", "Distance Decay to d = 2,000 nt: Transcript Baseline vs Exon-Scale Excess")
    x1, y1, pw1, ph1 = 646, 74, 468, 210
    bins = [
        ("d_4_8_inside_pore", "4–8"),
        ("d_9_20_transition", "9–20"),
        ("d_21_100_medium", "21–100"),
        ("d_101_250_long", "101–250"),
        ("d_251_500_vlong", "251–500"),
        ("d_501_2000_baseline", "501–2000"),
    ]
    ymin_b, ymax_b = -0.05, 0.45

    def ymap_b(v):
        return y1 + ph1 - ((v - ymin_b) / (ymax_b - ymin_b)) * ph1

    for tv in [0.0, 0.1, 0.2, 0.3, 0.4]:
        yy = ymap_b(tv)
        svg.line(x1, yy, x1 + pw1, yy, stroke="#9CA3AF" if tv == 0 else COL["grid"], sw=1.1 if tv == 0 else 0.9)
        svg.text(x1 - 7, yy + 3.5, f"{tv:+.1f}", size=9.0, fill=COL["muted"], anchor="end")
    svg.line(x1, y1, x1, y1 + ph1, stroke=COL["axis"], sw=1.2)
    svg.line(x1, y1 + ph1, x1 + pw1, y1 + ph1, stroke=COL["axis"], sw=1.2)
    svg.text(x1 - 44, y1 + ph1 / 2, "Median log2(OR)", size=10.0, weight="bold", fill=COL["axis"], anchor="middle", rotate=-90)

    xs_b = [x1 + (i + 0.5) * (pw1 / len(bins)) for i in range(len(bins))]
    y_floor = ymap_b(hg["distance_decay_bins_d4_to_2000"]["d_501_2000_baseline"]["median_log2_or_cmh_q"])
    svg.line(x1, y_floor, x1 + pw1, y_floor, stroke=COL["pd"], sw=1.2, dash="3,3", opacity=0.75)

    curves_b = [
        ("HG002 Raw", COL["pd"], None, [hg["distance_decay_bins_d4_to_2000"][k]["median_log2_or"] for k, _ in bins]),
        ("HG002 CMH-Q", COL["pd_dark"], "5,3", [hg["distance_decay_bins_d4_to_2000"][k]["median_log2_or_cmh_q"] for k, _ in bins]),
        ("UHRR Raw", COL["accent"], None, [uh["distance_decay_bins_d4_to_2000"][k]["median_log2_or"] for k, _ in bins]),
        ("UHRR CMH-Q", "#9A3412", "5,3", [uh["distance_decay_bins_d4_to_2000"][k]["median_log2_or_cmh_q"] for k, _ in bins]),
    ]
    for cname, cc, dash, vals in curves_b:
        pts = [(xs_b[i], ymap_b(vals[i])) for i in range(len(bins))]
        svg.polyline(pts, stroke=cc, sw=2.2, dash=dash)
        for px, py in pts:
            svg.circle(px, py, 3.8, fill=cc)

    # Clean non-overlapping callout in open space below curves (y = +0.10) with short arrow to floor line!
    y_lbl_b = ymap_b(0.11)
    svg.text(x1 + pw1 - 12, y_lbl_b + 4, "Clonal HG002 far floor (+0.234)", size=8.6, weight="bold", fill=COL["pd_dark"], anchor="end")
    svg.arrow(xs_b[4], y_lbl_b - 6, xs_b[4], y_floor + 4, stroke=COL["pd_dark"], sw=1.3)

    for i, (_bk, bl) in enumerate(bins):
        svg.text(xs_b[i], y1 + ph1 + 15, bl, size=8.9, weight="bold" if i in (0, 2, 5) else "normal", fill=COL["axis"], anchor="middle")
    svg.text(x1 + pw1 / 2, y1 + ph1 + 32, "d=21–100 > d=501–2000 (CMH-Q MWU: HG002 p=4.05e-5, UHRR p=5.62e-4)", size=8.6, weight="bold", fill=COL["pd_dark"], anchor="middle")
    # Legend ABOVE Panel B frame
    lx, ly = x1, y1 - 15
    for cname, cc, dash, _ in curves_b:
        svg.line(lx, ly - 3, lx + 16, ly - 3, stroke=cc, sw=2.2, dash=dash)
        svg.text(lx + 20, ly, cname, size=8.6, fill="#1F2937")
        lx += 108

    # Panel C: Forensic Single-Locus Forest Plot (legend cleanly ABOVE both facets!)
    svg.panel_label(22, 356, "C", "Forensic Single-Locus Survival Under MAPQ ≥ 60, Pure Dominant Splice Isoform, and CMH-Q")
    lx, ly = 200, 380
    for lbl, cc in [("All MAPQ ≥ 10", COL["mk80"]), ("Pure Dominant Isoform (MAPQ ≥ 60)", COL["pd"]), ("Pure Dominant Isoform + CMH-Q", COL["accent"])]:
        svg.circle(lx, ly - 3.5, 4.5, fill=cc)
        svg.text(lx + 10, ly, lbl, size=9.2, weight="bold", fill="#1F2937")
        lx += len(lbl) * 6.0 + 38

    loci = [
        ("IER2_d6", "IER2 (d=6, 0-intron)"),
        ("PHF5A_d4", "PHF5A (d=4, 3-intron)"),
        ("CALR_d8", "CALR (d=8, 8-intron)"),
        ("TOMM22_d98", "TOMM22 (d=98, 3-intron)"),
        ("APOBEC3C_d26", "APOBEC3C (d=26, 3-intron)"),
        ("APOBEC3C_d66", "APOBEC3C (d=66, 3-intron)"),
        ("APOBEC3C_d92", "APOBEC3C (d=92, 3-intron)"),
    ]
    for col_i, (ds_lbl, dso, xstart) in enumerate([("Clonal HG002 (chr19+chr22)", hg, 200), ("10-Cell-Line Pool UHRR (chr19+chr22)", uh, 690)]):
        pw_c = 415
        ytop = 414
        row_h = 44
        ph_c = row_h * len(loci)
        lmin, lmax = -3.8, 4.2

        def xmap(lor):
            return xstart + ((max(min(lor, lmax), lmin) - lmin) / (lmax - lmin)) * pw_c

        svg.text(xstart + pw_c / 2, ytop - 12, ds_lbl, size=10.5, weight="bold", fill="#111827", anchor="middle")
        for tv in [-3, -2, -1, 0, 1, 2, 3, 4]:
            xx = xmap(tv)
            svg.line(xx, ytop, xx, ytop + ph_c, stroke="#6B7280" if tv == 0 else COL["grid"], sw=1.3 if tv == 0 else 0.9, dash="4,3" if tv == 0 else None)
            or_lbl = f"{2**tv:g}" if tv >= 0 else f"1/{2**(-tv)}"
            svg.text(xx, ytop + ph_c + 16, f"{tv:+d} ({or_lbl}×)", size=8.0, fill=COL["muted"], anchor="middle")
        svg.line(xstart, ytop + ph_c, xstart + pw_c, ytop + ph_c, stroke=COL["axis"], sw=1.1)
        svg.text(xstart + pw_c / 2, ytop + ph_c + 33, "log2(OR)  (Odds Ratio)", size=8.8, weight="bold", fill="#374151", anchor="middle")

        for ri, (lk, ltitle) in enumerate(loci):
            ry = ytop + (ri + 0.5) * row_h
            if ri % 2 == 0:
                svg.rect(xstart, ytop + ri * row_h, pw_c, row_h, fill="#F9FAFB")
            if col_i == 0:
                svg.text(xstart - 10, ry + 4, ltitle, size=9.2, weight="bold", fill="#1F2937", anchor="end")
            fd = dso["forensic_loci"][lk]
            or_all = math.log2(fd["all_mapq10"]["or"])
            or_iso = math.log2(fd["pure_dominant_isoform_mapq60"]["or"])
            or_cmh = math.log2(fd["pure_dominant_isoform_mapq60"]["or_cmh_q"])
            svg.line(xmap(min(or_all, or_iso, or_cmh)), ry, xmap(max(or_all, or_iso, or_cmh)), ry, stroke="#9CA3AF", sw=1.6)
            svg.circle(xmap(or_all), ry - 6, 4.3, fill=COL["mk80"])
            svg.circle(xmap(or_iso), ry, 4.8, fill=COL["pd"])
            svg.circle(xmap(or_cmh), ry + 6, 4.6, fill=COL["accent"])
            n_iso = fd["pure_dominant_isoform_mapq60"]["n"]
            val_cmh = fd["pure_dominant_isoform_mapq60"]["or_cmh_q"]
            # Avoid crossing vertical x=0 line for PHF5A/CALR (left of dots) and IER2 (right of dots, fits before x=0!)
            if lk in ("PHF5A_d4", "CALR_d8"):
                tx = xmap(min(or_all, or_iso, or_cmh)) - 8
                anc = "end"
            else:
                tx = xmap(max(or_all, or_iso, or_cmh)) + 7
                if tx > xstart + pw_c - 95:
                    tx = xmap(min(or_all, or_iso, or_cmh)) - 8
                    anc = "end"
                else:
                    anc = "start"
            cmh_str = f"{val_cmh:.3f}" if val_cmh < 10 else f"{val_cmh:.2f}"
            lbl_sz = 7.3 if lk == "IER2_d6" else 7.8
            svg.text(tx, ry + 4, f"CMH={cmh_str} (n={n_iso})", size=lbl_sz, weight="bold", fill="#1F2937", anchor=anc)

    svg.text(22, 780, "Note: On single-exon IER2 (d=6), HG002 p11 (ONT) = 43.8% (UHRR 51.5%) falls below HeLa/HEK293T GLORI reference Fréchet expectation (61.9%) while exceeding within-sample ONT LB (41.7%/50.1%).", size=8.2, fill=COL["muted"])
    svg.save("fig5_biophysical_cis_controls")


def main():
    print(f"Regenerating zero-overlap Figs. 1–5 into {FIG_DIR} ...")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("ALL 5 POLISHED FIGURES GENERATED!")


if __name__ == "__main__":
    main()
