#!/usr/bin/env python3
"""
Reproducible Publication-Grade Figure Generator for PhasedDeconv v1.0.0 (Figs. 1-5).
Reads ONLY frozen post-P0 JSON results (+ explicitly annotated 24-chr archival JSONs where noted),
emits crisp vector SVG files, and converts them to 300-DPI PNG and publication PDF via Inkscape.
Zero matplotlib/scipy dependency — pure Python stdlib + Inkscape.
"""

import html
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# Colorblind-safe Okabe-Ito / Nature-style palette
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
    "bg_panel": "#FAFAFA",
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

    def arrow(self, x1, y1, x2, y2, stroke="#374151", sw=1.8):
        self.line(x1, y1, x2, y2, stroke=stroke, sw=sw)
        ang = math.atan2(y2 - y1, x2 - x1)
        ah = 7.5
        a1 = ang + math.pi * 0.82
        a2 = ang - math.pi * 0.82
        pts = f"{x2:.2f},{y2:.2f} {x2+ah*math.cos(a1):.2f},{y2+ah*math.sin(a1):.2f} {x2+ah*math.cos(a2):.2f},{y2+ah*math.sin(a2):.2f}"
        self.add(f'<polygon points="{pts}" fill="{stroke}"/>')

    def panel_label(self, x, y, letter, title):
        self.text(x, y, letter, size=16, weight="bold", fill="#111827")
        self.text(x + 20, y, title, size=12.5, weight="bold", fill="#1F2937")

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
        # Render publication PDF and 300-DPI PNG via Inkscape
        subprocess.run(["inkscape", svg_p, "--export-type=pdf", f"--export-filename={pdf_p}"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run(["inkscape", svg_p, "--export-type=png", "--export-dpi=300", f"--export-filename={png_p}"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        print(f"  [OK] {base_name}.svg / .pdf / .png ({os.path.getsize(png_p)//1024} KB)")


def load_json(fn):
    with open(os.path.join(RES, fn)) as f:
        return json.load(f)


def draw_grouped_bars(svg, x0, y0, pw, ph, groups, series, y_max, y_ticks, y_label, log_mode=False, fmt="{:.1f}", show_vals=True, val_size=8.5, x_size=9.5, legend_top=True):
    """Draw a clean grouped vertical bar chart inside (x0, y0, pw, ph)."""
    def ymap(v):
        if log_mode:
            lv = math.log10(max(v, 0.5) + 0.5)
            lmax = math.log10(y_max + 0.5)
            return y0 + ph - (lv / lmax) * ph
        return y0 + ph - (min(v, y_max) / y_max) * ph

    # Grid + Y axis
    for tv in y_ticks:
        yy = ymap(tv)
        svg.line(x0, yy, x0 + pw, yy, stroke=COL["grid"], sw=0.9)
        lbl = f"{int(tv):,}" if tv >= 1 or tv == 0 else f"{tv:.2f}"
        svg.text(x0 - 7, yy + 3.5, lbl, size=9.5, fill=COL["muted"], anchor="end")
    svg.line(x0, y0, x0, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.line(x0, y0 + ph, x0 + pw, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.text(x0 - 44, y0 + ph / 2, y_label, size=10.5, weight="bold", fill=COL["axis"], anchor="middle", rotate=-90)

    n_g = len(groups)
    n_s = len(series)
    gw = pw / n_g
    bw = min(26.0, (gw * 0.78) / n_s)
    tot_w = bw * n_s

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
            svg.rect(bx, by, bw - 1.5, max(bh, 1.0), fill=scol, rx=1.5)
            if show_vals:
                tval = fmt.format(v) if not isinstance(fmt, list) else fmt[gi][si]
                svg.text(bx + (bw - 1.5) / 2, by - 3.5, tval, size=val_size, weight="bold" if si == n_s - 1 else "normal", fill=scol if si == n_s - 1 else "#374151", anchor="middle")
        # Group label (support multi-line with \n)
        lines = gname.split("\n")
        for li, ln in enumerate(lines):
            svg.text(x0 + (gi + 0.5) * gw, y0 + ph + 15 + li * 12, ln, size=x_size, weight="bold" if li == 0 else "normal", fill=COL["axis"] if li == 0 else COL["muted"], anchor="middle")

    # Legend
    if legend_top:
        lx = x0
        ly = y0 - 16
        for sname, scol, _ in series:
            svg.rect(lx, ly - 8, 10, 9, fill=scol, rx=1.5)
            svg.text(lx + 14, ly, sname, size=9.2, fill="#1F2937")
            lx += max(66, len(sname) * 5.7 + 24)


# ==============================================================================
# FIGURE 1: Dual-Module Architecture + Unmodified HEK293T IVT Negative Control
# ==============================================================================
def make_fig1():
    ivt = load_json("phase5_hek293t_ivt_8chrom_frozen.json")
    svg = SVG(1080, 620)
    svg.text(24, 28, "Figure 1. PhasedDeconv Dual-Module Architecture and Unmodified IVT Negative Control", size=14.5, weight="bold", fill="#111827")

    # Panel A: Architecture flow diagram (top band)
    svg.panel_label(24, 58, "A", "Zero-IVT Orthogonal Dual-Module Statistical Engine (Single-Pass Dorado MM/ML BAM)")
    svg.rect(24, 70, 1032, 188, fill="#F8FAFC", stroke="#CBD5E1", sw=1.1, rx=8)

    # Input box
    svg.rect(42, 118, 152, 92, fill="#FFFFFF", stroke="#475569", sw=1.5, rx=6)
    svg.text(118, 142, "Dorado RNA004 BAM", size=10.5, weight="bold", anchor="middle")
    svg.text(118, 159, "8 mod channels (MM/ML)", size=9.2, fill=COL["muted"], anchor="middle")
    svg.text(118, 175, "Zero IVT library needed", size=9.2, fill=COL["pd"], weight="bold", anchor="middle")
    svg.text(118, 192, "Pure Python + NumPy (-t N)", size=8.8, fill=COL["muted"], anchor="middle")

    # Arrows to Module 1 and Module 2
    svg.arrow(194, 142, 232, 118, stroke=COL["shape"])
    svg.arrow(194, 184, 232, 206, stroke=COL["pd"])

    # Module 1 box
    svg.rect(236, 82, 344, 74, fill="#ECFDF5", stroke=COL["shape"], sw=1.6, rx=6)
    svg.text(250, 101, "Module 1: Bimodal Tail-Sharpness & Null Calibration", size=10.2, weight="bold", fill="#065F46")
    svg.text(250, 118, "• Non-truncated 2-comp Beta-Binomial EM (Kleinman 1973)", size=9.0, fill="#1F2937")
    svg.text(250, 133, "• Exact boundary sharpness LRT (ML ≥ 0.98 vs 0.50–0.98 shoulder)", size=9.0, fill="#1F2937")
    svg.text(250, 148, "• Suppresses unimodal k-mer drift across @v1, @v2 & future models", size=8.8, fill="#065F46")

    # Module 2 box
    svg.rect(236, 170, 344, 74, fill="#EFF6FF", stroke=COL["pd"], sw=1.6, rx=6)
    svg.text(250, 189, "Module 2: Collider-Free Read-Level Crosstalk Phasing", size=10.2, weight="bold", fill=COL["pd_dark"])
    svg.text(250, 206, "• Strictly neighbor-only gate (q_nb ≥ 0.25 & p_shape_nb ≤ 0.05)", size=9.0, fill="#1F2937")
    svg.text(250, 221, "• Nested Phased-LRT (2-df χ̄² / n0=0 envelope b_max=0.50)", size=9.0, fill="#1F2937")
    svg.text(250, 236, "• Eliminates |d| ≤ 4 nt cross-channel bleed + CIGAR OOD flag", size=8.8, fill=COL["pd_dark"])

    # Merge arrows to Berger IUT + DBH-SD
    svg.arrow(580, 118, 622, 152, stroke=COL["shape"])
    svg.arrow(580, 206, 622, 174, stroke=COL["pd"])

    svg.rect(626, 110, 198, 106, fill="#FFFBEB", stroke="#D97706", sw=1.6, rx=6)
    svg.text(725, 133, "Ancillary Berger IUT", size=10.5, weight="bold", fill="#92400E", anchor="middle")
    svg.text(725, 150, "p_IUT = max(p_phased, p_shape)", size=9.2, fill="#1F2937", anchor="middle")
    svg.text(725, 169, "Exact 1-Stage DBH-SD", size=10.2, weight="bold", fill="#92400E", anchor="middle")
    svg.text(725, 186, "Döhler–Durand–Roquain (2018)", size=8.8, fill="#1F2937", anchor="middle")
    svg.text(725, 202, "Discrete support CDF (FDR ≤ 0.05)", size=8.8, fill="#92400E", anchor="middle")

    svg.arrow(824, 163, 856, 163, stroke="#374151")

    # Output box
    svg.rect(860, 102, 180, 122, fill="#FFFFFF", stroke="#111827", sw=1.5, rx=6)
    svg.text(950, 124, "Outputs", size=10.5, weight="bold", anchor="middle")
    svg.text(872, 144, "1. 23-col bedMethyl TSV", size=9.2, fill="#1F2937")
    svg.text(872, 162, "2. Unshrunk stoichiometry", size=9.2, fill="#1F2937")
    svg.text(872, 180, "3. OOD CIGAR alerts", size=9.2, fill="#1F2937")
    svg.text(872, 198, "4. Single-molecule cis TSV", size=9.2, fill="#1F2937")
    svg.text(872, 214, "   (Fisher + BH q + CMH)", size=8.6, fill=COL["muted"])

    # Panel B: HEK293T IVT 8-chrom frozen negative control across all 8 channels + Total
    svg.panel_label(24, 294, "B", "Unmodified HEK293T IVT Negative Control (8 Chroms, 63,100 Sites, All 8 RNA004 Channels — Log Scale)")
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
        svg, 80, 342, 965, 224, groups, series,
        y_max=4000, y_ticks=[0, 1, 10, 100, 1000, 3500],
        y_label="False Positive Sites (log10(FP+0.5))",
        log_mode=True, fmt="{:d}", show_vals=True, val_size=8.2, x_size=9.5,
    )
    # Callout badge
    svg.rect(735, 352, 298, 46, fill="#EFF6FF", stroke=COL["pd"], sw=1.2, rx=5)
    svg.text(747, 370, "Total IVT FPR: 0.00634% (4 / 63,100 sites)", size=9.8, weight="bold", fill=COL["pd_dark"])
    svg.text(747, 387, "23.5× vs modkit@0.98 (94) | 871× vs adapt (3,486)", size=9.0, fill="#1F2937")
    svg.save("fig1_architecture_and_ivt")


# ==============================================================================
# FIGURE 2: 6-Chromosome Human Transcriptome (HG002 & UHRR, 1.11M Reads)
# ==============================================================================
def make_fig2():
    hg = load_json("phase5_hg002_6chrom_pf.json")
    uh = load_json("phase5_uhrr_6chrom_pf.json")
    svg = SVG(1120, 760)
    svg.text(24, 28, "Figure 2. Six-Chromosome Human Transcriptome Benchmark (HG002: 580,427 reads; UHRR: 534,497 reads; Prior-Free)", size=14.0, weight="bold")

    # Panel A: GLORI m6A F1 + Quant MAE table inset
    svg.panel_label(24, 58, "A", "GLORI m6A Detection F1 (16,835 HG002 / 18,513 UHRR Truth)")
    g_a = ["HG002\n(chr9,16,19–22)", "UHRR\n(chr9,16,19–22)"]
    s_a = [
        ("mk80", COL["mk80"], [hg["channels"]["GLORI m6A"]["modkit@0.80 (r>=10%)"]["f1"], uh["channels"]["GLORI m6A"]["modkit@0.80 (r>=10%)"]["f1"]]),
        ("mk98", COL["mk98"], [hg["channels"]["GLORI m6A"]["modkit@0.98 (r>=5%)"]["f1"], uh["channels"]["GLORI m6A"]["modkit@0.98 (r>=5%)"]["f1"]]),
        ("mk98+gIVT", COL["givt"], [hg["channels"]["GLORI m6A"]["modkit@0.98 + 9mer gIVT sub"]["f1"], uh["channels"]["GLORI m6A"]["modkit@0.98 + 9mer gIVT sub"]["f1"]]),
        ("Shape-only", COL["shape"], [hg["channels"]["GLORI m6A"]["Shape-only (unph DBH)"]["f1"], uh["channels"]["GLORI m6A"]["Shape-only (unph DBH)"]["f1"]]),
        ("PD (PF)", COL["pd"], [hg["channels"]["GLORI m6A"]["PhasedDeconv (1-stage DBH)"]["f1"], uh["channels"]["GLORI m6A"]["PhasedDeconv (1-stage DBH)"]["f1"]]),
        ("2D Oracle", COL["oracle"], [hg["modkit_2d_pareto"]["GLORI m6A"]["oracle_best_f1"]["f1"], uh["modkit_2d_pareto"]["GLORI m6A"]["oracle_best_f1"]["f1"]]),
    ]
    draw_grouped_bars(svg, 78, 108, 455, 195, g_a, s_a, y_max=0.90, y_ticks=[0, 0.2, 0.4, 0.6, 0.8], y_label="F1 Score", fmt="{:.3f}", val_size=7.8)
    # Honest stoichiometry inset (including modkit adapt raw!)
    svg.rect(78, 336, 455, 58, fill="#F8FAFC", stroke="#CBD5E1", sw=1.0, rx=5)
    svg.text(88, 353, "m6A Stoichiometry Quant (HG002 n=12,865 | UHRR n=14,773 — All Baselines):", size=8.8, weight="bold", fill="#1F2937")
    qhg = hg["channels"]["GLORI m6A"]["quant"]
    quh = uh["channels"]["GLORI m6A"]["quant"]
    svg.text(88, 369, f"modkit adapt raw: r={qhg['modkit adapt raw']['r']:.4f} / MAE={qhg['modkit adapt raw']['mae']:.4f}  |  UHRR r={quh['modkit adapt raw']['r']:.4f} / MAE={quh['modkit adapt raw']['mae']:.4f}", size=8.4, fill="#374151")
    svg.text(88, 384, f"modkit r80 raw: r={qhg['modkit r80 raw']['r']:.4f} / MAE={qhg['modkit r80 raw']['mae']:.4f}  |  PhasedDeconv: r={qhg['PhasedDeconv pi_unshrunk']['r']:.4f} / MAE={qhg['PhasedDeconv pi_unshrunk']['mae']:.4f} (UHRR {quh['PhasedDeconv pi_unshrunk']['mae']:.4f})", size=8.4, weight="bold", fill=COL["pd_dark"])

    # Panel B: UBS-seq m5C Precision (Orthogonal Module 2 Win!)
    svg.panel_label(580, 58, "B", "UBS-seq m5C Precision (%) — Orthogonal Module-2 Gain")
    s_b = [
        ("mk98", COL["mk98"], [hg["channels"]["UBS-seq m5C"]["modkit@0.98 (r>=5%)"]["prec"]*100, uh["channels"]["UBS-seq m5C"]["modkit@0.98 (r>=5%)"]["prec"]*100]),
        ("mk98+gIVT", COL["givt"], [hg["channels"]["UBS-seq m5C"]["modkit@0.98 + 9mer gIVT sub"]["prec"]*100, uh["channels"]["UBS-seq m5C"]["modkit@0.98 + 9mer gIVT sub"]["prec"]*100]),
        ("2D Oracle", COL["oracle"], [hg["modkit_2d_pareto"]["UBS-seq m5C"]["oracle_best_f1"]["prec"]*100, uh["modkit_2d_pareto"]["UBS-seq m5C"]["oracle_best_f1"]["prec"]*100]),
        ("Shape-only", COL["shape"], [hg["channels"]["UBS-seq m5C"]["Shape-only (unph DBH)"]["prec"]*100, uh["channels"]["UBS-seq m5C"]["Shape-only (unph DBH)"]["prec"]*100]),
        ("PD (PF)", COL["pd"], [hg["channels"]["UBS-seq m5C"]["PhasedDeconv (1-stage DBH)"]["prec"]*100, uh["channels"]["UBS-seq m5C"]["PhasedDeconv (1-stage DBH)"]["prec"]*100]),
    ]
    draw_grouped_bars(svg, 636, 108, 455, 195, g_a, s_b, y_max=70, y_ticks=[0, 15, 30, 45, 60], y_label="Precision (%)", fmt="{:.1f}%", val_size=8.3)
    svg.rect(636, 336, 455, 58, fill="#EFF6FF", stroke=COL["pd"], sw=1.0, rx=5)
    svg.text(646, 353, "Module-2 PhasedDeconv vs Shape-only Exact Fisher Test (UBS-seq m5C):", size=8.8, weight="bold", fill=COL["pd_dark"])
    svg.text(646, 369, "HG002: 57.4% (35/61) vs 28.3% (36/127), OR = 3.36, p = 1.93e-4 | AUPRC +61%", size=8.5, fill="#1F2937")
    svg.text(646, 384, "UHRR:  56.9% (62/109) vs 34.8% (63/181), OR = 2.46, p = 3.62e-4 | Recall 5.8–10.8%", size=8.5, fill="#1F2937")

    # Panel C: DRACH+1 Phantom m5C Ghost Suppression (Log Scale)
    svg.panel_label(24, 428, "C", "DRACH+1 Phantom m5C Ghosts (8,497 HG002 / 9,633 UHRR Sites)")
    dg_h, dg_u = hg["drach_p1_ghost_audit"], uh["drach_p1_ghost_audit"]
    s_c = [
        ("adapt", COL["adapt"], [dg_h["adapt"], dg_u["adapt"]]),
        ("mk80", COL["mk80"], [dg_h["r80"], dg_u["r80"]]),
        ("mk98+gIVT", COL["givt"], [dg_h["r98_ivt"], dg_u["r98_ivt"]]),
        ("Shape-only", COL["shape"], [dg_h["shape"], dg_u["shape"]]),
        ("PD (PF)", COL["pd"], [dg_h["pd"], dg_u["pd"]]),
    ]
    draw_grouped_bars(svg, 78, 478, 455, 224, g_a, s_c, y_max=6500, y_ticks=[0, 1, 10, 100, 1000, 5000], y_label="Spurious DRACH+1 Calls (log)", log_mode=True, fmt="{:d}", val_size=8.4)
    svg.text(305, 738, "203–391× lower than modkit@0.98+gIVT; 16.5–26.5× lower than Shape-only", size=9.0, weight="bold", fill=COL["pd_dark"], anchor="middle")

    # Panel D: BID-seq pseU Precision & F1
    svg.panel_label(580, 428, "D", "BID-seq pseU Detection F1 (311 HG002 / 291 UHRR Truth)")
    s_d = [
        ("mk80", COL["mk80"], [hg["channels"]["BID-seq pseU"]["modkit@0.80 (r>=10%)"]["f1"], uh["channels"]["BID-seq pseU"]["modkit@0.80 (r>=10%)"]["f1"]]),
        ("mk98", COL["mk98"], [hg["channels"]["BID-seq pseU"]["modkit@0.98 (r>=5%)"]["f1"], uh["channels"]["BID-seq pseU"]["modkit@0.98 (r>=5%)"]["f1"]]),
        ("mk98+gIVT", COL["givt"], [hg["channels"]["BID-seq pseU"]["modkit@0.98 + 9mer gIVT sub"]["f1"], uh["channels"]["BID-seq pseU"]["modkit@0.98 + 9mer gIVT sub"]["f1"]]),
        ("2D Oracle", COL["oracle"], [hg["modkit_2d_pareto"]["BID-seq pseU"]["oracle_best_f1"]["f1"], uh["modkit_2d_pareto"]["BID-seq pseU"]["oracle_best_f1"]["f1"]]),
        ("Shape-only", COL["shape"], [hg["channels"]["BID-seq pseU"]["Shape-only (unph DBH)"]["f1"], uh["channels"]["BID-seq pseU"]["Shape-only (unph DBH)"]["f1"]]),
        ("PD (PF)", COL["pd"], [hg["channels"]["BID-seq pseU"]["PhasedDeconv (1-stage DBH)"]["f1"], uh["channels"]["BID-seq pseU"]["PhasedDeconv (1-stage DBH)"]["f1"]]),
    ]
    draw_grouped_bars(svg, 636, 478, 455, 224, g_a, s_d, y_max=0.22, y_ticks=[0, 0.05, 0.10, 0.15, 0.20], y_label="F1 Score", fmt="{:.3f}", val_size=8.0)
    svg.text(863, 738, "Module 1 drives pseU gain (Prec 22.3% / 13.4%); Module 2 neutral (p = 1.0)", size=9.0, fill="#374151", anchor="middle")
    svg.save("fig2_transcriptome_6chrom_benchmark")


# ==============================================================================
# FIGURE 3: Dense Human rRNA (Cyto 18S+28S & mt 12S+16S + OOD CIGAR Guard)
# ==============================================================================
def make_fig3():
    rr = load_json("phase4_unified_rrna_all.json")
    svg = SVG(1120, 620)
    svg.text(24, 28, "Figure 3. Dense Ribosomal RNA Stress Test (Cytosolic 18S+28S & Mitochondrial 12S+16S rRNA, Frozen v1.0.0)", size=14.0, weight="bold")

    # Panel A: Cyto 18S+28S Precision vs F1 (transparent trade-off!)
    svg.panel_label(24, 58, "A", "Cytosolic 18S+28S rRNA (232 MS-Truth Sites; 12,699 Evaluated)")
    cm = rr["cyto_18s_28s_syn"]["methods"]
    cm_pf = rr["cyto_18s_28s_pf"]["methods"]
    ms = [
        ("adapt", cm["modkit adapt (r>=10%)"]),
        ("mk80", cm["modkit@0.80 (r>=10%)"]),
        ("mk90", cm["modkit@0.90 (r>=10%)"]),
        ("mk98", cm["modkit@0.98 (r>=5%)"]),
        ("Phased", cm["Phased-only (Stage-1)"]),
        ("PD(SYN)", cm["PhasedDeconv (1-stage DBH)"]),
        ("PD(PF)", cm_pf["PhasedDeconv (1-stage DBH)"]),
    ]
    g_a = [m[0] for m in ms]
    s_a = [
        ("Precision (%)", COL["pd"], [m[1]["prec"]*100 for m in ms]),
        ("F1 (%)", COL["shape"], [m[1]["f1"]*100 for m in ms]),
        ("Recall (%)", COL["mk98"], [m[1]["rec"]*100 for m in ms]),
    ]
    draw_grouped_bars(svg, 74, 108, 465, 210, g_a, s_a, y_max=105, y_ticks=[0, 25, 50, 75, 100], y_label="Percentage (%)", fmt="{:.1f}", val_size=7.4, x_size=8.8)
    svg.rect(74, 344, 465, 50, fill="#F8FAFC", stroke="#CBD5E1", sw=1.0, rx=5)
    svg.text(84, 362, "Transparent Precision-vs-Recall Trade-off on Dense Cyto rRNA:", size=8.9, weight="bold", fill="#1F2937")
    svg.text(84, 379, "PD(SYN) achieves highest Precision (93.2%, bleed=3 vs mk98 86.5%/7), F1 0.763 vs mk98 0.786.", size=8.4, fill="#374151")

    # Panel B: mt 12S+16S F1 & AUPRC (including modkit@0.90 honestly!)
    svg.panel_label(580, 58, "B", "Mitochondrial 12S+16S rRNA (5 Modeled + 5 OOD Sites)")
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
    draw_grouped_bars(svg, 636, 108, 455, 210, g_b, s_b, y_max=0.85, y_ticks=[0, 0.2, 0.4, 0.6, 0.8], y_label="Score", fmt="{:.3f}", val_size=8.2, x_size=8.6)
    svg.rect(636, 344, 455, 50, fill="#EFF6FF", stroke=COL["pd"], sw=1.0, rx=5)
    svg.text(646, 362, "Highest AUPRC (0.725) & Zero OOD False Positives (0/5):", size=8.9, weight="bold", fill=COL["pd_dark"])
    svg.text(646, 379, "Beats mk98 (0.500/0.715); mk90 has higher F1 (0.615) but incurs 1/5 OOD FP.", size=8.4, fill="#1F2937")

    # Panel C: Canonical mt-rRNA CIGAR Error Rate OOD Guard (bottom full width)
    svg.panel_label(24, 426, "C", "Out-of-Distribution (OOD) CIGAR Alignment-Error Guard Across 10 Canonical mt-rRNA Sites")
    cs = rr["mt_12s_16s_pf"]["canonical_sites"]
    keys = list(cs.keys())
    labels = [k.replace("(MODELED_DIMER)", "\n(dimer)").replace("(MODELED)", "\n(modeled)").replace("(OOD)", "\n(OOD)") for k in keys]
    errs = [cs[k]["cigar_err"] * 100 for k in keys]
    x0, y0, pw, ph = 74, 452, 1015, 118
    for tv in [0, 15, 30, 45, 60]:
        yy = y0 + ph - (tv / 60.0) * ph
        svg.line(x0, yy, x0 + pw, yy, stroke=COL["grid"], sw=0.9)
        svg.text(x0 - 7, yy + 3.5, f"{tv}%", size=9.0, fill=COL["muted"], anchor="end")
    # Threshold line at 45%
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
        svg.text(bx + bw / 2, by - 4, f"{ev:.1f}%", size=8.5, weight="bold" if cs[k]["ood_warn"] else "normal", fill=bc if cs[k]["ood_warn"] else "#374151", anchor="middle")
        for li, ln in enumerate(lb.split("\n")):
            svg.text(bx + bw / 2, y0 + ph + 14 + li * 11, ln, size=8.0, weight="bold" if li == 0 else "normal", fill="#1F2937" if li == 0 else COL["muted"], anchor="middle")
    svg.save("fig3_dense_rrna_and_ood_guard")


# ==============================================================================
# FIGURE 4: Phase-6 Causal METTL3 Inhibition (STM2457) Matched-Read @v1 vs @v2
# ==============================================================================
def make_fig4():
    v1_8 = load_json("phase6_causal_hd106_v1_8chrom_frozen.json")["modes"]["prior_free"]
    v2_8 = load_json("phase6_causal_hd106_v2_8chrom_frozen.json")["modes"]["prior_free"]
    v1_24 = load_json("phase6_causal_hd106_v1_24chrom.json")["modes"]["prior_free"]
    v2_24 = load_json("phase6_causal_hd106_v2_24chrom.json")["modes"]["prior_free"]

    svg = SVG(1120, 620)
    svg.text(24, 28, "Figure 4. Causal METTL3 Inhibition (HD10.6 DMSO vs STM2457) on Read-Matched Dorado v6.0.0 @v1 and @v2", size=14.0, weight="bold")

    # Panel A: @v1 Causal DRACH+1 Ghost Collapse + Preemptive PD Rejection
    svg.panel_label(24, 58, "A", "@v1 Causal Closure: METTL3 Inhibition Collapses DRACH+1 m5C Ghosts")
    c1_8 = v1_8["causal_analysis"]["causal_drach_p1_m5C_ghosts"]
    c1_24 = v1_24["causal_analysis"]["causal_drach_p1_m5C_ghosts"]
    g_a = ["8-Chr Frozen (v1.0.0)\nDMSO", "8-Chr Frozen (v1.0.0)\n+STM2457", "24-Chr Archive*\nDMSO", "24-Chr Archive*\n+STM2457"]
    s_a = [
        ("modkit@0.80", COL["mk80"], [c1_8["dmso_calls"]["modkit_80"], c1_8["stm_calls"]["modkit_80"], c1_24["dmso_calls"]["modkit_80"], c1_24["stm_calls"]["modkit_80"]]),
        ("modkit@0.98", COL["mk98"], [c1_8["dmso_calls"]["modkit_98"], c1_8["stm_calls"]["modkit_98"], c1_24["dmso_calls"]["modkit_98"], c1_24["stm_calls"]["modkit_98"]]),
        ("PhasedDeconv", COL["pd"], [c1_8["dmso_calls"]["phaseddeconv"], c1_8["stm_calls"]["phaseddeconv"], c1_24["dmso_calls"]["phaseddeconv"], c1_24["stm_calls"]["phaseddeconv"]]),
    ]
    draw_grouped_bars(svg, 78, 108, 455, 200, g_a, s_a, y_max=32, y_ticks=[0, 5, 10, 15, 20, 25, 30], y_label="DRACH+1 Ghost Calls", fmt="{:d}", val_size=8.8, x_size=8.6)
    svg.rect(78, 344, 455, 62, fill="#EFF6FF", stroke=COL["pd"], sw=1.0, rx=5)
    svg.text(88, 362, "Causal Ghost Fate Under STM2457 (m6A drops -94.1% 8-chr / -93.2% 24-chr):", size=8.8, weight="bold", fill=COL["pd_dark"])
    svg.text(88, 379, "• 8-Chr Frozen: 7/7 (100%) vanish (-86.1%, Wilcoxon p = 0.018); PD rejected 7/7 in DMSO.", size=8.3, fill="#1F2937")
    svg.text(88, 395, "• 24-Chr Archive*: 25/27 (92.6%) vanish (-86.6%, p = 8.29e-6); dose-resp ρ = 0.378 (p = 0.014).", size=8.3, fill="#1F2937")

    # Panel B: Brand-New Dorado v2.2.0 @v2 Durability (GLORI m6A F1 & Residual Precision)
    svg.panel_label(580, 58, "B", "Durability on Dorado v2.2.0 @v2 (Where DRACH+1 Bleed Is Patched)")
    m2_8 = v2_8["dmso_truth"]["GLORI_m6A"]["methods"]
    m2_24 = v2_24["dmso_truth"]["GLORI_m6A"]["methods"]
    g_b = ["8-Chr Frozen\nDMSO m6A F1", "24-Chr Archive*\nDMSO m6A F1", "8-Chr Frozen\nSTM Resid. Prec", "24-Chr Archive*\nSTM Resid. Prec"]
    ms2_8 = v2_8["stm_truth"]["GLORI_m6A"]["methods"]
    ms2_24 = v2_24["stm_truth"]["GLORI_m6A"]["methods"]
    s_b = [
        ("adapt", COL["adapt"], [m2_8["modkit_adapt"]["f1"], m2_24["modkit_adapt"]["f1"], ms2_8["modkit_adapt"]["prec"], ms2_24["modkit_adapt"]["prec"]]),
        ("mk80", COL["mk80"], [m2_8["modkit_80"]["f1"], m2_24["modkit_80"]["f1"], ms2_8["modkit_80"]["prec"], ms2_24["modkit_80"]["prec"]]),
        ("mk98", COL["mk98"], [m2_8["modkit_98"]["f1"], m2_24["modkit_98"]["f1"], ms2_8["modkit_98"]["prec"], ms2_24["modkit_98"]["prec"]]),
        ("PD (PF)", COL["pd"], [m2_8["phaseddeconv"]["f1"], m2_24["phaseddeconv"]["f1"], ms2_8["phaseddeconv"]["prec"], ms2_24["phaseddeconv"]["prec"]]),
    ]
    draw_grouped_bars(svg, 636, 108, 455, 200, g_b, s_b, y_max=1.12, y_ticks=[0, 0.25, 0.50, 0.75, 1.00], y_label="F1 / Precision", fmt="{:.2f}", val_size=8.0, x_size=8.4)
    svg.rect(636, 344, 455, 62, fill="#ECFDF5", stroke=COL["shape"], sw=1.0, rx=5)
    svg.text(646, 362, "Honest @v2 Scope: Module 1 Drives Zero-IVT Gains After @v2 Patch:", size=8.8, weight="bold", fill="#065F46")
    svg.text(646, 379, "• @v2 eliminates DRACH+1 m5C (0/14); PD == Shape-only on @v2 truth channels.", size=8.3, fill="#1F2937")
    svg.text(646, 395, "• Yet PD still adds +6.4–8.3 pp m6A F1 & cuts 2'-O-Me calls -96.2% to -98.1%.", size=8.3, fill="#1F2937")

    # Panel C: 2'-O-Me Uncalibrated Drift Suppression across @v1 and @v2 (DMSO & STM2457)
    svg.panel_label(24, 434, "C", "All-4 2'-O-Me Channel Drift Suppression Across @v1 and @v2 (modkit@0.80 vs PhasedDeconv)")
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
    draw_grouped_bars(svg, 78, 474, 1010, 106, g_c, s_c, y_max=420, y_ticks=[0, 100, 200, 300, 400], y_label="2'-O-Me Calls", fmt="{:d}", val_size=8.8, x_size=8.8)
    svg.text(24, 610, "*Provenance note: 8-Chr runs use the single frozen v1.0.0 engine; 24-Chr Colab archival runs (pre-P0 engine) are shown transparently for whole-genome comparison.", size=8.4, fill=COL["muted"])
    svg.save("fig4_causal_stm2457_v1_vs_v2")


# ==============================================================================
# FIGURE 5: Phase-7B Biophysical Pore-Masking & Simpson's-Paradox Controls
# ==============================================================================
def make_fig5():
    p7 = load_json("phase7b_biophysical_controls.json")
    hg, uh = p7["HG002"], p7["UHRR"]
    svg = SVG(1140, 780)
    svg.text(24, 28, "Figure 5. Single-Molecule Cis Coupling Biophysical & Simpson's-Paradox Controls (65,509 GLORI-Validated Pairs)", size=14.0, weight="bold")

    # Panel A: Single-nt d = 4..12 profile (HG002 & UHRR, Raw vs CMH-Q)
    svg.panel_label(24, 58, "A", "Single-Nucleotide Profile (d = 4–12 nt): Sharp d = 4 Constriction Exclusion")
    x0, y0, pw, ph = 78, 96, 465, 210
    ds = [str(d) for d in range(4, 13)]
    ymin, ymax = -1.5, 0.75

    def ymap_a(v):
        return y0 + ph - ((v - ymin) / (ymax - ymin)) * ph

    for tv in [-1.5, -1.0, -0.5, 0.0, 0.5]:
        yy = ymap_a(tv)
        svg.line(x0, yy, x0 + pw, yy, stroke="#9CA3AF" if tv == 0 else COL["grid"], sw=1.2 if tv == 0 else 0.9, dash="4,3" if tv == 0 else None)
        svg.text(x0 - 7, yy + 3.5, f"{tv:+.1f}", size=9.2, fill=COL["muted"], anchor="end")
    svg.line(x0, y0, x0, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.line(x0, y0 + ph, x0 + pw, y0 + ph, stroke=COL["axis"], sw=1.2)
    svg.text(x0 - 44, y0 + ph / 2, "Median log2(OR)", size=10.2, weight="bold", fill=COL["axis"], anchor="middle", rotate=-90)

    # Shaded pore window d=4..8
    xs = [x0 + (i + 0.5) * (pw / len(ds)) for i in range(len(ds))]
    svg.rect(x0 + 2, y0, xs[4] - x0 + 18, ph, fill="#FEF2F2", opacity=0.65)
    svg.text(x0 + 12, y0 + 15, "Pore window (d = 4–8 nt)", size=8.8, weight="bold", fill="#991B1B")

    curves_a = [
        ("HG002 Raw", COL["pd"], "none", [hg["single_nt_d4_to_12"][d]["median_log2_or"] for d in ds]),
        ("HG002 CMH-Q", COL["pd_dark"], "4,3", [hg["single_nt_d4_to_12"][d]["median_log2_or_cmh_q"] for d in ds]),
        ("UHRR Raw", COL["accent"], "none", [uh["single_nt_d4_to_12"][d]["median_log2_or"] for d in ds]),
        ("UHRR CMH-Q", "#9A3412", "4,3", [uh["single_nt_d4_to_12"][d]["median_log2_or_cmh_q"] for d in ds]),
    ]
    for cname, cc, dash, vals in curves_a:
        pts = [(xs[i], ymap_a(vals[i])) for i in range(len(ds))]
        svg.polyline(pts, stroke=cc, sw=2.1, dash=None if dash == "none" else dash)
        for px, py in pts:
            svg.circle(px, py, 3.6, fill=cc)
    for i, d in enumerate(ds):
        svg.text(xs[i], y0 + ph + 15, f"{d}", size=9.5, weight="bold" if d == "4" else "normal", fill=COL["axis"], anchor="middle")
    svg.text(x0 + pw / 2, y0 + ph + 31, "Inter-site Distance d (nt) — HG002 d=4: 89.7% OR < 1 (n=29)", size=9.2, fill="#374151", anchor="middle")
    # Legend A
    lx, ly = x0 + 145, y0 + 15
    for cname, cc, dash, _ in curves_a:
        svg.line(lx, ly - 3, lx + 16, ly - 3, stroke=cc, sw=2.2, dash=None if dash == "none" else dash)
        svg.text(lx + 20, ly, cname, size=8.3, fill="#1F2937")
        lx += 82

    # Panel B: Long-Range Distance Decay d=4..2000 (Raw vs CMH-Q, HG002 vs UHRR)
    svg.panel_label(590, 58, "B", "Distance Decay to d = 2,000 nt: Transcript Baseline vs Exon-Scale Excess")
    x1, y1, pw1, ph1 = 646, 96, 468, 210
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
        svg.text(x1 - 7, yy + 3.5, f"{tv:+.1f}", size=9.2, fill=COL["muted"], anchor="end")
    svg.line(x1, y1, x1, y1 + ph1, stroke=COL["axis"], sw=1.2)
    svg.line(x1, y1 + ph1, x1 + pw1, y1 + ph1, stroke=COL["axis"], sw=1.2)
    svg.text(x1 - 44, y1 + ph1 / 2, "Median log2(OR)", size=10.2, weight="bold", fill=COL["axis"], anchor="middle", rotate=-90)

    xs_b = [x1 + (i + 0.5) * (pw1 / len(bins)) for i in range(len(bins))]
    # Highlight far baseline level for HG002 CMH-Q (+0.2337)
    y_floor = ymap_b(hg["distance_decay_bins_d4_to_2000"]["d_501_2000_baseline"]["median_log2_or_cmh_q"])
    svg.line(x1, y_floor, x1 + pw1, y_floor, stroke=COL["pd"], sw=1.2, dash="3,3", opacity=0.7)
    svg.text(x1 + pw1 - 4, y_floor + 12, "Clonal HG002 far floor (+0.234)", size=8.4, fill=COL["pd_dark"], anchor="end")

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
    for i, (bk, bl) in enumerate(bins):
        svg.text(xs_b[i], y1 + ph1 + 15, bl, size=9.0, weight="bold" if i in (0, 2, 5) else "normal", fill=COL["axis"], anchor="middle")
    svg.text(x1 + pw1 / 2, y1 + ph1 + 31, "d=21–100 > d=501–2000 (CMH-Q MWU: HG002 p=4.05e-5, UHRR p=5.62e-4)", size=8.8, weight="bold", fill=COL["pd_dark"], anchor="middle")
    lx, ly = x1 + 14, y1 + 15
    for cname, cc, dash, _ in curves_b:
        svg.line(lx, ly - 3, lx + 16, ly - 3, stroke=cc, sw=2.2, dash=dash)
        svg.text(lx + 20, ly, cname, size=8.3, fill="#1F2937")
        lx += 96

    # Panel C: Forensic Single-Locus Forest Plot (All vs Pure Dominant Isoform vs Pure Isoform CMH-Q)
    svg.panel_label(24, 382, "C", "Forensic Single-Locus Survival Under MAPQ ≥ 60, Single Dominant Splice Isoform, and CMH Read-Q Stratification")
    loci = [
        ("IER2_d6", "IER2 (d=6, 0-intron)"),
        ("PHF5A_d4", "PHF5A (d=4, 3-intron)"),
        ("CALR_d8", "CALR (d=8, 8-intron)"),
        ("TOMM22_d98", "TOMM22 (d=98, 3-intron)"),
        ("APOBEC3C_d26", "APOBEC3C (d=26, 3-intron)"),
        ("APOBEC3C_d66", "APOBEC3C (d=66, 3-intron)"),
        ("APOBEC3C_d92", "APOBEC3C (d=92, 3-intron)"),
    ]
    # Horizontal log2(OR) dot-comparison plot: left half Clonal HG002, right half 10-Line UHRR
    for col_i, (ds_lbl, dso, xstart) in enumerate([("Clonal HG002 (chr19+chr22)", hg, 200), ("10-Cell-Line Pool UHRR (chr19+chr22)", uh, 690)]):
        pw_c = 410
        ytop = 428
        row_h = 44
        ph_c = row_h * len(loci)
        lmin, lmax = -3.0, 4.5

        def xmap(lor):
            return xstart + ((max(min(lor, lmax), lmin) - lmin) / (lmax - lmin)) * pw_c

        svg.text(xstart + pw_c / 2, ytop - 16, ds_lbl, size=10.8, weight="bold", fill="#111827", anchor="middle")
        for tv in [-2, -1, 0, 1, 2, 3, 4]:
            xx = xmap(tv)
            svg.line(xx, ytop, xx, ytop + ph_c, stroke="#6B7280" if tv == 0 else COL["grid"], sw=1.3 if tv == 0 else 0.9, dash="4,3" if tv == 0 else None)
            or_lbl = f"{2**tv:g}" if tv >= 0 else f"1/{2**(-tv)}"
            svg.text(xx, ytop + ph_c + 15, f"{tv:+d} ({or_lbl}×)", size=8.4, fill=COL["muted"], anchor="middle")
        svg.line(xstart, ytop + ph_c, xstart + pw_c, ytop + ph_c, stroke=COL["axis"], sw=1.1)

        for ri, (lk, ltitle) in enumerate(loci):
            ry = ytop + (ri + 0.5) * row_h
            if ri % 2 == 0:
                svg.rect(xstart, ytop + ri * row_h, pw_c, row_h, fill="#F9FAFB")
            if col_i == 0:
                svg.text(xstart - 10, ry + 4, ltitle, size=9.3, weight="bold", fill="#1F2937", anchor="end")
            fd = dso["forensic_loci"][lk]
            or_all = math.log2(fd["all_mapq10"]["or"])
            or_iso = math.log2(fd["pure_dominant_isoform_mapq60"]["or"])
            or_cmh = math.log2(fd["pure_dominant_isoform_mapq60"]["or_cmh_q"])
            svg.line(xmap(min(or_all, or_iso, or_cmh)), ry, xmap(max(or_all, or_iso, or_cmh)), ry, stroke="#9CA3AF", sw=1.6)
            svg.circle(xmap(or_all), ry - 6, 4.3, fill=COL["mk80"])
            svg.circle(xmap(or_iso), ry, 4.8, fill=COL["pd"])
            svg.circle(xmap(or_cmh), ry + 6, 4.6, fill=COL["accent"])
            # Annotate pure-isoform CMH OR and n
            n_iso = fd["pure_dominant_isoform_mapq60"]["n"]
            val_cmh = fd["pure_dominant_isoform_mapq60"]["or_cmh_q"]
            tx = xmap(max(or_all, or_iso, or_cmh)) + 8
            if tx > xstart + pw_c - 65:
                tx = xmap(min(or_all, or_iso, or_cmh)) - 8
                anc = "end"
            else:
                anc = "start"
            svg.text(tx, ry + 4, f"CMH={val_cmh:.2f} (n={n_iso})", size=8.0, weight="bold", fill="#1F2937", anchor=anc)

    # Bottom legend + honest IER2 Fréchet expectation note
    lx, ly = 200, 760
    for lbl, cc in [("All MAPQ≥10", COL["mk80"]), ("Pure Dominant Isoform (MAPQ≥60)", COL["pd"]), ("Pure Dominant Isoform + CMH-Q", COL["accent"])]:
        svg.circle(lx, ly - 3, 4.5, fill=cc)
        svg.text(lx + 10, ly, lbl, size=9.2, weight="bold", fill="#1F2937")
        lx += len(lbl) * 6.0 + 36
    svg.text(24, 774, "Note: On single-exon IER2 (d=6), HG002 p11_ont=43.8% (UHRR 51.5%) falls below HeLa/HEK293T GLORI reference Fréchet expectation (61.9%) while exceeding within-sample ONT LB (41.7%/50.1%).", size=8.1, fill=COL["muted"])
    svg.save("fig5_biophysical_cis_controls")


def main():
    print(f"Generating publication-grade Figs. 1–5 into {FIG_DIR} ...")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("ALL 5 FIGURES GENERATED (SVG + PDF + 300-DPI PNG)!")


if __name__ == "__main__":
    main()
