#!/usr/bin/env python3
"""Create thesis Figure 4.12 as editable vector PDF/SVG and 600-dpi PNG."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = Path("results/figures")
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
fig, ax = plt.subplots(figsize=(16, 9))
ax.set(xlim=(0, 16), ylim=(0, 9))
ax.axis("off")
fig.patch.set_facecolor("white")

def box(x, y, w, h, title, body="", face="#FFFFFF", title_size=10.5, body_size=9):
    p = FancyBboxPatch((x, y), w, h,
        boxstyle="round,pad=0.035,rounding_size=0.12",
        linewidth=1.15, edgecolor="#333333", facecolor=face)
    ax.add_patch(p)
    if body:
        ax.text(x+w/2, y+h*0.69, title, ha="center", va="center",
                fontsize=title_size, fontweight="bold", color="#202020")
        ax.text(x+w/2, y+h*0.32, body, ha="center", va="center",
                fontsize=body_size, color="#333333", linespacing=1.3)
    else:
        ax.text(x+w/2, y+h/2, title, ha="center", va="center",
                fontsize=title_size, fontweight="bold", color="#202020")

def arrow(a, b, lw=1.15):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=13,
        linewidth=lw, color="#444444", shrinkA=3, shrinkB=3))

ax.text(8, 8.63, "INTEGRATED CONCEPTUAL MODEL OF CANDIDATE-GENE EVIDENCE",
        ha="center", va="center", fontsize=15, fontweight="bold", color="#202020")
ax.text(8, 8.28, "Female fertility traits in cattle",
        ha="center", va="center", fontsize=10, color="#555555")

box(3.05, 7.25, 9.9, 0.72, "SEVEN PREDEFINED CANDIDATE GENES",
    "GDF9   •   BMP15   •   FSHR   •   LHCGR   •   AMH   •   ESR1   •   IGF1",
    "#F2F2F2", 12, 10)
arrow((8, 7.22), (4.1, 6.66))
arrow((8, 7.22), (11.9, 6.66))

box(0.55, 5.55, 7.1, 1.05, "DIRECT FERTILITY GENETIC EVIDENCE",
    "Systematic-review candidate-specific findings\nCurated GWAS overlap assessment (no qualifying overlaps)", "#EEF3F8", 11, 9.0)
box(8.35, 5.55, 7.1, 1.05, "SUPPORTING MOLECULAR EVIDENCE",
    "Complementary molecular characterisation across four domains",
    "#F2F2F2", 11, 9.5)

box(1.45, 4.35, 5.3, 0.78, "FEMALE FERTILITY TRAITS",
    "Age at First Calving (AFC)   •   Calving Interval (CI)   •   Days Open (DO)",
    "#FFFFFF", 10.5, 8.6)
arrow((4.1, 5.53), (4.1, 5.17))

xs = [8.45, 10.17, 11.89, 13.61]
domains = [
    ("VARIANT EVIDENCE", "Functional variant\ncharacterisation"),
    ("PATHWAY ANNOTATION", "GO • KEGG • Reactome"),
    ("EXPRESSION", "Reproductive-context\ngene expression"),
    ("NETWORK", "Protein–protein\ninteraction analysis"),
]
for x, (head, body) in zip(xs, domains):
    box(x, 4.35, 1.58, 0.92, head, body, "#FFFFFF", 7.6, 7.6)

for target_x in [9.24, 10.96, 12.68, 14.40]:
    arrow((11.9, 5.53), (target_x, 5.30), 0.95)

box(3.15, 3.05, 9.7, 0.85, "INTEGRATED CANDIDATE-SPECIFIC EVIDENCE PROFILES",
    "Evidence availability  •  findings  •  consistency  •  interpretative limitations",
    "#F2F2F2", 12, 9.5)
arrow((4.1, 4.33), (6.0, 3.92))
arrow((11.9, 4.33), (10.0, 3.92))
arrow((8, 3.03), (4.25, 2.35))
arrow((8, 3.03), (11.75, 2.35))

box(0.75, 1.25, 7.0, 1.0, "GROUP A — DIRECT FERTILITY RECORDS IDENTIFIED",
    "IGF1   •   LHCGR   •   FSHR", "#EEF3F8", 10.5, 11)
box(8.25, 1.25, 7.0, 1.0, "GROUP B — NO QUALIFYING DIRECT FERTILITY RECORDS IDENTIFIED",
    "GDF9   •   BMP15   •   AMH   •   ESR1", "#F2F2F2", 9.6, 11)

ax.text(8, 0.72,
    "Groups describe evidence coverage, not a ranking of biological importance or fertility effects.",
    ha="center", va="center", fontsize=9.2, fontweight="bold", color="#333333")
ax.text(8, 0.38,
    "Connectors indicate evidence integration; they do not represent experimentally established causal relationships.",
    ha="center", va="center", fontsize=8.5, color="#555555")

fig.subplots_adjust(left=0.025, right=0.975, top=0.98, bottom=0.04)
for ext, kwargs in [
    ("png", {"dpi": 600}),
    ("pdf", {}),
    ("svg", {}),
]:
    target = OUT / f"figure_4_12_integrated_conceptual_model.{ext}"
    fig.savefig(target, bbox_inches="tight", facecolor="white", **kwargs)
plt.close(fig)

print("Created Figure 4.12:")
for ext in ("png", "pdf", "svg"):
    print(OUT / f"figure_4_12_integrated_conceptual_model.{ext}")
