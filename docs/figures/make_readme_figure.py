"""Build the README summary figure from the sealed Experiment B summary.

Reads results/B_viability/powered_d2/summary.csv (sealed; not modified) and writes
docs/figures/readme_psep_vs_separation.png. Shows separation success P_sep for
GIBF (independent per-mode inversion) and MMV-L1 (joint inversion of the same
modes) at inter-source phase 90 deg, the two pre-registered confirmatory SNRs,
pinned regularization (x1), oracle mode count, n_snap = 64, at d = 1, 2, 3 grid
cells (63.5 km per cell). Presentation only: it adjudicates nothing.

Run from the repository root:  python docs/figures/make_readme_figure.py
"""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "results/B_viability/powered_d2/summary.csv"
OUT = ROOT / "docs/figures/readme_psep_vs_separation.png"
CELL_KM = 63.456  # SPEC section S.10
SNRS = (5, 10)
DS = (1, 2, 3)
GIBF, MMV = "#257de0", "#f47230"
INK, MUTED, GRID = "#1f2328", "#59636e", "#e6e8eb"

rows = {r["cell_id"] + "|" + r["arm"]: r for r in csv.DictReader(SRC.open())}


def cell(snr, d):
    return rows[f"B2|phi=90|snr={snr}|d={d}|nsnap=64|oracle_on_x1"]


fig, axes = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True, dpi=200)
w = 0.36
for ax, snr in zip(axes, SNRS):
    for i, d in enumerate(DS):
        r = cell(snr, d)
        for off, key, color, name in ((-w / 2, "gibf", GIBF, "GIBF (per-mode)"),
                                      (w / 2, "mmv", MMV, "MMV-L1 (joint)")):
            m = float(r[f"psep_{key}_mean"])
            lo, hi = float(r[f"psep_{key}_ci_lo"]), float(r[f"psep_{key}_ci_hi"])
            ax.bar(i + off, m, width=w - 0.04, color=color, label=name if i == 0 else None,
                   edgecolor="white", linewidth=1)
            ax.errorbar(i + off, m, yerr=[[m - lo], [hi - m]], color=INK, lw=1, capsize=2)
            ax.text(i + off, max(m, 0) + 0.03, f"{m:.2f}", ha="center", va="bottom",
                    fontsize=8.5, color=INK)
    ax.set_xticks(range(len(DS)))
    ax.set_xticklabels([f"{d} cell{'s' if d > 1 else ''}\n{d * CELL_KM:.0f} km" for d in DS],
                       color=INK)
    ax.set_title(f"SNR {snr} dB", color=INK, fontsize=11)
    ax.set_ylim(0, 1.12)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED)
    ax.set_xlabel("source separation", color=MUTED)
axes[0].set_ylabel("separation success $P_{sep}$", color=MUTED)
axes[0].legend(frameon=False, loc="upper left", fontsize=9)
fig.suptitle("Both sources found as separate peaks (10,000 synthetic trials per bar; "
             "phase offset 90°; 95% CI)", color=INK, fontsize=10.5)
fig.tight_layout()
fig.savefig(OUT, facecolor="white")
print(f"wrote {OUT.relative_to(ROOT)}")
