"""Figure 1 - the audit, its exits, and where this paper's own claims stop."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from paths import DATA, INPUT, FIG
import numpy as np
import pandas as pd
from style import setup, OI, INK, INK2, MUTED, fs, save_png
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

setup(1.316)
# The two G2 figures are read from the deposited tables, not typed in. An
# earlier version of this script carried 0.079 for the staging window - the
# value Results and Table 1 held before the null was rebuilt - so the figure
# disagreed with the text it was drawn from. Reading the deposit removes that.
_rest = pd.read_csv(DATA + "restriction.csv")
PANEL_REC = float(_rest.p_ward_all.iloc[0])
_pn = pd.read_csv(DATA + "pathology_null.csv")["bp"].dropna().to_numpy()
_pe = pd.read_csv(DATA + "pathology_engine.csv")
_stage_bp = float(_pe.loc[_pe.component == "Hier_k3_bp1", "breakpoint"].iloc[0])
STAGING_REC = float((np.abs(_pn - _stage_bp) <= 0.05).mean())

fig = plt.figure(figsize=(7.3, 6.5))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

def box(x, y, w, h, text, fc="#ffffff", ec=INK2, fsz=7.2, lw=0.8, weight=None, tc=INK, r=1.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                linewidth=lw, edgecolor=ec, facecolor=fc, zorder=3))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs(fsz),
            color=tc, zorder=4, linespacing=1.35, fontweight=weight)

def arrow(x1, y1, x2, y2, color=INK2, lw=0.9):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=8, linewidth=lw, color=color, zorder=2))

ax.text(2, 97.2, "a", fontsize=fs(10), fontweight="bold", color=INK)
ax.text(6.5, 97.2, "A reported boundary enters the audit", fontsize=fs(8.2), color=INK, va="center")
box(3, 87.0, 17, 8.4, "reported\nboundary", fc="#f3f3f5", fsz=7.4, weight="bold")

# The order is logical: a position that matched noise also returns is not worth
# asking further questions about, so specificity comes before redundancy.
gates = [
    ("G1  observability", "which markers clear the detection\nfloor and the ambient band?", OI["purple"]),
    ("G2  specificity", "is it absent from matched random\npanels, scored on the same statistic?", OI["green"]),
    ("G3  independence", "do the agreeing components carry\nindependent evidence?", OI["orange"]),
    ("G4  donor stability", "does it survive leave-one-donor-out\nand a donor bootstrap?", OI["vermillion"]),
    ("G5  region / cohort", "is it recovered where composition\nallows the same question?", OI["blue"]),
]
EXIT = [("not observable", OI["vermillion"]),
        ("not specific\n— a property of the grid", OI["green"]),
        ("unevaluable\n— agreement is redundancy", OI["orange"]),
        ("unevaluable\n— carried by one donor", OI["orange"]),
        ("dataset-specific", OI["purple"])]

GY, x0, w, h, dy = 87.0, 25, 39, 8.4, 9.8
ys = [GY - i * dy for i in range(len(gates))]
for i, ((nm, sub, col), y) in enumerate(zip(gates, ys)):
    ax.add_patch(Rectangle((x0, y), 1.5, h, color=col, zorder=4))
    box(x0, y, w, h, "", fc="#ffffff", ec=INK2, lw=0.7)
    ax.text(x0 + 3.4, y + h * 0.68, nm, fontsize=fs(7.2), fontweight="bold", color=INK, va="center", zorder=5)
    ax.text(x0 + 3.4, y + h * 0.25, sub, fontsize=fs(6.0), color=INK2, va="center", zorder=5, linespacing=1.3)
    if i == 0: arrow(20, 89.0, x0 - 0.6, y + h / 2)
    else:      arrow(x0 + w / 2, ys[i - 1], x0 + w / 2, y + h + 0.4)
    arrow(x0 + w + 0.4, y + h / 2, 70.5, y + h / 2, color=EXIT[i][1], lw=0.9)
    ax.text(71.5, y + h / 2, EXIT[i][0], fontsize=fs(6.4), color=EXIT[i][1],
            va="center", ha="left", fontweight="bold", linespacing=1.25)

arrow(x0 + w / 2, ys[-1], x0 + w / 2, ys[-1] - 4.0)
box(x0 + 4.5, ys[-1] - 11.4, 30, 7.0, "generalizable", fc="#eef6f2", ec=OI["green"],
    fsz=7.6, weight="bold", tc=INK, lw=1.0)
ax.text(49, ys[-1] - 14.4, "the earliest failing gate sets the verdict; every gate outcome is reported",
        fontsize=fs(6.2), ha="center", color=INK2, style="italic")

# ---------------- the three cases --------------------------------------------
ax.text(2, 30.6, "b", fontsize=fs(10), fontweight="bold", color=INK)
ax.text(6.5, 30.6, "Three of the claims audited here, and the gate at which each stops",
        fontsize=fs(8.2), color=INK, va="center")

cases = [
    # Verdict wording follows Table 1 and Results: the staging recurrence does
    # not certify the window, but it is not the same exit as the panel's - the
    # window departs from the position the grid forces, and the panel does not.
    # Calling both "not specific" would erase the contrast the paper rests on.
    ("CPS 0.4–0.6\n(atlas authors)", f"G1 pass\nG2  recurrence {STAGING_REC:.3f}", "not certified",
     OI["green"], "#eef6f2"),
    ("CPS 0.207\n(this panel)", f"G1 pass on restriction\nG2  recurrence {PANEL_REC:.3f}", "not specific",
     OI["orange"], "#fdf4e8"),
    ("HMOX1\n(largest effect)", "G1 fail\n25 of 84 donors", "not observable",
     OI["vermillion"], "#fdeee8"),
]
# The closing note below is three lines of 6.2 pt. On a 5.3 inch figure with the
# axis at 0-100, one line is 6.2 * linespacing / 3.816 axis units, so the note
# needs about 6.3 units of clear space. Anchoring it va="center" at y=2.0 gave
# it 2.0 units below and let it grow up through the boxes, which started at 5.2,
# and down past the bottom edge. The boxes now start at B0 and the note hangs
# from just under them, so the clearance holds if the wording changes length.
B0, BH = 13.2, 14.8
bw, bx0, gap = 28.5, 5.5, 3.2
for i, (who, where, verdict, col, fc) in enumerate(cases):
    x = bx0 + i * (bw + gap)
    box(x, B0, bw, BH, "", fc=fc, ec=col, lw=1.0)
    ax.text(x + bw / 2, B0 + 12.1, who, fontsize=fs(7.4), ha="center", va="center", color=INK,
            fontweight="bold", linespacing=1.3, zorder=5)
    ax.text(x + bw / 2, B0 + 7.0, where, fontsize=fs(6.2), ha="center", va="center", color=INK2,
            zorder=5, linespacing=1.35)
    ax.add_patch(Rectangle((x + 3.0, B0 + 1.3), bw - 6, 3.6, facecolor=col, alpha=0.18,
                           edgecolor="none", zorder=4))
    ax.text(x + bw / 2, B0 + 3.1, verdict, fontsize=fs(6.9), ha="center", va="center", color=col,
            fontweight="bold", zorder=5, linespacing=1.2)

ax.text(50, B0 - 0.8, "No claim examined here reaches “generalizable”, and only the atlas authors’"
        "\nwindow departs from the position the grid forces (Figure 5). That the audit"
        "\ncertifies planted boundaries in 16 of 16 synthetic panels (Figure 2) is what"
        "\nseparates this result from a procedure that rejects everything. A null at G1"
        "\nis not evidence of no change — only that the assay cannot see it.",
        fontsize=fs(6.2), ha="center", va="top", color=INK2, style="italic", linespacing=1.30)

save_png(fig, FIG + "Figure1.png")
# Fixed metadata: an embedded creation time would make the same figure differ
# byte for byte between runs and break the reproducibility diff.
fig.savefig(FIG + "Figure1.pdf", metadata={"CreationDate": None})
print("saved Figure1")
