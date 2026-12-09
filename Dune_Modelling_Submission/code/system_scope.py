from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

navy, teal, gold, muted = "#172b3a", "#087f72", "#a75d18", "#4b6574"
fig, ax = plt.subplots(figsize=(12.2, 4.1), layout="constrained")
ax.set(xlim=(0, 12.2), ylim=(0, 4.25))
ax.axis("off")

def node(x, y, w, h, title, detail, face, line=navy):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.035,rounding_size=0.09",
        ec=line, fc=face, lw=1.2,
    ))
    ax.text(x+w/2, y+h*.66, title, va="center", ha="center", fontsize=11, color=navy, weight="bold")
    if detail:
        ax.text(x+w/2, y+h*.28, detail, va="center", ha="center", fontsize=9, color=muted)

def arrow(a, b, hue=teal, radius=0., dotted=False, zorder=2):
    ax.add_patch(FancyArrowPatch(
        a, b, arrowstyle="-|>", mutation_scale=13, ec=hue, fc=hue,
        connectionstyle=f"arc3,rad={radius}", lw=1.5, shrinkA=0, shrinkB=0,
        linestyle=(0, (4, 3)) if dotted else "-", zorder=zorder,
    ))

node(.25, 2.74, 2.4, .81, "Irrigation input Q", "m³/year", "#eaf0f3")
node(3.48, 3.18, 2.68, .81, "Effective irrigation J", "J = (1 − f) Q", "#e7f5f0", teal)
node(3.48, 2.07, 2.68, .81, "Ecological inflow q", "q = f Q", "#f8f1e8", gold)
node(7.22, 2.74, 2.68, .81, "Accessible water E", "m³ within the habitat", "#f8f1e8", gold)
ax.text(10.54, 3.14, "Background\nsupply r₀", fontsize=9, color=muted, va="center")
arrow((2.65,3.18),(3.48,3.52))
arrow((2.65,3.02),(3.48,2.45),gold)
arrow((6.16,2.48),(7.22,2.92),gold)
arrow((10.46,3.14),(9.91,3.14),gold)

biology = [
    (.25, "P  Sandplankton", "dynamic from M3", "#edf3f6"),
    (3.48, "T  Sandtrout", "all models", "#e7f5f0"),
    (6.71, "I  Dormancy", "explicit in M3", "#edf3f6"),
    (9.94, "A  Sandworms", "post-dormancy", "#e7f5f0"),
]
for x, title, detail, fill in biology:
    node(x, .53, 2, .88, title, detail, fill)
for x in (.25, 3.48, 6.71):
    arrow((x+2.03,.97),(x+3.18,.97))
ax.plot([5.38, 6.31], [1.42, 1.83], color=gold, lw=1.5)
arrow((6.31,1.83),(7.53,2.73),gold,radius=0.13)
ax.text(6.22,1.65,"T sequesters water\nM2–M3",color=gold,fontsize=8.6,ha="center",va="center",
        bbox={"facecolor":"white","edgecolor":"none","pad":1.25})
arrow((9.38,2.74),(10.94,1.43),gold,radius=-.1)
ax.text(10.88,1.98,"Water-related\nmortality",color=gold,fontsize=8.6,ha="center",va="center",
        bbox={"facecolor":"white","edgecolor":"none","pad":1.25})
ax.plot([10.94, 10.94, 1.25],[.53,.20,.20], color=muted, ls=(0,(4,3)), lw=1.2)
arrow((1.25,.2),(1.25,.52),muted,dotted=True)
ax.text(6.1,.2,"Effective P recruitment bA (model assumption)",fontsize=8.8,color=muted,ha="center",va="center",
        bbox={"facecolor":"white","edgecolor":"none","pad":2})
fig.savefig((Path(__file__).resolve().parents[1] / "figures" / "system_scope.png"), dpi=230)
