"""Quantified reads (sum of num_reads in .quant files), pasted 2026-12-16."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, LIGHT, ORANGE = "#2b6cb0", "#8fb4dd", "#dd8a2e"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

samples = ["rep2", "rep3", "rep4"]
v48 = [23021256, 23839831, 21342820]
v49 = [23038672, 23856017, 21356415]

fig, (a, b) = plt.subplots(1, 2, figsize=(8.2, 2.5), gridspec_kw={"width_ratios": [1.5, 1]})
w = 0.38
x = range(3)
r1 = a.bar([i - w / 2 for i in x], [v / 1e6 for v in v48], w, color=LIGHT, label="GENCODE v48")
r2 = a.bar([i + w / 2 for i in x], [v / 1e6 for v in v49], w, color=BLUE, label="GENCODE v49")
for r, vals in ((r1, v48), (r2, v49)):
    for rect, v in zip(r, vals):
        a.text(rect.get_x() + rect.get_width() / 2, v / 1e6 + 0.3, f"{v/1e6:.2f}", ha="center", fontsize=7.5)
a.set_xticks(list(x), samples); a.set_ylabel("quantified reads (millions)")
a.set_ylim(0, 29)
a.set_title("Full samples (two-step and one-step identical)", loc="left", fontsize=9)
a.legend(frameon=False, fontsize=8, loc="upper right", ncol=2)

p = [616428 / 1e6, 625546 / 1e6]
b.bar([0, 1], p, 0.55, color=ORANGE)
for i, v in enumerate(p):
    b.text(i, v + 0.015, f"{v:.3f}", ha="center", fontsize=8)
b.axhline(1.0, color="#888", lw=0.8, ls="--")
b.text(1.45, 1.01, "1M reads in", ha="right", fontsize=8, color="#555")
b.set_xticks([0, 1], ["v48", "v49"]); b.set_ylim(0, 1.15)
b.set_ylabel("quantified reads (millions)")
b.set_title("Genome pilot, rep2", loc="left", fontsize=9)
fig.tight_layout()
fig.savefig("quant_figure.pdf")
fig.savefig("quant_figure.png", dpi=200)
