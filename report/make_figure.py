"""Figure for report.typ. Numbers are the snakemake benchmarks pasted on 2026-12-16."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREY = "#2b6cb0", "#dd8a2e", "#c9ced6"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

samples = ["rep2", "rep3", "rep4"]
smap = [257.6, 308.5, 296.2]
quant = [628.1, 362.2, 450.1]
onestep = [375.7, 377.6, 326.0]

fig, (a, b) = plt.subplots(1, 2, figsize=(8.2, 2.6), gridspec_kw={"width_ratios": [1, 1.25]})

x = range(3); w = 0.38
a.bar([i - w / 2 for i in x], [m / 60 for m in smap], w, color=BLUE, label="spearfish map")
a.bar([i - w / 2 for i in x], [q / 60 for q in quant], w, bottom=[m / 60 for m in smap],
      color="#8fb4dd", label="oarfish (RAD)")
a.bar([i + w / 2 for i in x], [o / 60 for o in onestep], w, color=ORANGE, label="one-step")
a.set_xticks(list(x), samples); a.set_ylabel("wall time (min)")
a.set_title("Transcriptome routes, GENCODE v49", loc="left", fontsize=9)
a.set_ylim(0, 19)
a.legend(frameon=False, fontsize=8, loc="upper right")

rules = ["spearfish_index", "spearfish_map", "oarfish_quant", "oarfish_onestep",
         "genome_index", "map_spliced (1M)", "oarfish_genome (1M)"]
peak = [5.1, 2.9, 13.2, 15.8, 9.5, 10.2, 4.5]
req = [16, 24, 16, 24, 64, 64, 32]
y = list(range(len(rules)))[::-1]
b.barh(y, peak, color=BLUE, height=0.6)
for yi,p in zip(y,peak): b.text(p+0.3, yi, f"{p:g}", va="center", fontsize=8)
b.set_xlim(0, 19)
b.set_yticks(y, rules); b.set_xlabel("memory (GB)")
b.set_title("Peak memory by rule", loc="left", fontsize=9)

fig.tight_layout()
fig.savefig("figure.pdf")
fig.savefig("figure.png", dpi=200)
