"""Sensitivity check: haldanes with 15 vs 16 generations per year.
Same calculation as 1.Run_haldane_analysis.R (breeding season 1 May - 31 Dec,
pooled SD, consecutive samples within each site). Writes haldane_15_vs_16.png/.pdf
and haldanes_15_vs_16.txt."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = pd.read_csv("Mean_CT_SD_CT_haldane.txt", sep=r"\s+")
d["Date"] = pd.to_datetime(d.Date, format="%m/%d/%y")
d["yr"] = d.Date.dt.year
first = d.yr.min()
start = pd.to_datetime(d.yr.astype(str) + "-05-01")
end = pd.to_datetime(d.yr.astype(str) + "-12-31")
bdw = (d.Date - start).dt.days.astype(float)
bdw[d.Date < start] = 0
bdw[d.Date > end] = 245
d["bday"] = (d.yr - first) * 245 + bdw
d = d.sort_values(["Locality", "Date"])

out = []
for gpy in (15, 16):
    for loc, g in d.groupby("Locality"):
        g = g.reset_index(drop=True)
        for i in range(1, len(g)):
            a, b = g.loc[i - 1], g.loc[i]
            gens = (b.bday - a.bday) * gpy / 245
            sdp = np.sqrt(((b.N - 1) * b.SD_CTmin**2 + (a.N - 1) * a.SD_CTmin**2) / (b.N + a.N - 2))
            h = (b.Mean_CTmin - a.Mean_CTmin) / (sdp * gens)
            out.append(dict(gpy=gpy, loc=loc, pair=f"{a.Sequenced_pool}-{b.Sequenced_pool}",
                            type="Within growing season" if a.yr == b.yr else "Across growing seasons",
                            gens=gens, h=abs(h)))
o = pd.DataFrame(out)
print(o.groupby(["gpy", "type"]).h.agg(["mean", "median", "count"]).round(3))
o.to_csv("haldanes_15_vs_16.txt", sep="\t", index=False)

cols = {"Across growing seasons": "#257de0", "Within growing season": "#f47230"}
order = ["Across growing seasons", "Within growing season"]
fig, axes = plt.subplots(1, 2, figsize=(7.5, 4), sharey=True)
rng = np.random.default_rng(1)
for ax, gpy in zip(axes, (15, 16)):
    sub = o[o.gpy == gpy]
    data = [sub[sub.type == t].h.values for t in order]
    bp = ax.boxplot(data, widths=0.35, showfliers=False, patch_artist=True,
                    medianprops=dict(color="#333333", linewidth=1.5),
                    whiskerprops=dict(color="#666666"), capprops=dict(color="#666666"),
                    boxprops=dict(edgecolor="#666666"))
    for patch, t in zip(bp["boxes"], order):
        patch.set_facecolor(cols[t]); patch.set_alpha(0.35)
    for i, (t, v) in enumerate(zip(order, data), start=1):
        x = i + rng.uniform(-0.1, 0.1, len(v))
        ax.scatter(x, v, s=40, color=cols[t], edgecolor="white", linewidth=1.5, zorder=3)
        ax.text(i + 0.25, np.mean(v), f"mean {np.mean(v):.3f}", va="center", fontsize=8, color="#333333")
    ax.set_xticks([1, 2]); ax.set_xticklabels(["Across\ngrowing seasons", "Within\ngrowing season"], fontsize=9)
    ax.set_title(f"{gpy} generations / year", fontsize=11)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.spines["left"].set_color("#999999"); ax.spines["bottom"].set_color("#999999")
    ax.tick_params(colors="#555555")
axes[0].set_ylabel("|haldane|  (SD per generation)")
fig.suptitle("Rate of CTmin change: 15 vs 16 generations per year", fontsize=11)
fig.tight_layout()
fig.savefig("haldane_15_vs_16.png", dpi=200)
fig.savefig("haldane_15_vs_16.pdf")
