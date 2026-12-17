# 04b_figure3_network.py - Figure 3: integrated network drawn in code (networkx layout + matplotlib); same data as the Gephi tables.
import os, numpy as np, pandas as pd, networkx as nx, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path
ROOT = Path(os.environ.get("KC_ROOT", ".")).resolve(); R3 = ROOT / "results/03_network"; FIG = ROOT / "figures"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "Tinos", "DejaVu Serif"], "pdf.fonttype": 42})
C_GEN, C_TRA = "#CC79A7", "#009E73"
nodes = pd.read_csv(R3 / "network_nodes_0.40.csv"); nodes = nodes[nodes.connected].set_index("symbol")
ed = pd.read_csv(R3 / "string_edges_no_text_mining_0.40.csv"); ed = ed[ed.score_no_text_mining >= 0.40]
G = nx.Graph(); G.add_nodes_from(nodes.index)
G.add_weighted_edges_from(ed[["source", "target", "score_no_text_mining"]].itertuples(index=False))
G.remove_nodes_from([n for n in list(G) if n not in nodes.index or G.degree(n) == 0])
# module-aware layout: modules are packed as clusters (module graph + overlap removal); genes are placed inside their module by a spring layout
mods = nodes.module.to_dict(); mnames = sorted(set(mods.values()), key=lambda m: -(nodes.module == m).sum()); nm = {m: (nodes.module == m).sum() for m in mnames}
MG = nx.Graph(); MG.add_nodes_from(mnames)
for a_, b_, w in G.edges(data="weight"):
    ma, mb = mods[a_], mods[b_]
    if ma != mb: MG.add_edge(ma, mb, weight=MG.get_edge_data(ma, mb, {"weight": 0})["weight"] + 1)
mp = nx.spring_layout(MG, weight="weight", k=1.2, iterations=500, seed=3); rad = {m: 0.05 * np.sqrt(nm[m]) + 0.02 for m in mnames}
cen = {m: np.array(mp[m]) * 1.6 for m in mnames}
for _ in range(800):
    for m1 in mnames:
        for m2 in mnames:
            if m1 >= m2: continue
            d = cen[m1] - cen[m2]; dist = np.linalg.norm(d) + 1e-9; need = rad[m1] + rad[m2] + 0.02
            if dist < need: push = (need - dist) / 2 * d / dist; cen[m1] += push; cen[m2] -= push
pos = {}
for m in mnames:
    sub = G.subgraph([n for n in G if mods[n] == m])
    p = nx.spring_layout(sub, weight="weight", seed=1, k=1.0 / np.sqrt(max(len(sub), 1)), iterations=200) if len(sub) > 1 else {n: np.zeros(2) for n in sub}
    P = np.array(list(p.values())); P = P - P.mean(0); sc = rad[m] / (np.abs(P).max() + 1e-9) if len(sub) > 1 else 0
    for n, v in zip(p.keys(), P): pos[n] = cen[m] + v * sc * 0.95
allp = np.array(list(pos.values())); r = np.abs(allp - allp.mean(0)).max(); pos = {n: p - allp.mean(0) for n, p in pos.items()}; cen = {m: c - allp.mean(0) for m, c in cen.items()}
nd = nodes.loc[list(G)]; deg = nd.degree.values; sz = 1.5 + 0.22 * deg
isG = nd.layer.isin(["genomic", "both"]).values; hub = nd.hub.values
topmods = [m for m in pd.read_csv(R3 / "module_summary_0.40.csv").module.head(8)]
pal = ["#0072B2", "#E69F00", "#D55E00", "#56B4E9", "#F0E442", "#CC79A7", "#009E73", "#7B3294"]; mcol = dict(zip(topmods, pal))
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.45)); fig.subplots_adjust(left=0.005, right=0.995, top=0.93, bottom=0.2, wspace=0.02)
order = np.argsort(isG.astype(int)); X = np.array([pos[n] for n in nd.index])
lab = set(nd[nd.hub & nd.layer.isin(['genomic', 'both'])].index) | {nd[(nd.module == m) & nd.hub].degree.idxmax() for m in topmods if ((nd.module == m) & nd.hub).any()}
for ax, mode in zip(axes, ("layer", "module")):
    segs = [(pos[a], pos[b]) for a, b in G.edges()]
    from matplotlib.collections import LineCollection
    ax.add_collection(LineCollection(segs, colors="#BDBDBD", linewidths=0.1, alpha=0.35, zorder=1))
    col = [C_GEN if g else C_TRA for g in isG] if mode == "layer" else [mcol.get(m, "#CFCFCF") for m in nd.module]
    ax.scatter(X[order, 0], X[order, 1], s=sz[order], c=np.array(col, dtype=object)[order].tolist(), linewidths=0.0, zorder=2)
    ax.scatter(X[hub, 0], X[hub, 1], s=sz[hub], facecolors="none", edgecolors="black", linewidths=0.35, zorder=3)
    ax.scatter(X[isG, 0], X[isG, 1], s=sz[isG] * 1.3 + 4, facecolors="none", edgecolors=C_GEN if mode == "module" else "black", linewidths=0.5, zorder=3)
    if mode == "layer":
        for i_, n in enumerate(sorted(lab, key=lambda q: pos[q][1])):
            x, y = pos[n]; ax.annotate(n, (x, y), xytext=(4, 4 if i_ % 2 else -8), textcoords="offset points", fontsize=5.5, zorder=5, bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.75))
    else:
        for m in topmods: ax.text(*cen[m], m, fontsize=8, fontweight="bold", ha="center", va="center", zorder=6, color="black", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.55))
    ax.set_xlim(allp[:, 0].min() - allp.mean(0)[0] - 0.03, allp[:, 0].max() - allp.mean(0)[0] + 0.03); ax.set_ylim(allp[:, 1].min() - allp.mean(0)[1] - 0.03, allp[:, 1].max() - allp.mean(0)[1] + 0.03); ax.set_aspect("equal"); ax.axis("off")
axes[0].set_title("a   Layer", loc="left", fontsize=9, fontweight="bold"); axes[1].set_title("b   Module", loc="left", fontsize=9, fontweight="bold")
h1 = [Line2D([], [], marker="o", ls="", c=C_TRA, ms=4, label="Transcriptomic layer"), Line2D([], [], marker="o", ls="", c=C_GEN, ms=4, label="Genomic layer (incl. genes in both)"),
      Line2D([], [], marker="o", ls="", mfc="none", mec="black", ms=4, label="Hub (labelled: genomic hubs and the top hub of each large module)")]
fig.legend(handles=h1, loc="lower left", bbox_to_anchor=(0.02, -0.01), ncol=1, fontsize=6.8, frameon=False)
ms = pd.read_csv(R3 / "module_summary_0.40.csv").set_index("module")
h2 = [Line2D([], [], marker="o", ls="", c=mcol[m], ms=4, label=f"{m} ({int(ms.loc[m, 'n_genes'])})") for m in topmods] + [Line2D([], [], marker="o", ls="", c="#CFCFCF", ms=4, label="other modules")]
fig.legend(handles=h2, loc="lower right", bbox_to_anchor=(0.99, -0.01), ncol=3, fontsize=6.8, frameon=False, title="Module (genes); rings: genomic genes", title_fontsize=6.8)
fig.savefig(FIG / "Figure3_network.png", dpi=400); fig.savefig(FIG / "Figure3_network.pdf"); print("nodes", G.number_of_nodes(), "edges", G.number_of_edges(), "modules", len(mnames))
