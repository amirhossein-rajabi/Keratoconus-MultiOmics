# 04_figures_and_tables.py
# Step 4 - main figures (1, 2, 4), main tables (1-3) and the supplementary workbook. All text in Times New Roman (Liberation Serif if Times New Roman is not installed).
# Figure 3 (the network) is drawn in Gephi/Cytoscape from results/03_network/*.graphml|gexf|csv.
# Every number printed in a figure is read from the result files, none is typed in.
import os, glob, pathlib, textwrap
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D

ROOT = Path(os.environ.get("KC_ROOT", ".")).resolve()
R1, R2, R3, R4 = (ROOT / f"results/{d}" for d in ("01_inputs", "02_deseq2", "03_network", "04_enrichment"))
FIG, TAB = ROOT / "figures", ROOT / "tables"
FIG.mkdir(exist_ok=True); TAB.mkdir(exist_ok=True)

# ---- figure style -------------------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42,
                     "axes.spines.left": True, "axes.spines.bottom": True, "xtick.direction": "out", "ytick.direction": "out"})
def panel_letter(ax, letter, dx=-0.18, dy=1.02, **k): ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
render_check = None
plt.rcParams["axes.titlelocation"] = "left"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "Tinos", "DejaVu Serif"], "mathtext.fontset": "stix", "pdf.fonttype": 42})

C_KC, C_CTRL = "#0072B2", "#E69F00"                      # keratoconus / control donors
C_GEN, C_TRA, C_NEU = "#CC79A7", "#009E73", "#4D4D4D"    # genomic layer / transcriptomic layer / neutral
MM = 1 / 25.4

# ---- inputs -------------------------------------------------------------------------------------------------
deA = pd.read_csv(R2 / "DESeq2_GSE151631_all_tested_genes.csv"); deB = pd.read_csv(R2 / "DESeq2_GSE77938_all_tested_genes.csv")
tg = pd.read_csv(R2 / "transcriptomic_layer_GSE151631.csv"); T = pd.read_csv(R2 / "genes_tested_GSE151631_with_B.csv")
pcaA, pcaB = pd.read_csv(R2 / "pca_coordinates_GSE151631.csv"), pd.read_csv(R2 / "pca_coordinates_GSE77938.csv")
pcsA, pcsB = (pd.read_csv(R2 / f"pca_summary_{d}.csv").set_index("PC") for d in ("GSE151631", "GSE77938"))
qcA, qcB = pd.read_csv(R2 / "qc_samples_GSE151631.csv"), pd.read_csv(R2 / "qc_samples_GSE77938.csv")
coh = pd.read_csv(R2 / "cohort_statistics_GSE151631.csv").set_index("statistic").value
anc = pd.read_csv(R2 / "ancestry_by_group_GSE151631.csv", index_col=0); grid = pd.read_csv(R2 / "layer_cutoff_grid_GSE151631.csv")
rob = pd.read_csv(R2 / "layer_robustness_GSE151631.csv"); robflags = pd.read_csv(R2 / "layer_gene_robustness_flags.csv"); looL = pd.read_csv(R2 / "layer_leave_one_out_GSE151631.csv")
smpB = pd.read_csv(R2 / "sample_table_GSE77938.csv"); cor3 = pd.read_csv(R2 / "cross_dataset_log2FC_spearman.csv", index_col=0)
CUT = 1.0
gs = pd.read_csv(R1 / "genomic_layer_summary.csv", index_col=0).iloc[:, 0]; ge = pd.read_csv(R1 / "genomic_layer_entities.csv")
gx = pd.read_csv(R3 / "genomic_genes_expression.csv"); nsum = pd.read_csv(R3 / "network_summary.csv"); n04, n07 = nsum.iloc[0], nsum.iloc[1]
nodes = pd.read_csv(R3 / "network_nodes_0.40.csv"); hubs = pd.read_csv(R3 / "hub_genes_0.40.csv"); mods = pd.read_csv(R3 / "module_summary_0.40.csv")
VAL = pd.read_csv(R3 / "validation_in_GSE77938.csv", index_col=0)
settings = pd.read_csv(R4 / "analysis_settings.csv", index_col=0).iloc[:, 0]; SIG = pd.read_csv(R4 / "enrichment_significant_all_queries.csv")
n_t = len(tg); n_down, n_up = int((tg.direction == "down").sum()), int((tg.direction == "up").sum())
print(f"transcriptomic layer {n_t} genes ({n_down} down, {n_up} up) | cutoff {CUT}")

def save(fig, name, final_w_in):
    for ext in ("png", "pdf"): fig.savefig(FIG / f"{name}.{ext}")
    plt.close(fig)

# ================================================================== Figure 1: workflow
fig = plt.figure(figsize=(6.9, 4.9)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
def box(x, y, w, h, title, body, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.6", fc=col, ec="#555555", lw=0.6, alpha=0.18))
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.6", fc="none", ec=col, lw=1.0))
    ax.text(x + w / 2, y + h - 2.6, title, ha="center", va="top", fontsize=8.5, fontweight="bold")
    ax.text(x + w / 2, y + h - 9.0, body, ha="center", va="top", fontsize=7.5, linespacing=1.35)
def arrow(x0, y0, x1, y1): ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.8, color="#555555", shrinkA=0, shrinkB=0))
nonpc = int(gs.n_noncoding_or_other)
box(1, 78, 47, 21, "Genomic layer", f"GWAS Catalog (P < 5×10$^{{-8}}$): {int(gs.n_associations)} associations,\n{int(gs.n_studies)} studies, {int(gs.n_loci)} loci; ClinVar (pathogenic or likely\npathogenic, ≥ 1 star): RET and WNT1", C_GEN)
box(52, 78, 47, 21, "Transcriptomic layer (discovery)", f"GSE151631: {int(coh.n_KC)} keratoconus, {int(coh.n_ctrl)} control corneas\nDESeq2 adjusted for sex and age;\nFDR < 0.05 and |log2FC| > {CUT:.0f}", C_TRA)
box(1, 50, 47, 23, f"{int(gs.n_entities)} gene entities → {int(gs.n_protein_coding)} protein-coding", f"Protein-coding genes enter the network;\n{nonpc} non-coding RNAs, pseudogenes and\nunmatched entries are listed in the supplement", C_GEN)
box(52, 50, 47, 23, f"{n_t:,} layer genes", f"{n_up:,} higher and {n_down:,} lower in keratoconus", C_TRA)
box(1, 24, 98, 21, "Integrated network", f"STRING v{settings.string_release}, combined score ≥ {float(settings.score_primary):.2f}, text mining excluded; {int(n04.recognised_by_string):,} genes recognised\n{int(n04.edges_without_text_mining):,} edges · {int(n04.connected_nodes):,} connected genes · {int(n04.n_modules)} Louvain modules ({int(n04.modules_ge4)} with ≥ 4 genes)\n{int(n04.n_hubs)} hubs: top 10 % in degree, closeness and betweenness", C_NEU)
box(1, 1, 47, 18, "Pathway enrichment", "Reactome and GO Biological Process:\neach layer, core network, hubs, modules", C_NEU)
box(52, 1, 47, 18, "Validation (GSE77938)", f"Direction of change of hubs and layer genes\nin {int((smpB.group == 'KC').sum())} keratoconus and {int((smpB.group == 'CTRL').sum())} non-keratoconus corneas", C_NEU)
for x in (24.5, 75.5): arrow(x, 78, x, 73.4)
arrow(24.5, 50, 24.5, 45.4); arrow(75.5, 50, 75.5, 45.4); arrow(24.5, 24, 24.5, 19.4); arrow(75.5, 24, 75.5, 19.4)
save(fig, "Figure1_workflow", 183 * MM)

# ================================================================== Figure 2: transcriptomes and their overlap
fig = plt.figure(figsize=(6.9, 7.0))
gs_ = fig.add_gridspec(2, 2, left=0.085, right=0.975, bottom=0.06, top=0.96, wspace=0.3, hspace=0.5, width_ratios=[1, 1.05])
axa, axb, axc, axd = (fig.add_subplot(gs_[i, j]) for i in range(2) for j in range(2))
mk = {"African American": "o", "European American": "s", "Middle Eastern": "^", "Unknown": "X"}
for (g, a), d in pcaA.groupby(["group", "ancestry"]):
    axa.scatter(d.PC1, d.PC2, s=24, marker=mk[a], c=C_KC if g == "KC" else C_CTRL, ec="white", lw=0.5, zorder=3)
fl = pcaA[pcaA["sample"].isin(qcA[qcA.flag_far | qcA.flag_low_library]["sample"])]
axa.scatter(fl.PC1, fl.PC2, s=90, facecolors="none", edgecolors="black", lw=0.8, zorder=4)
axa.set_xticks([]); axa.set_yticks([]); axa.margins(0.12)
axa.set_xlabel(f"PC1 ({pcsA.loc['PC1', 'variance_explained'] * 100:.0f}% of variance) →"); axa.set_ylabel(f"PC2 ({pcsA.loc['PC2', 'variance_explained'] * 100:.0f}%) →"); axa.set_title("GSE151631", fontsize=8.5)
h = [Line2D([], [], marker="o", ls="", c=C_KC, label="Keratoconus"), Line2D([], [], marker="o", ls="", c=C_CTRL, label="Control"),
     Line2D([], [], marker="o", ls="", mfc="none", mec="black", ms=7, label="QC-flagged (kept)")] + [Line2D([], [], marker=m_, ls="", c="#7F7F7F", label="Not recorded" if a_ == "Unknown" else a_) for a_, m_ in mk.items()]
axa.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=3, handletextpad=0.2, columnspacing=0.8, fontsize=7)
mkb = {"discovery": "o", "replication": "s"}
for (g, b), d in pcaB.groupby(["group", "batch"]): axb.scatter(d.PC1, d.PC2, s=24, marker=mkb[b], c=C_KC if g == "KC" else C_CTRL, ec="white", lw=0.5, zorder=3)
flb = pcaB[pcaB["sample"].isin(qcB[qcB.flag_far | qcB.flag_low_library]["sample"])]
axb.scatter(flb.PC1, flb.PC2, s=90, facecolors="none", edgecolors="black", lw=0.8, zorder=4)
axb.set_xticks([]); axb.set_yticks([]); axb.margins(0.12)
axb.set_xlabel(f"PC1 ({pcsB.loc['PC1', 'variance_explained'] * 100:.0f}% of variance) →"); axb.set_ylabel(f"PC2 ({pcsB.loc['PC2', 'variance_explained'] * 100:.0f}%) →"); axb.set_title("GSE77938", fontsize=8.5)
hb_ = [Line2D([], [], marker="o", ls="", c=C_KC, label="Keratoconus"), Line2D([], [], marker="o", ls="", c=C_CTRL, label="Non-keratoconus"),
       Line2D([], [], marker="o", ls="", c="#7F7F7F", label="Discovery batch"), Line2D([], [], marker="s", ls="", c="#7F7F7F", label="Replication batch"),
       Line2D([], [], marker="o", ls="", mfc="none", mec="black", ms=7, label="QC-flagged (kept)")]
axb.legend(handles=hb_, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, handletextpad=0.2, columnspacing=0.8, fontsize=7)
# validation scatter: log2FC in the discovery and the validation dataset
inL = T.hgnc_symbol.isin(tg.hgnc_symbol); hubset = set(hubs.symbol); isH = T.hgnc_symbol.isin(hubset) & inL; tt = T[T.log2FC_B.notna()]
axc.scatter(tt.log2FC_A[~tt.hgnc_symbol.isin(tg.hgnc_symbol)], tt.log2FC_B[~tt.hgnc_symbol.isin(tg.hgnc_symbol)], s=1.5, c="#CFCFCF", lw=0, rasterized=True)
axc.scatter(tt.log2FC_A[tt.hgnc_symbol.isin(tg.hgnc_symbol)], tt.log2FC_B[tt.hgnc_symbol.isin(tg.hgnc_symbol)], s=3, c=C_TRA, lw=0, alpha=0.7, rasterized=True)
th = tt[tt.hgnc_symbol.isin(hubset) & tt.hgnc_symbol.isin(tg.hgnc_symbol)]
axc.scatter(th.log2FC_A, th.log2FC_B, s=12, facecolors="none", edgecolors="black", lw=0.6, zorder=4)
for v in (-CUT, CUT): axc.axvline(v, color="#555555", lw=0.5, ls=(0, (3, 2)))
axc.axhline(0, color="#BBBBBB", lw=0.4); axc.axvline(0, color="#BBBBBB", lw=0.4)
lx = float(np.ceil(np.percentile(tt.log2FC_A.abs(), 99.9))); ly = float(np.ceil(np.percentile(tt.log2FC_B.abs(), 99.9))); axc.set_xlim(-lx, lx); axc.set_ylim(-ly, ly)
axc.set_xlabel("log2 fold change, GSE151631 (discovery)"); axc.set_ylabel("log2 fold change, GSE77938 (validation)"); axc.set_title("Layer genes in GSE77938", fontsize=8.5)
hc = [Line2D([], [], marker="o", ls="", c=C_TRA, ms=3.5, label=f"Transcriptomic layer ({n_t:,})"), Line2D([], [], marker="o", ls="", mfc="none", mec="black", ms=4, label=f"Hubs of the layer ({len(th)} tested)"),
      Line2D([], [], marker="o", ls="", c="#BDBDBD", ms=3, label="Other tested genes")]
axc.legend(handles=hc, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1, handletextpad=0.2, fontsize=7)
# validation bars
vr = [("Hubs of the transcriptomic layer", "transcriptomic hubs"), ("Top 10 % by degree only", "hubs, top 10% in degree only"), ("All layer genes", "all transcriptomic-layer genes"),
      ("Other genes tested in GSE151631", "other genes tested in GSE151631 (not in the layer)")]
yy = np.arange(len(vr))[::-1]; vals = [VAL.loc[k, "pct_same_direction"] for _, k in vr]
axd.barh(yy, vals, color=[C_TRA, C_TRA, C_TRA, "#9E9E9E"], height=0.6); axd.axvline(50, color="#555555", lw=0.6, ls=(0, (3, 2)))
axd.set_yticks(yy); axd.set_yticklabels([f"{l}\n(n = {int(VAL.loc[k, 'n_tested_in_B']):,})" for l, k in vr], fontsize=7); axd.set_xlim(0, 100)
for y_, v in zip(yy, vals): axd.text(v - 1.5, y_, f"{v:.1f} %", va="center", ha="right", fontsize=7, color="white")
axd.set_xlabel("Same direction of change in GSE77938 (%)"); axd.set_title("Validation of direction", fontsize=8.5)
for ax_, l_, dx in ((axa, "a", -0.14), (axb, "b", -0.14), (axc, "c", -0.2), (axd, "d", -0.62)): panel_letter(ax_, l_, dx=dx, dy=1.03)
save(fig, "Figure2_transcriptome", 183 * MM)

# ================================================================== Figure 4: enrichment
def top(q, lib, k):
    s = SIG[(SIG["query"] == q) & (SIG.library == lib) & SIG.representative].sort_values("fdr"); return s.head(k)
rows = [("hdr", f"Genomic layer ({len(ge[ge.protein_coding])} genes)", C_GEN)]
for lib in ("Reactome", "GO_BP"): rows += [("t", r, C_GEN) for r in top("genomic_layer", lib, 3).itertuples()]
rows += [("hdr", f"Transcriptomic layer ({n_t} genes)", C_TRA)]
for lib in ("Reactome", "GO_BP"): rows += [("t", r, C_TRA) for r in top("transcriptomic_layer", lib, 4).itertuples()]
rowsb = []
for m_ in mods.module.head(8):
    s = SIG[(SIG["query"] == f"module_{m_}") & SIG.representative].sort_values("fdr").head(2)
    mm = mods.set_index("module").loc[m_]; rowsb += [("hdr", f"Module {m_} ({int(mm.n_genes)} genes)", C_NEU)] + [("t", r, C_NEU) for r in s.itertuples()]
def dots(ax, rows, xmax, title):
    n = len(rows); ylab = []
    for i, (kind, r, col) in enumerate(rows):
        y = n - 1 - i; ylab.append((y, r if kind == "hdr" else r.term, kind, col))
        if kind == "t": ax.scatter(-np.log10(r.fdr), y, s=14 + 7 * r.query_in_term, marker="o" if r.library == "Reactome" else "s", c=col, ec="white", lw=0.5, zorder=3)
    ylab.sort(key=lambda t: t[0]); ax.set_yticks([t[0] for t in ylab]); ax.set_yticklabels([t[1] for t in ylab])
    for lbl, t in zip(ax.get_yticklabels(), ylab):
        if t[2] == "hdr": lbl.set_fontweight("bold"); lbl.set_color("black" if t[3] == C_NEU else t[3])
    ax.set_ylim(-0.8, n - 0.2); ax.set_xlim(0, xmax); ax.grid(axis="x", lw=0.3, color="#DDDDDD", zorder=0); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("−log10 FDR"); ax.set_title(title, fontsize=8.5)
nA_, nB_ = len(rows), len(rowsb)
fig = plt.figure(figsize=(6.9, 0.165 * (nA_ + nB_) + 1.5))
gsf = fig.add_gridspec(2, 1, height_ratios=[nA_, nB_], hspace=0.35, left=0.56, right=0.97, bottom=0.10, top=0.95)
axa, axb = fig.add_subplot(gsf[0]), fig.add_subplot(gsf[1])
xa = float(np.ceil(max(-np.log10(r.fdr) for k, r, c in rows if k == "t") + 0.5)); xb = float(np.ceil(max(-np.log10(r.fdr) for k, r, c in rowsb if k == "t") + 0.8))
dots(axa, rows, xa, "Enrichment of each layer"); dots(axb, rowsb, xb, "Enrichment of the network modules")
hh = [Line2D([], [], marker="o", ls="", c="#7F7F7F", ms=4, label="Reactome"), Line2D([], [], marker="s", ls="", c="#7F7F7F", ms=4, label="GO Biological Process")] + \
     [Line2D([], [], marker="o", ls="", c="#7F7F7F", ms=np.sqrt(14 + 7 * k), mec="white", label=f"{k} genes") for k in (3, 7, 12)]
fig.legend(handles=hh, loc="lower center", ncol=5, bbox_to_anchor=(0.76, 0.0), handletextpad=0.2, columnspacing=1.0, fontsize=7)
panel_letter(axa, "a", dx=-1.2, dy=1.0); panel_letter(axb, "b", dx=-1.2, dy=1.0)
save(fig, "Figure4_enrichment", 183 * MM)

# ================================================================== Tables 1-3
f = lambda x, k=1: f"{x:.{k}f}"
nKB, nCB = int((smpB.group == "KC").sum()), int((smpB.group == "CTRL").sum())
t1 = pd.DataFrame([
    ["Role", "Discovery (transcriptomic layer)", "Validation"],
    ["Tissue; platform", "Whole cornea; Illumina HiSeq 2500, stranded total RNA", "Cornea; Illumina RNA-seq, two sequencing batches (discovery, replication)"],
    ["Keratoconus / control, n", f"{int(coh.n_KC)} / {int(coh.n_ctrl)} (healthy donor corneas)", f"{nKB} / {nCB} (non-keratoconus corneas)"],
    ["Batches (KC / control)", "—", "; ".join(f"{b}: {int(((smpB.batch == b) & (smpB.group == 'KC')).sum())} / {int(((smpB.batch == b) & (smpB.group == 'CTRL')).sum())}" for b in sorted(smpB.batch.unique()))],
    ["Age, years, mean ± SD (KC; control)", f"{f(coh.age_KC_mean)} ± {f(coh.age_KC_sd)}; {f(coh.age_ctrl_mean)} ± {f(coh.age_ctrl_sd)} (Wilcoxon P = {coh.age_wilcoxon_p:.4f})", "not deposited"],
    ["Age, years, median (range) (KC; control)", f"{coh.age_KC_median:.0f} ({coh.age_KC_min:.0f}–{coh.age_KC_max:.0f}); {coh.age_ctrl_median:.0f} ({coh.age_ctrl_min:.0f}–{coh.age_ctrl_max:.0f})", "not deposited"],
    ["Sex, male / female (KC; control)", f"{int(coh.male_KC)} / {int(coh.female_KC)}; {int(coh.male_ctrl)} / {int(coh.female_ctrl)} (Fisher P = {coh.sex_fisher_p:.2f})", "not deposited"],
    ["Ancestry (KC; control)", "; ".join(f"{a}: {int(anc.loc['KC', a])}; {int(anc.loc['CTRL', a])}" for a in anc.columns) + f" (Fisher P = {coh.ancestry_fisher_p:.4f})", "not deposited"],
    ["Model", "~ sex + age (per 10 y) + group", "~ batch + group"],
    ["Genes tested (unique protein-coding symbols)", f"{int(deA.shape[0]):,} ({deA[deA.protein_coding == True].hgnc_symbol.nunique():,})", f"{int(deB.shape[0]):,} ({deB[deB.protein_coding == True].hgnc_symbol.nunique():,})"],
    ["Genes at FDR < 0.05 (protein-coding)", f"{int((deA.padj < 0.05).sum()):,} ({int(((deA.padj < 0.05) & deA.protein_coding).sum()):,})", f"{int((deB.padj < 0.05).sum()):,} ({int(((deB.padj < 0.05) & deB.protein_coding).sum()):,})"],
    ["QC-flagged samples (kept)", ", ".join(qcA[qcA.flag_far | qcA.flag_low_library]["sample"]), ", ".join(qcB[qcB.flag_far | qcB.flag_low_library]["sample"])]],
    columns=["Characteristic", "GSE151631", "GSE77938"])
t1.to_csv(TAB / "Table1_cohorts.csv", index=False)
hubs = hubs.sort_values(["degree", "betweenness"], ascending=False)
t2 = hubs[["symbol", "layer", "degree", "betweenness", "closeness", "module", "direction", "log2FC_A", "log2FC_B", "same_direction_in_B", "partners"]].copy()
rf = robflags.set_index("hgnc_symbol"); t2["robust_in_A"] = [("" if s_ not in rf.index else bool(rf.loc[s_, "control DN5487 removed"] and rf.loc[s_, "loo_fraction_confirmed"] >= 0.9)) for s_ in t2.symbol]
t2.insert(0, "rank", range(1, len(t2) + 1)); t2.to_csv(TAB / "Table2_hubs_all.csv", index=False)
t3 = mods[["module", "n_genes", "n_genomic", "n_transcriptomic", "n_edges", "hubs", "top_terms", "genes"]]; t3.to_csv(TAB / "Table3_modules_all.csv", index=False)
print(t1.to_string(index=False)); print(t2.drop(columns="partners").head(25).to_string(index=False)); print(VAL.to_string())

# ================================================================== Supplementary workbook
top10 = pd.read_csv(R3 / "top10_nodes_by_measure_0.40.csv"); enr_sum = pd.read_csv(R4 / "enrichment_summary.csv")
edges_all = pd.read_csv(R3 / "string_edges_all_channels_ge0.4.csv"); edges_all["passes_0.40_without_text_mining"] = edges_all.score_no_text_mining >= 0.40
edges_all["passes_0.70_without_text_mining"] = edges_all.score_no_text_mining >= 0.70
tgx = tg.merge(robflags.drop(columns=[c for c in robflags.columns if c == "primary (all 26 samples)"], errors="ignore"), on="hgnc_symbol", how="left")
sc1 = pd.read_csv(ROOT / "results/scenario1_c0.5/validation_GSE112155_summary.csv", index_col=0).reset_index().rename(columns={"index": "gene set"})
sheets = {
 "S1_genomic_entities": ge, "S2_gwas_associations": pd.read_csv(R1 / "gwas_associations.csv"), "S3_gwas_studies": pd.read_csv(ROOT / "data/genomic/gwas_studies.csv"),
 "S4_clinvar_selected_variants": pd.read_csv(ROOT / "data/genomic/clinvar_selected_variants.csv"), "S5_genomic_genes_in_cornea": gx,
 "S6_samples_GSE151631": pd.read_csv(ROOT / "data/geo/GSE151631_sample_metadata.csv"), "S7_samples_GSE77938": smpB, "S8_qc_GSE151631": qcA, "S9_qc_GSE77938": qcB,
 "S10_layer_cutoff_grid": grid, "S11_transcriptomic_layer": tgx, "S12_layer_robustness": rob, "S13_leave_one_out": looL,
 "S14_network_nodes_0.40": nodes, "S15_STRING_edges_scores": edges_all, "S16_top10_centrality": top10, "S17_hubs_with_validation": t2,
 "S18_validation_GSE77938": VAL.reset_index().rename(columns={"index": "gene set"}), "S19_network_summary": nsum, "S20_network_nodes_0.70": pd.read_csv(R3 / "network_nodes_0.70.csv"),
 "S21_enrichment_summary": enr_sum, "S22_enrichment_significant": SIG, "S23_analysis_settings": settings.reset_index().rename(columns={"index": "setting"}),
 "S24_genes_tested_GSE151631": T.sort_values("padj_A"), "S25_DESeq2_GSE151631": deA.sort_values("padj"), "S26_DESeq2_GSE77938": deB.sort_values("padj"),
 "S27_GSE112155_samples": pd.read_csv(R2 / "sample_table_GSE112155.csv"), "S28_log2FC_correlations": cor3.reset_index().rename(columns={"index": "dataset"}), "S29_GSE112155_trial_validation": sc1}
contents = pd.DataFrame({"sheet": list(sheets), "rows": [len(v) for v in sheets.values()]})
with pd.ExcelWriter(TAB / "Supplementary_Tables.xlsx", engine="openpyxl") as xw:
    contents.to_excel(xw, sheet_name="Contents", index=False)
    for k, v in sheets.items(): v.to_excel(xw, sheet_name=k[:31], index=False)
    from openpyxl.styles import Font
    for wsn in xw.book.sheetnames:
        ws = xw.book[wsn]; ws.freeze_panes = "A2"
        for c in ws[1]: c.font = Font(bold=True)
        for col in ws.columns: ws.column_dimensions[col[0].column_letter].width = min(48, max(10, 1 + max(len(str(c.value)) if c.value is not None else 0 for c in list(col)[:60])))
print("supplementary workbook:", len(sheets), "sheets")
