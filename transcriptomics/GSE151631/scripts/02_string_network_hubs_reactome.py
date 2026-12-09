# 02_string_hubs_reactome.py
# Step 2: combine the selected transcriptomic genes (script 01; in the ARVO folder: the top-100 list) with the genomic gene list
# (GWAS Catalog p < 5e-8 + ClinVar >= 2 submitters), build a STRING network, find hubs, and test Reactome pathways.
#
# Pre-specified settings (fixed before looking at results)
#   STRING 12.0, human (9606), combined score >= 0.700 (high confidence), text mining EXCLUDED: the combined score is
#   recomputed from the other six channels with STRING's own combination formula and the 0.700 cut is applied to that.
#   Hubs: top 10 % of connected nodes by degree (ties at the cut included). Betweenness is reported but not used to select.
#   Pathways: Reactome gene sets, over-representation analysis (hypergeometric, one-sided), custom background = all genes
#   tested in DESeq2 that Reactome annotates, term size 10-500 genes inside that background, >= 2 query genes in the term,
#   Benjamini-Hochberg FDR across all terms in the size range.
# Needs the sci-bio-pathways plugin kernel (STRING + Reactome calls). Run from the folder that holds ARVO_conference/.
import os, glob, re, gzip, math
import numpy as np, pandas as pd
from scipy.stats import hypergeom

OUT   = os.environ.get("KC_OUT", "ARVO_conference/results")
XLSX  = os.environ.get("KC_GENOMIC", "/mnt/user-data/uploads/5eaf0a8b-Merged_GWAS_ClinVar_Genes.xlsx")   # GWAS p<5e-8 + ClinVar >=2 submitters
GFF   = os.environ.get("KC_GFF", "/home/claude/kc/data/GSE77938_annotations.gff3.gz")
SCORE = int(os.environ.get("KC_SCORE", 700))   # primary analysis 700; 400 used only as a sensitivity run
os.makedirs(OUT, exist_ok=True)

# load the plugin's calls (folder is looked up, not written out)
_home = os.environ.get("HOME", "/root")
_roots = [os.environ.get("CS_PLUGINS") or "", (os.environ.get("CS_WORKDIR", "").rpartition("/claude-science-work/")[0] + "/.claude/plugins/synced/*"),
          _home + "/.claude/plugins/synced/*", "/root/.claude/plugins/synced/*"]
_k = [f for r in _roots if r for f in glob.glob(r + "/sci-bio-pathways/skills/sci-bio-pathways/kernel.py")]
assert _k, "sci-bio-pathways kernel not found"
SKILL_DIR = os.path.dirname(_k[0])
exec(open(_k[0]).read())

# ---------------------------------------------------------------- gene sets
TOPFILE = os.environ.get("KC_TOPFILE", f"{OUT}/top100_protein_coding_genes.csv")   # needs a column "gene"
top = pd.read_csv(TOPFILE)
mg  = pd.ExcelFile(XLSX).parse("Merged Genes")
bio = {}
with gzip.open(GFF, "rt") as f:                       # symbol -> Ensembl biotype (only used to flag non-coding entities)
    for line in f:
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "gene": continue
        n = re.search(r"Name=([^;]+)", p[8]); b = re.search(r"Biotype=([^;]+)", p[8])
        if n and b and (n.group(1) not in bio or b.group(1) == "protein_coding"): bio[n.group(1)] = b.group(1)
mg["biotype"] = mg["Gene Entity"].map(bio)
print("genomic list:", len(mg), "entities;", mg.Source.value_counts().to_dict(), "| ClinVar genes:", mg[mg.Source != "GWAS"]["Gene Entity"].tolist())

query = list(dict.fromkeys(list(top.gene) + list(mg["Gene Entity"])))
m = map_string_ids(query)
print("STRING release:", m["string_version"]["string_version"], "| mapped", len(m["mapped"]), "| unmapped", len(m["unmapped"]))
mapd = {x["query"]: x for x in m["mapped"]}

rows = []
for g in top.gene:
    ok = g in mapd
    rows.append(dict(symbol=g, layer="transcriptomic", biotype="protein_coding", string_name=mapd[g]["preferred_name"] if ok else None,
                     kept=ok, reason="" if ok else "not recognised by STRING"))
for _, r in mg.iterrows():
    g, bt = r["Gene Entity"], r["biotype"]
    if g in mapd:
        exact = mapd[g]["preferred_name"] == g
        keep = (bt == "protein_coding") or (pd.isna(bt) and exact)
        reason = "" if keep else ("annotated as " + str(bt) if pd.notna(bt) else "no protein-coding annotation and STRING match is only by alias")
    else:
        keep, reason = False, ("annotated as " + str(bt) if pd.notna(bt) else "not recognised by STRING")
    rows.append(dict(symbol=g, layer="genomic", biotype=bt, string_name=mapd[g]["preferred_name"] if g in mapd else None, kept=keep, reason=reason))
sel = pd.DataFrame(rows)
sel.to_csv(f"{OUT}/network_input_genes.csv", index=False)
keep_syms = sel[sel.kept].symbol.tolist()
print("kept for STRING:", sel[sel.kept].layer.value_counts().to_dict(), "| dropped genomic entities:", int(((sel.layer == "genomic") & ~sel.kept).sum()))
print("  dropped transcriptomic:", sel[(sel.layer == "transcriptomic") & ~sel.kept].symbol.tolist())

# ---------------------------------------------------------------- STRING network, text mining excluded
net = get_string_network(keep_syms, required_score=SCORE)
print("STRING network release:", net["string_version"]["string_version"], "| nodes", net["summary"]["n_nodes"], f"| edges (all channels, >={SCORE/1000}):", net["summary"]["n_edges"],
      "| added:", net["added"], "| unmapped:", net["unmapped"])
P = 0.041
CH_ALL = ["nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore"]
def combine(ev, use):
    prod = 1.0
    for k in use:
        prod *= 1 - max(0.0, (ev.get(k, 0.0) - P) / (1 - P))
    c = 1 - prod
    return c + P * (1 - c)
chk = np.array([abs(combine(e["evidence"], CH_ALL) - e["score"]) for e in net["edges"]])
print(f"check of the combination formula against STRING's returned score (all channels): median |diff| {np.median(chk):.4f}, max {chk.max():.4f}")
assert np.median(chk) < 0.01, "recomputed combined score does not reproduce STRING's"
node_q = {n["name"]: n["query"] for n in net["nodes"]}
E = []
for e in net["edges"]:
    s_no = combine(e["evidence"], [c for c in CH_ALL if c != "tscore"])
    E.append(dict(a=e["a"], b=e["b"], score_all=e["score"], score_no_text=round(s_no, 3), **{c: e["evidence"].get(c, 0.0) for c in CH_ALL}))
E = pd.DataFrame(E)
E_keep = E[E.score_no_text >= SCORE / 1000].copy()
print("edges kept after removing text mining:", len(E_keep), "of", len(E))
layer = sel.set_index("symbol").layer.to_dict()
nodes = pd.DataFrame([dict(symbol=n["query"], string_name=n["name"]) for n in net["nodes"]])
nodes["layer"] = nodes.symbol.map(layer)
deg = pd.concat([E_keep.a, E_keep.b]).value_counts()
nodes["degree"] = nodes.string_name.map(deg).fillna(0).astype(int)
lay_by_name = nodes.set_index("string_name").layer.to_dict()
E_keep["layer_a"] = E_keep.a.map(lay_by_name); E_keep["layer_b"] = E_keep.b.map(lay_by_name)
E_keep["edge_type"] = np.where(E_keep.layer_a == E_keep.layer_b, E_keep.layer_a + "-" + E_keep.layer_b, "transcriptomic-genomic")
print("edge types:", E_keep.edge_type.value_counts().to_dict())

conn = nodes[nodes.degree > 0].sort_values("degree", ascending=False)
n_hub = math.ceil(0.10 * len(conn)); cut = conn.degree.iloc[n_hub - 1]
nodes["hub"] = nodes.degree >= cut
try:
    import networkx as nx
    G = nx.Graph(); G.add_edges_from(zip(E_keep.a, E_keep.b))
    bc = nx.betweenness_centrality(G); nodes["betweenness"] = nodes.string_name.map(bc).fillna(0).round(4)
    comps = sorted(nx.connected_components(G), key=len, reverse=True); print("connected components (size):", [len(c) for c in comps][:6])
except ImportError:
    nodes["betweenness"] = np.nan
print(f"connected nodes {len(conn)} of {len(nodes)}; isolated {int((nodes.degree == 0).sum())}; hub rule: top 10 % = {n_hub} nodes, degree >= {cut} -> {int(nodes.hub.sum())} hubs")
nodes.sort_values("degree", ascending=False).to_csv(f"{OUT}/string_nodes_degree_hubs.csv", index=False)
E_keep.to_csv(f"{OUT}/string_edges_no_text_mining.csv", index=False)

# ---------------------------------------------------------------- Reactome ORA with a custom background
bg = list(dict.fromkeys([l.strip() for l in open(f"{OUT}/tested_genes_background.txt") if l.strip()]))
pw = map_reactome_pathways(bg)
print("Reactome release:", pw["reactome_version"], "| background genes tested:", len(bg), "| annotated in Reactome:", sum(v["found"] for v in pw["genes"].values()))
U = {g: {p["stId"] for p in v["pathways"]} for g, v in pw["genes"].items() if v["found"]}
names = {p["stId"]: p["name"] for v in pw["genes"].values() for p in v["pathways"]}
term_genes = {}
for g, s in U.items():
    for t in s: term_genes.setdefault(t, set()).add(g)
terms = {t: gs for t, gs in term_genes.items() if 10 <= len(gs) <= 500}
N = len(U); print("universe N =", N, "| terms with 10-500 genes:", len(terms))

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); r = np.empty(n)
    q = p[o] * n / (np.arange(n) + 1); q = np.minimum.accumulate(q[::-1])[::-1]; r[o] = np.minimum(q, 1); return r
def ora(qgenes, tag):
    Q = {g for g in qgenes if g in U}
    rows = []
    for t, gs in terms.items():
        k = len(Q & gs)
        p = hypergeom.sf(k - 1, N, len(gs), len(Q)) if k >= 2 else 1.0
        rows.append(dict(stId=t, pathway=names[t], term_size=len(gs), n_query_in_term=k, p=p, genes=";".join(sorted(Q & gs))))
    d = pd.DataFrame(rows); d["fdr"] = bh(d.p); d = d.sort_values(["p", "term_size"])
    d.to_csv(f"{OUT}/reactome_ora_{tag}.csv", index=False)
    print(f"[{tag}] query genes {len(qgenes)} -> in background universe {len(Q)}; terms FDR<0.05: {int((d.fdr < 0.05).sum())}")
    return d, Q
sym = nodes.set_index("symbol")
sets = {"hubs": nodes[nodes.hub].symbol.tolist(),
        "network_connected": conn.symbol.tolist(),
        "transcriptomic_top100": top.gene.tolist(),
        "genomic_protein_coding": sel[(sel.layer == "genomic") & sel.kept].symbol.tolist()}
res = {k: ora(v, k) for k, v in sets.items()}
for k, (d, Q) in res.items():
    print(f"\n== {k} (top 8 by p) ==")
    print(d.head(8)[["pathway", "term_size", "n_query_in_term", "p", "fdr"]].to_string(index=False, float_format=lambda x: f"{x:.2e}"))

# ---------------------------------------------------------------- hubs: pathways each hub belongs to
H = nodes[nodes.hub].sort_values("degree", ascending=False).copy()
nb = {}
for _, e in E_keep.iterrows(): nb.setdefault(e.a, []).append(e.b); nb.setdefault(e.b, []).append(e.a)
def sig_paths(g):
    out = []
    for tag in ("hubs", "network_connected"):
        d = res[tag][0]; s = d[(d.fdr < 0.05) & d.genes.str.contains(rf"(?:^|;){re.escape(g)}(?:;|$)")]
        if len(s): return tag, "; ".join(s.sort_values("p").pathway.head(4))
    return "none", ""
H["pathway_source"], H["significant_pathways"] = zip(*[sig_paths(g) for g in H.symbol])
H["n_partners"] = H.string_name.map(lambda x: len(nb.get(x, [])))
H["top_partners"] = H.string_name.map(lambda x: ", ".join(sorted(nb.get(x, []))[:8]))
H.to_csv(f"{OUT}/hub_genes_pathways.csv", index=False)
print("\nHUBS:\n", H[["symbol", "layer", "degree", "betweenness", "pathway_source", "significant_pathways"]].to_string(index=False))
meta = dict(string_release=net["string_version"]["string_version"], string_score_cutoff=SCORE / 1000, text_mining="excluded (combined score recomputed from 6 channels)",
            reactome_release=pw["reactome_version"], string_retrieved_at=net["provenance"]["retrieved_at"], n_input=len(keep_syms), n_nodes=len(nodes),
            n_connected=len(conn), n_edges=len(E_keep), n_hubs=int(nodes.hub.sum()), hub_rule=f"top 10% of connected nodes by degree (degree >= {cut})",
            background_universe=N, term_size="10-500", min_overlap=2)
pd.Series(meta).to_csv(f"{OUT}/analysis_settings.csv", header=["value"])
print(meta)
