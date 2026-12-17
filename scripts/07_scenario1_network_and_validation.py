# 07_scenario1_network_and_validation.py
# Scenario 1: transcriptomic layer = genes with FDR<0.05 and the same direction in GSE151631 AND GSE77938 and |log2FC| > C_CUT in both
# (C_CUT = 0.5 = conventional 1.41-fold threshold, fixed in advance, not tuned to a gene number). Network = STRING v12.5 without text mining,
# score >= 0.40. Hubs = connected nodes in the top 10 % for degree AND closeness AND betweenness. Hubs (and all shared DEGs) are then checked
# for direction of change in the third dataset GSE112155 (validation only; no gene is selected from it).
import os, json, math, time, urllib.parse, urllib.request
from pathlib import Path
import numpy as np, pandas as pd, networkx as nx
from scipy.stats import binomtest, fisher_exact
ROOT = Path(os.environ.get("KC_ROOT", ".")).resolve(); MODE = os.environ.get("MODE", "AB"); O = ROOT / (f"results/scenario1_c{os.environ.get('C_CUT', 0.5)}" if MODE == "AB" else f"results/scenario2_A_only_c{os.environ.get('C_CUT', 1.0)}"); O.mkdir(parents=True, exist_ok=True)
C_CUT = float(os.environ.get("C_CUT", 0.5)); SCORE = 0.40; HUBF = 0.10; SEED = 20261212
D2 = ROOT / "results/02_deseq2"
def pc_table(f, sym):
    d = pd.read_csv(D2 / f); d = d[d.protein_coding.fillna(False).astype(bool)].sort_values("baseMean", ascending=False).drop_duplicates(sym); return d.set_index(sym)
if MODE == "AB":
    m = pd.read_csv(D2 / "genes_tested_in_both_datasets.csv").set_index("hgnc_symbol")
    sh = m[m.both_FDR & (np.sign(m.log2FC_A) == np.sign(m.log2FC_B)) & (m.min_abs_lfc > C_CUT)].copy()
    sh["direction"] = np.where(sh.log2FC_A > 0, "up", "down"); sh["mean_log2FC"] = (sh.log2FC_A + sh.log2FC_B) / 2
    cons = np.sign(m.log2FC_A + m.log2FC_B)
    V_FILE, V_FILE_B, V_NAME = "DESeq2_GSE112155_all_tested_genes.csv", "DESeq2_GSE112155_batch_only.csv", "GSE112155"
else:   # scenario 2: discovery = GSE151631 only (FDR<0.05, |log2FC|>C_CUT); validation = GSE77938
    m = pc_table("DESeq2_GSE151631_all_tested_genes.csv", "hgnc_symbol")
    sh = m[(m.padj < 0.05) & (m.log2FC.abs() > C_CUT)].copy(); sh["log2FC_A"] = sh.log2FC; sh["padj_A"] = sh.padj
    sh["direction"] = np.where(sh.log2FC > 0, "up", "down"); sh["mean_log2FC"] = sh.log2FC
    cons = np.sign(m.log2FC)
    V_FILE, V_FILE_B, V_NAME = "DESeq2_GSE77938_all_tested_genes.csv", "DESeq2_GSE77938_all_tested_genes.csv", "GSE77938"
ge = pd.read_csv(ROOT / "results/01_inputs/genomic_layer_entities.csv"); gsym = ge[ge.protein_coding].hgnc_symbol.tolist()
layer = {s: "transcriptomic" for s in sh.index}
for g in gsym: layer[g] = "genomic+transcriptomic" if g in layer else "genomic"
print(f"cutoff {C_CUT}: shared DEGs {len(sh)} (up {(sh.direction=='up').sum()}, down {(sh.direction=='down').sum()}); genomic {len(gsym)}; overlap {sum(v.startswith('genomic+') for v in layer.values())}; nodes {len(layer)}")
# ---------------- STRING 12.5
BASE = "https://version-12-5.string-db.org/api"
def call(method, **p):
    p.update(species=9606, caller_identity="KeratoconusMultiOmics")
    req = urllib.request.Request(f"{BASE}/tsv/{method}", data=urllib.parse.urlencode(p).encode())
    for k in range(3):
        try: return urllib.request.urlopen(req, timeout=180).read().decode()
        except Exception as e: print("retry", e); time.sleep(5)
    raise SystemExit("STRING failed")
q = sorted(layer); ids = pd.read_csv(pd.io.common.StringIO(call("get_string_ids", identifiers="\r".join(q), limit=1, echo_query=1)), sep="\t")[["queryItem", "stringId", "preferredName"]]
ids.to_csv(O / "string_identifiers.tsv", sep="\t", index=False)
raw = pd.read_csv(pd.io.common.StringIO(call("network", identifiers="\r".join(ids.stringId), required_score=400, network_type="functional", add_nodes=0)), sep="\t")
raw.to_csv(O / "string_network_raw.tsv", sep="\t", index=False)
ver = call("version").strip().split("\n")[1].split("\t")[0]; print("STRING", ver, "| mapped", ids.queryItem.nunique(), "of", len(q), "| edge rows", len(raw))
s2 = dict(zip(ids.stringId, ids.queryItem)); raw["a"] = raw.stringId_A.map(s2); raw["b"] = raw.stringId_B.map(s2)
raw["k"] = raw.apply(lambda r: tuple(sorted((r.a, r.b))), axis=1); raw = raw.drop_duplicates("k")
P = 0.041; CH = ["nscore", "fscore", "pscore", "ascore", "escore", "dscore"]
def comb(r, use):
    pr = 1.0
    for k in use: pr *= 1 - max(0.0, (r[k] - P) / (1 - P))
    c = 1 - pr; return c + P * (1 - c)
raw["score_no_text_mining"] = raw.apply(lambda r: round(comb(r, CH), 3), axis=1)
chk = (raw.apply(lambda r: comb(r, CH + ["tscore"]), axis=1) - raw.score).abs(); print(f"formula check median|diff| {chk.median():.4f} max {chk.max():.4f}")
E = raw[raw.score_no_text_mining >= SCORE].rename(columns={"score": "score_all_channels"}).copy()
E["source"], E["target"] = E.a, E.b; print(f"edges all-channel {len(raw)} -> without text mining >= {SCORE}: {len(E)}")
G = nx.Graph(); G.add_nodes_from(q)
for r in E.itertuples(): G.add_edge(r.source, r.target, weight=r.score_no_text_mining)
deg = dict(G.degree()); bc = nx.betweenness_centrality(G); cl = nx.closeness_centrality(G, wf_improved=True)
conn = [n for n in G if deg[n] > 0]; Gc = G.subgraph(conn).copy(); k10 = math.ceil(HUBF * len(conn))
def top(d):
    v = sorted((d[n] for n in conn), reverse=True)[k10 - 1]; return {n for n in conn if d[n] >= v}
tD, tB, tC = top(deg), top(bc), top(cl); hubs = tD & tB & tC
comms = sorted(nx.community.louvain_communities(Gc, weight="weight", resolution=1.0, seed=SEED), key=lambda c: (-len(c), sorted(c)[0]))
mod = {n: f"M{i+1}" for i, c in enumerate(comms) for n in c}
N = pd.DataFrame(dict(symbol=q)); N["layer"] = N.symbol.map(layer); N["degree"] = N.symbol.map(deg); N["betweenness"] = N.symbol.map(bc).round(5); N["closeness"] = N.symbol.map(cl).round(4)
N["connected"] = N.degree > 0; N["top10_degree"] = N.symbol.isin(tD); N["top10_betweenness"] = N.symbol.isin(tB); N["top10_closeness"] = N.symbol.isin(tC); N["hub"] = N.symbol.isin(hubs)
N["module"] = N.symbol.map(mod); N["direction"] = N.symbol.map(sh.direction); N["mean_log2FC"] = N.symbol.map(sh.mean_log2FC)
print(f"connected {len(conn)} of {len(q)}; components {nx.number_connected_components(Gc)} (largest {max(len(c) for c in nx.connected_components(Gc))}); modules {len(comms)} (>=4 genes: {sum(len(c)>=4 for c in comms)}); modularity {nx.community.modularity(Gc, comms, weight='weight'):.3f}")
print(f"top10% sizes: degree {len(tD)}, betweenness {len(tB)}, closeness {len(tC)}; hubs (all three) {len(hubs)}; any-one {len(tD|tB|tC)}")
# ---------------- validation in GSE112155
c3 = pc_table(V_FILE, "hgnc_symbol"); c3b = pc_table(V_FILE_B, "hgnc_symbol")
N["log2FC_C"] = N.symbol.map(c3.log2FC); N["padj_C"] = N.symbol.map(c3.padj); N["pvalue_C"] = N.symbol.map(c3.pvalue)
def conc(genes, tab=c3):
    g = [x for x in genes if x in tab.index and x in cons.index and pd.notna(tab.log2FC[x])]
    a = np.array([np.sign(tab.log2FC[x]) == cons[x] for x in g]); p = tab.pvalue.reindex(g).values
    n = len(g); k = int(a.sum()); sig = int(((p < 0.05) & a).sum())
    return dict(n_tested_in_C=n, n_concordant=k, pct=round(100 * k / n, 1) if n else np.nan, binom_p=binomtest(k, n, 0.5).pvalue if n else np.nan, n_concordant_nominal_p05=sig)
bgset = [x for x in m.index if x not in sh.index and x in c3.index]
rows = {"transcriptomic hubs": conc([h for h in hubs if layer[h] != "genomic"]), "all hubs (incl. genomic-only)": conc(list(hubs)), "hubs, alt. model": conc([h for h in hubs if layer[h] != "genomic"], c3b),
        "top10% by degree only (transcriptomic)": conc([h for h in tD if layer[h] != "genomic"]), "all shared DEGs": conc(list(sh.index)), "all other tested genes (baseline)": conc(bgset)}
V = pd.DataFrame(rows).T; print(f"\nVALIDATION in {V_NAME} (direction vs discovery):\n", V.to_string())
V.to_csv(O / "validation_summary.csv")
N.sort_values(["hub", "degree"], ascending=False).to_csv(O / "network_nodes.csv", index=False); E.drop(columns=["k"]).to_csv(O / "string_edges_no_text_mining.csv", index=False); sh.to_csv(O / "shared_DEGs.csv")
print("\nHUBS:\n", N[N.hub].sort_values("degree", ascending=False)[["symbol", "layer", "degree", "betweenness", "closeness", "module", "direction", "mean_log2FC", "log2FC_C", "pvalue_C"]].to_string(index=False))
