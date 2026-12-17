# 03_network_and_enrichment.py
# Step 3 - integrate the two layers, build the STRING network, find hubs and modules, and run pathway enrichment.
#
# Pre-specified settings
#   Network    STRING v12.5 (version-12-5.string-db.org; retrieved by scripts/03a_fetch_string.py), human, full functional network,
#              combined score >= 0.40 (primary) and >= 0.70 (sensitivity).
#              Text mining is EXCLUDED: the combined score is recomputed from the six remaining channels with STRING's own
#              combination formula and the cut-off is applied to that score.
#   Hubs       connected nodes in the top 10 % (ties included) for degree AND closeness AND betweenness centrality.
#   Modules    Louvain community detection (resolution 1.0, edge weight = score without text mining, seed fixed);
#              modules with >= 4 genes are interpreted.
#   Layers     "genomic" = protein-coding genes of the GWAS Catalog / ClinVar list; "transcriptomic" = protein-coding genes
#              with FDR < 0.05 and |log2FC| > 1 in the discovery dataset GSE151631 (script 02b); GSE77938 is used for validation only.
#   Enrichment over-representation analysis (one-sided hypergeometric), Reactome and GO Biological Process, term size 10-500
#              genes inside the background, >= 3 query genes for a reported term, Benjamini-Hochberg FDR < 0.05 over all
#              terms with >= 1 query gene. Backgrounds: transcriptomic layer = protein-coding genes tested in the RNA-seq analysis;
#              genomic layer, hubs, core network and modules = all HGNC protein-coding genes.
#              Significant terms that share >= 50 % of their query genes are collapsed into one group (best term shown).
# Reactome gene sets are downloaded from reactome.org (current release); STRING comes from data/string/. Run from the repository root.
import os, glob, re, gzip, math, json
from pathlib import Path
import numpy as np, pandas as pd, networkx as nx
from scipy.stats import hypergeom, fisher_exact, binomtest

ROOT = Path(os.environ.get("KC_ROOT", ".")).resolve()
I1, I2, ON, OE, REF = ROOT / "results/01_inputs", ROOT / "results/02_deseq2", ROOT / "results/03_network", ROOT / "results/04_enrichment", ROOT / "data/reference"
for p in (ON, OE, REF): p.mkdir(parents=True, exist_ok=True)
SEED, SCORE_PRIMARY, SCORE_SENS = 20261212, 0.40, 0.70
HUB_FRACTION, MODULE_MIN, TERM_MIN, TERM_MAX, MIN_OVERLAP, JACCARD, N_PERM = 0.10, 4, 10, 500, 3, 0.5, 10000

# ------------------------------------------------------------------ inputs
tg = pd.read_csv(I2 / "transcriptomic_layer_GSE151631.csv")
ge = pd.read_csv(I1 / "genomic_layer_entities.csv"); G0 = ge[ge.protein_coding].copy()
de_pc = pd.read_csv(I2 / "genes_tested_GSE151631_with_B.csv").set_index("hgnc_symbol")      # protein-coding genes tested in GSE151631 (+ GSE77938 results)
bgG = set((I1 / "protein_coding_universe_hgnc.txt").read_text().split())
bgT = set(de_pc.index)
tsym, gsym = tg.hgnc_symbol.tolist(), G0.hgnc_symbol.tolist()
layer = {s: "transcriptomic" for s in tsym}
for s in gsym: layer[s] = "both" if s in layer else "genomic"
print(f"targets {len(tsym)} | genomic protein-coding {len(gsym)} | shared by both layers {sum(v == 'both' for v in layer.values())}")

# ------------------------------------------------------------------ layer-level statistics (no network needed)
shared = set(tsym) & set(gsym); gt = [g for g in gsym if g in bgT]
exp_shared = len(tsym) * len(gt) / len(bgT)
gx = G0[["hgnc_symbol", "n_associations", "studies", "best_p", "lead_variants", "loci"]].copy()
for c in ["log2FC_A", "padj_A", "log2FC_B", "padj_B", "sig_A"]: gx[c] = gx.hgnc_symbol.map(de_pc[c])
gx["tested"] = gx.log2FC_A.notna(); gx["fdr05"] = gx.sig_A.fillna(False).astype(bool); gx["is_target"] = gx.hgnc_symbol.isin(tsym)
gx.sort_values("padj_A").to_csv(ON / "genomic_genes_expression.csv", index=False)
n_t, n_s = int(gx.tested.sum()), int(gx.fdr05.sum())
bg_s = int(de_pc.sig_A.sum()); bg_n = len(de_pc)
fe = fisher_exact([[n_s, n_t - n_s], [bg_s - n_s, bg_n - n_t - (bg_s - n_s)]])
layer_stats = dict(n_transcriptomic=len(tsym), n_genomic=len(gsym), n_genomic_tested=n_t, n_genomic_fdr05=n_s,
                   n_genomic_fdr05_up=int((gx.fdr05 & (gx.log2FC_A > 0)).sum()), n_genomic_fdr05_down=int((gx.fdr05 & (gx.log2FC_A < 0)).sum()),
                   background_tested_protein_coding=bg_n, background_fdr05=bg_s, genomic_fdr05_fisher_p=fe[1], genomic_fdr05_odds_ratio=fe[0],
                   shared_genes=len(shared), expected_shared=exp_shared,
                   shared_hypergeom_p=float(hypergeom.sf(len(shared) - 1, len(bgT), len(gt), len(tsym))) if shared else 1.0)
print("layer statistics:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in layer_stats.items()})

# ------------------------------------------------------------------ STRING (text mining removed)
query = list(layer)
SD = ROOT / "data/string"; SVER = json.load(open(SD / "string_version.json"))
ids = pd.read_csv(SD / "string_identifiers.tsv", sep="\t")                        # queryItem, stringId, preferredName
mapd = {r.queryItem: dict(preferred_name=r.preferredName, string_id=r.stringId) for r in ids.itertuples()}
raw = pd.read_csv(SD / "string_network_score_ge_0.4.tsv", sep="\t")
print("STRING release:", SVER["string_version"], "| mapped", len(mapd), "of", len(query), "| unmapped:", [q for q in query if q not in mapd])
sid2sym = {v["string_id"]: k for k, v in mapd.items()}
raw["a"] = raw.stringId_A.map(sid2sym); raw["b"] = raw.stringId_B.map(sid2sym); raw = raw.dropna(subset=["a", "b"])
raw["key"] = raw.apply(lambda r: tuple(sorted((r.a, r.b))), axis=1); raw = raw.drop_duplicates("key")
net = dict(edges=[dict(a=r.a, b=r.b, score=r.score, evidence={c: getattr(r, c) for c in ["nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore"]}) for r in raw.itertuples()])
print("edges returned at all-channel score >= 0.40:", len(net["edges"]), "| retrieved", SVER["retrieved_at"])
P = 0.041; CH = ["nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore"]
def combine(ev, use):
    prod = 1.0
    for k in use: prod *= 1 - max(0.0, (ev.get(k, 0.0) - P) / (1 - P))
    c = 1 - prod
    return c + P * (1 - c)
chk = np.array([abs(combine(e["evidence"], CH) - e["score"]) for e in net["edges"]])
print(f"combination formula vs STRING's returned score: median |diff| {np.median(chk):.4f}, max {chk.max():.4f}")
assert np.median(chk) < 0.01
E = pd.DataFrame([dict(source=e["a"], target=e["b"], score_all_channels=e["score"],
                       score_no_text_mining=round(combine(e["evidence"], [c for c in CH if c != "tscore"]), 3), **{c: e["evidence"].get(c, 0.0) for c in CH}) for e in net["edges"]])
E["layer_source"] = E.source.map(layer); E["layer_target"] = E.target.map(layer)
gflag = lambda l: l != "transcriptomic"      # genes that belong to both layers count as genomic for edge classes
E["edge_type"] = np.where(~E.layer_source.map(gflag) & ~E.layer_target.map(gflag), "transcriptomic - transcriptomic", np.where(E.layer_source.map(gflag) & E.layer_target.map(gflag), "genomic - genomic", "genomic - transcriptomic"))
E.to_csv(ON / "string_edges_all_channels_ge0.4.csv", index=False)
in_net = [q for q in query if q in mapd]

def analyse(cut, tag):
    Ek = E[E.score_no_text_mining >= cut].reset_index(drop=True)
    G = nx.Graph(); G.add_nodes_from(in_net)
    for _, e in Ek.iterrows(): G.add_edge(e.source, e.target, weight=float(e.score_no_text_mining))
    deg = dict(G.degree()); bc = nx.betweenness_centrality(G); cl = nx.closeness_centrality(G, wf_improved=True)
    conn = [n for n in G if deg[n] > 0]
    Gc = G.subgraph(conn).copy()
    comms = nx.community.louvain_communities(Gc, weight="weight", resolution=1.0, seed=SEED)
    comms = sorted(comms, key=lambda c: (-len(c), sorted(c)[0]))
    mod = {n: f"M{i + 1}" for i, c in enumerate(comms) for n in c}
    Q = nx.community.modularity(Gc, comms, weight="weight")
    k10 = math.ceil(HUB_FRACTION * len(conn))
    def topset(d_): v = sorted((d_[n] for n in conn), reverse=True)[k10 - 1]; return {n for n in conn if d_[n] >= v}
    tD, tB, tC = topset(deg), topset(bc), topset(cl); hubset = tD & tB & tC; cutdeg = min(deg[n] for n in tD)
    nodes = pd.DataFrame(dict(symbol=in_net, layer=[layer[n] for n in in_net]))
    nodes["string_name"] = nodes.symbol.map(lambda s: mapd[s]["preferred_name"])
    nodes["degree"] = nodes.symbol.map(deg); nodes["betweenness"] = nodes.symbol.map(bc).round(5); nodes["closeness"] = nodes.symbol.map(cl).round(4)
    nodes["connected"] = nodes.degree > 0
    nodes["top10_degree"] = nodes.symbol.isin(tD); nodes["top10_betweenness"] = nodes.symbol.isin(tB); nodes["top10_closeness"] = nodes.symbol.isin(tC); nodes["hub"] = nodes.symbol.isin(hubset)
    nodes["module"] = nodes.symbol.map(mod)
    for c in ["log2FC_A", "padj_A", "log2FC_B", "padj_B"]: nodes[c] = nodes.symbol.map(de_pc[c])
    nodes["direction"] = nodes.symbol.map(tg.set_index("hgnc_symbol").direction)
    nodes["same_direction_in_B"] = [(np.nan if (pd.isna(d_) or pd.isna(l_)) else bool((l_ > 0) == (d_ == "up"))) for d_, l_ in zip(nodes.direction, nodes.log2FC_B)]
    # cross-layer edges and label-permutation test
    idx = {n: i for i, n in enumerate(in_net)}; ia = np.array([idx[a] for a in Ek.source]); ib = np.array([idx[b] for b in Ek.target])
    is_g = np.array([layer[n] != "transcriptomic" for n in in_net]); obs = int((is_g[ia] != is_g[ib]).sum())
    rng = np.random.default_rng(SEED); perm = np.array([(lambda p: (p[ia] != p[ib]).sum())(rng.permutation(is_g)) for _ in range(N_PERM)])
    p_cross = (1 + (perm >= obs).sum()) / (1 + N_PERM); p_depl = (1 + (perm <= obs).sum()) / (1 + N_PERM)
    comp_sizes = sorted([len(c) for c in nx.connected_components(Gc)], reverse=True)
    summ = dict(analysis=tag, score_cutoff=cut, input_genes=len(query), recognised_by_string=len(in_net), edges_all_channels=int((E.score_all_channels >= cut).sum()),
                edges_without_text_mining=len(Ek), connected_nodes=len(conn), isolated_nodes=len(in_net) - len(conn), n_components=len(comp_sizes),
                largest_component=comp_sizes[0] if comp_sizes else 0, density_connected=round(nx.density(Gc), 4), louvain_modularity=round(Q, 3),
                n_modules=len(comms), modules_ge4=sum(len(c) >= MODULE_MIN for c in comms), hub_rule_degree_cut=cutdeg, n_hubs=int(nodes.hub.sum()), n_top10_degree=len(tD), n_top10_betweenness=len(tB), n_top10_closeness=len(tC),
                edges_transcriptomic_transcriptomic=int((Ek.edge_type == "transcriptomic - transcriptomic").sum()),
                edges_genomic_genomic=int((Ek.edge_type == "genomic - genomic").sum()), edges_cross_layer=obs,
                cross_layer_expected=round(float(perm.mean()), 2), cross_layer_perm_p_excess=round(p_cross, 4), cross_layer_perm_p_depletion=round(p_depl, 4))
    print(f"\n[{tag}]", json.dumps(summ))
    return Ek, G, Gc, nodes, comms, summ

Ek, Gp, Gcp, nodes, comms, summ = analyse(SCORE_PRIMARY, "primary_0.40")
Ek7, G7, Gc7, nodes7, comms7, summ7 = analyse(SCORE_SENS, "sensitivity_0.70")
Ek.to_csv(ON / "string_edges_no_text_mining_0.40.csv", index=False); Ek7.to_csv(ON / "string_edges_no_text_mining_0.70.csv", index=False)
nodes.sort_values(["degree", "betweenness"], ascending=False).to_csv(ON / "network_nodes_0.40.csv", index=False)
nodes7.sort_values(["degree", "betweenness"], ascending=False).to_csv(ON / "network_nodes_0.70.csv", index=False)
pd.DataFrame([summ, summ7]).to_csv(ON / "network_summary.csv", index=False)
top10 = pd.concat([nodes[nodes.connected].sort_values(m_, ascending=False).head(10).assign(measure=m_, rank=range(1, 11), value=lambda d, m_=m_: d[m_])[["measure", "rank", "symbol", "layer", "module", "value", "degree"]]
                   for m_ in ["degree", "betweenness", "closeness"]])
top10.to_csv(ON / "top10_nodes_by_measure_0.40.csv", index=False)
print("\nhubs (0.40):", nodes[nodes.hub].sort_values("degree", ascending=False)[["symbol", "layer", "degree", "betweenness", "module", "log2FC_A", "log2FC_B", "same_direction_in_B"]].to_string(index=False))
print("hubs (0.70):", nodes7[nodes7.hub].sort_values("degree", ascending=False).symbol.tolist(), "| hubs shared with 0.40:", sorted(set(nodes[nodes.hub].symbol) & set(nodes7[nodes7.hub].symbol)))


# ------------------------------------------------------------------ validation of the layer and the hubs in GSE77938
dirA = np.sign(de_pc.log2FC_A)
def concord(genes):
    g = [x for x in genes if x in de_pc.index and pd.notna(de_pc.log2FC_B.get(x))]; a = np.array([np.sign(de_pc.log2FC_B[x]) == dirA[x] for x in g]); n, k = len(g), int(a.sum())
    pv = de_pc.padj_B.reindex(g).values
    return dict(n_tested_in_B=n, n_same_direction=k, pct_same_direction=round(100 * k / n, 1) if n else np.nan, binom_p_vs_50pct=binomtest(k, n, 0.5).pvalue if n else np.nan,
                n_same_direction_FDR05_in_B=int(((pv < 0.05) & a).sum()))
tl_set = set(tsym); hub_t = [h for h in nodes[nodes.hub].symbol if h in tl_set]
VAL = pd.DataFrame({"transcriptomic hubs": concord(hub_t), "hubs, top 10% in degree only": concord([h for h in nodes[nodes.top10_degree].symbol if h in tl_set]),
                    "all transcriptomic-layer genes": concord(tsym), "other genes tested in GSE151631 (not in the layer)": concord([x for x in de_pc.index if x not in tl_set]),
                    "genes with FDR < 0.05 in GSE151631, |log2FC| <= 1": concord([x for x in de_pc.index[de_pc.sig_A] if x not in tl_set])}).T
VAL.to_csv(ON / "validation_in_GSE77938.csv"); print("\nVALIDATION in GSE77938 (direction of change versus GSE151631):\n", VAL.to_string())

# Gephi / Cytoscape files (connected nodes only; all input nodes are in network_nodes_*.csv)
for tag, N_, Gc_, Ek_ in [("0.40", nodes, Gcp, Ek), ("0.70", nodes7, Gc7, Ek7)]:
    H = nx.Graph()
    for _, r in N_[N_.connected].iterrows():
        a = dict(label=r.symbol, layer=r.layer, degree=int(r.degree), betweenness=float(r.betweenness), closeness=float(r.closeness), hub=bool(r.hub), module=str(r.module))
        for c in ["log2FC_A", "log2FC_B", "padj_A", "padj_B"]:
            if pd.notna(r[c]): a[c] = float(r[c])
        if pd.notna(r.direction): a["direction"] = str(r.direction)
        H.add_node(r.symbol, **a)
    for _, e in Ek_.iterrows(): H.add_edge(e.source, e.target, weight=float(e.score_no_text_mining), edge_type=e.edge_type)
    nx.write_graphml(H, ON / f"keratoconus_network_{tag}.graphml"); nx.write_gexf(H, ON / f"keratoconus_network_{tag}.gexf")
    GE = pd.DataFrame(dict(Source=Ek_.source, Target=Ek_.target, Type="Undirected", Weight=Ek_.score_no_text_mining, edge_type=Ek_.edge_type,
                           **{c: Ek_[c] for c in ["nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore", "score_all_channels"]}))
    GN = N_[N_.connected].rename(columns={"symbol": "Id", "layer": "node_type"}).assign(Label=lambda d: d.Id)
    GN["node_type"] = GN.node_type.map({"genomic": "genomic", "transcriptomic": "transcriptomic", "both": "genomic+transcriptomic"})
    GN = GN[["Id", "Label", "node_type", "module", "degree", "betweenness", "closeness", "hub", "direction", "log2FC_A", "log2FC_B", "padj_A", "padj_B", "same_direction_in_B", "string_name"]]
    GE.to_csv(ON / f"gephi_edges_{tag}.csv", index=False); GN.to_csv(ON / f"gephi_nodes_{tag}.csv", index=False)
    GE.to_excel(ON / f"gephi_edges_{tag}.xlsx", index=False); GN.to_excel(ON / f"gephi_nodes_{tag}.xlsx", index=False)

# ------------------------------------------------------------------ gene-set libraries
import io, zipfile, urllib.request
def _get(url): return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "KeratoconusMultiOmics"}), timeout=120).read()
REACT_VER = _get("https://reactome.org/ContentService/data/database/version").decode().strip()
_z = zipfile.ZipFile(io.BytesIO(_get("https://reactome.org/download/current/ReactomePathways.gmt.zip")))
_gmt = _z.read([n for n in _z.namelist() if n.endswith(".gmt")][0]).decode("utf-8", "replace")
r_sets, r_names = {}, {}
for line in _gmt.splitlines():                      # GMT: pathway name, stable ID, then gene symbols
    name, _, rest = line.partition("\t"); stid, _, syms = rest.partition("\t")
    genes = {x for x in syms.split("\t") if x} & bgG
    if genes: r_sets[stid] = genes; r_names[stid] = name
print("\nReactome", REACT_VER, "| protein-coding genes annotated:", len(set().union(*r_sets.values())), "of", len(bgG), "| pathways:", len(r_sets))

def load_go():
    import urllib.request
    obo, gaf = REF / "go-basic.obo", REF / "goa_human.gaf.gz"
    if not obo.exists(): urllib.request.urlretrieve("https://current.geneontology.org/ontology/go-basic.obo", obo)
    if not gaf.exists(): urllib.request.urlretrieve("https://current.geneontology.org/annotations/goa_human.gaf.gz", gaf)
    terms, cur, alt = {}, None, {}
    for line in open(obo):
        line = line.rstrip("\n")
        if line == "[Term]": cur = dict(par=set(), alt=[], obs=False); continue
        if line.startswith("["): cur = None; continue
        if cur is None or not line: continue
        if line.startswith("id: "): cur["id"] = line[4:]; terms[cur["id"]] = cur
        elif line.startswith("name: "): cur["name"] = line[6:]
        elif line.startswith("namespace: "): cur["ns"] = line[11:]
        elif line.startswith("is_a: "): cur["par"].add(line.split()[1])
        elif line.startswith("relationship: part_of "): cur["par"].add(line.split()[2])
        elif line.startswith("alt_id: "): alt[line[8:]] = cur["id"]
        elif line.startswith("is_obsolete: true"): cur["obs"] = True
    anc = {}
    def ancestors(t):
        if t in anc: return anc[t]
        s = {t}
        for p in terms[t]["par"]:
            if p in terms: s |= ancestors(p)
        anc[t] = s; return s
    direct, date = {}, ""
    for line in gzip.open(gaf, "rt"):
        if line.startswith("!"):
            if line.startswith("!date-generated"): date = line.split(":", 1)[1].strip()
            continue
        f = line.split("\t")
        if f[8] != "P" or "NOT" in f[3]: continue
        t = alt.get(f[4], f[4])
        if t in terms and not terms[t]["obs"]: direct.setdefault(f[2], set()).add(t)
    data_ver = next(l.split(": ", 1)[1].strip() for l in open(obo) if l.startswith("data-version"))
    sets = {}
    for g, ts in direct.items():
        if g not in bgG: continue
        for t in set().union(*[ancestors(x) for x in ts]):
            if terms[t].get("ns") == "biological_process" and t != "GO:0008150": sets.setdefault(t, set()).add(g)
    return sets, {t: terms[t]["name"] for t in sets}, date, data_ver
go_sets, go_names, GOA_DATE, GO_VER = load_go()
print("GO BP:", len(go_sets), "terms | GOA release", GOA_DATE, "| ontology", GO_VER, "| protein-coding genes annotated:", len(set().union(*go_sets.values())))
LIBS = {"Reactome": (r_sets, r_names), "GO_BP": (go_sets, go_names)}

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = p[o] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; r = np.empty(n); r[o] = np.minimum(q, 1); return r
def ora(Q, sets, names, bg):
    ann = set().union(*sets.values()) & bg; Qa = set(Q) & ann; N = len(ann); rows = []
    for t, gs in sets.items():
        g = gs & ann; K = len(g)
        if not (TERM_MIN <= K <= TERM_MAX): continue
        k = len(Qa & g)
        if k: rows.append(dict(term_id=t, term=names[t], term_size=K, query_in_term=k, query_size=len(Qa), background_size=N,
                               p=hypergeom.sf(k - 1, N, K, len(Qa)), genes=";".join(sorted(Qa & g))))
    d = pd.DataFrame(rows)
    if len(d): d["fdr"] = bh(d.p); d = d.sort_values(["p", "term_size"]).reset_index(drop=True)
    return d, len(Qa)
def collapse(d):
    if not len(d): return d
    s = d[(d.fdr < 0.05) & (d.query_in_term >= MIN_OVERLAP)].sort_values(["fdr", "p", "query_in_term"], ascending=[True, True, False]).copy()
    reps, gid = [], []
    for _, r in s.iterrows():
        gs = set(r.genes.split(";")); hit = next((i for i, rg in enumerate(reps) if len(gs & rg) / len(gs | rg) >= JACCARD), None)
        if hit is None: reps.append(gs); hit = len(reps) - 1
        gid.append(hit + 1)
    s["group"] = gid; s["representative"] = ~s.group.duplicated(); s["terms_in_group"] = s.group.map(s.group.value_counts()); return s

mods = {f"M{i + 1}": sorted(c) for i, c in enumerate(comms) if len(c) >= MODULE_MIN}
queries = {"genomic_layer": (gsym, bgG), "transcriptomic_layer": (tsym, bgT), "core_network_0.40": (nodes[nodes.connected].symbol.tolist(), bgG),
           "hubs_0.40": (nodes[nodes.hub].symbol.tolist(), bgG), **{f"module_{k}": (v, bgG) for k, v in mods.items()}}
allsig, tested = [], []
for qn, (Q, bg) in queries.items():
    for ln, (sets, names) in LIBS.items():
        d, nq = ora(Q, sets, names, bg)
        if len(d): d.to_csv(OE / f"ora_{qn}_{ln}.csv", index=False)
        s = collapse(d) if len(d) else d
        if len(s): allsig.append(s.assign(query=qn, library=ln))
        tested.append(dict(query=qn, library=ln, query_genes=len(Q), query_in_annotated_background=nq, background_genes=len(set().union(*sets.values()) & bg),
                           terms_tested=len(d), terms_fdr05=int((d.fdr < 0.05).sum()) if len(d) else 0, terms_fdr05_ge3genes=len(s), term_groups=int(s.representative.sum()) if len(s) else 0))
tested = pd.DataFrame(tested); tested.to_csv(OE / "enrichment_summary.csv", index=False)
SIG = pd.concat(allsig); SIG = SIG[["query", "library", "group", "representative", "terms_in_group", "term_id", "term", "term_size", "query_in_term", "query_size", "background_size", "p", "fdr", "genes"]]
SIG.to_csv(OE / "enrichment_significant_all_queries.csv", index=False)
print("\n", tested.to_string(index=False))
for qn in queries:
    s = SIG[(SIG["query"] == qn) & SIG.representative]
    for ln in LIBS:
        t = s[s.library == ln].head(6)
        if len(t): print(f"\n== {qn} | {ln} (collapsed groups; top 6) ==\n", t[["term", "term_size", "query_in_term", "fdr", "terms_in_group"]].to_string(index=False, float_format=lambda x: f"{x:.2e}"))

# ------------------------------------------------------------------ hub and module tables
nb = {}
for _, e in Ek.iterrows(): nb.setdefault(e.source, []).append(e.target); nb.setdefault(e.target, []).append(e.source)
def mod_terms(mname, k=3):
    s = SIG[(SIG["query"] == f"module_{mname}") & SIG.representative].sort_values("fdr").head(k)
    return "; ".join(f"{r.term} ({r.library}, FDR {r.fdr:.1e}, {r.query_in_term} genes)" for r in s.itertuples())
H = nodes[nodes.hub].sort_values(["degree", "betweenness"], ascending=False).copy()
H["n_partners"] = H.symbol.map(lambda s: len(nb.get(s, []))); H["partners"] = H.symbol.map(lambda s: ", ".join(sorted(nb.get(s, []))))
H["module_terms"] = H.module.map(lambda m_: mod_terms(m_) if m_ in mods else "")
H["same_direction_in_B"] = H.same_direction_in_B
H.to_csv(ON / "hub_genes_0.40.csv", index=False)
M = []
for k, genes in mods.items():
    sub = nodes[nodes.symbol.isin(genes)]
    M.append(dict(module=k, n_genes=len(genes), n_genomic=int((sub.layer != "transcriptomic").sum()), n_transcriptomic=int((sub.layer == "transcriptomic").sum()),
                  n_edges=int(Gcp.subgraph(genes).number_of_edges()), hubs=", ".join(sub[sub.hub].symbol), top_terms=mod_terms(k), genes=", ".join(sorted(genes))))
M = pd.DataFrame(M); M.to_csv(ON / "module_summary_0.40.csv", index=False)
print("\nMODULES:\n", M[["module", "n_genes", "n_genomic", "n_transcriptomic", "n_edges", "hubs", "top_terms"]].to_string(index=False))
pd.Series(dict(string_release=SVER["string_version"], string_retrieved_at=SVER["retrieved_at"], string_address=SVER["stable_address"], string_network_type="full functional network",
               score_primary=SCORE_PRIMARY, score_sensitivity=SCORE_SENS, text_mining="excluded (combined score recomputed from the six other channels)",
               hub_rule=f"connected nodes in the top {int(HUB_FRACTION * 100)}% (ties included) for degree AND closeness AND betweenness", louvain_resolution=1.0, seed=SEED, module_min_genes=MODULE_MIN,
               reactome_release=REACT_VER, goa_release=GOA_DATE, go_ontology=GO_VER, term_size=f"{TERM_MIN}-{TERM_MAX}", min_query_genes_reported=MIN_OVERLAP,
               collapse_jaccard=JACCARD, permutations=N_PERM, **{k: v for k, v in layer_stats.items()})).to_csv(OE / "analysis_settings.csv", header=["value"])
