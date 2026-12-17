# 01_prepare_inputs.py
# Step 1 - reference gene annotation and the genomic layer.
#   * HGNC approved symbols are the single source of gene identity and gene type (protein-coding / non-coding / pseudogene).
#   * Genomic layer: GWAS Catalog associations for keratoconus (MONDO_0015486) with P < 5e-8 (sheet 'Filtered GWAS' of
#     data/genomic/Merged_GWAS_ClinVar_Genes.xlsx) plus ClinVar genes with a pathogenic or likely pathogenic keratoconus-associated
#     variant of review status >= 1 star (data/genomic/clinvar_selected_variants.csv: RET 2 stars, WNT1 1 star). The ClinVar rows of the
#     xlsx are superseded by that csv.
# Run from the repository root:  python scripts/01_prepare_inputs.py
import os, re, urllib.request
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(os.environ.get("KC_ROOT", ".")).resolve()
REF, OUT = ROOT / "data/reference", ROOT / "results/01_inputs"
for p in (REF, OUT): p.mkdir(parents=True, exist_ok=True)
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC = REF / "hgnc_complete_set.txt"
if not HGNC.exists(): urllib.request.urlretrieve(HGNC_URL, HGNC)
LOCUS_KB = 500_000                                   # variants closer than this are one locus

# ------------------------------------------------------------------ HGNC lookup
hg = pd.read_csv(HGNC, sep="\t", dtype=str, low_memory=False).fillna("")
hg = hg[hg.status == "Approved"].copy()
approved = hg.set_index("symbol")[["hgnc_id", "locus_group", "locus_type"]].to_dict("index")
def explode(col):
    d = {}
    for sym, vals in zip(hg.symbol, hg[col]):
        for v in vals.split("|"):
            if v.strip(): d.setdefault(v.strip(), set()).add(sym)
    return d
prev, alias = explode("prev_symbol"), explode("alias_symbol")
def hgnc(sym):
    if sym in approved: return sym, "approved"
    if sym in prev and len(prev[sym]) == 1: return next(iter(prev[sym])), "previous symbol"
    if sym in alias and len(alias[sym]) == 1: return next(iter(alias[sym])), "alias"
    return None, "no HGNC match"
PC = "protein-coding gene"
pc_universe = sorted(hg.symbol[hg.locus_group == PC])
(OUT / "protein_coding_universe_hgnc.txt").write_text("\n".join(pc_universe) + "\n")
print(f"HGNC approved symbols: {len(hg)}; protein-coding genes: {len(pc_universe)}")

# symbol map for every row of the RNA-seq count matrix
cnt_syms = pd.read_csv(ROOT / "data/geo/GSE151631_Raw.counts.csv.gz", usecols=[0]).iloc[:, 0].astype(str).unique()
rows = []
for s in cnt_syms:
    h, how = hgnc(s)
    rows.append(dict(count_matrix_symbol=s, hgnc_symbol=h, match=how, hgnc_id=approved[h]["hgnc_id"] if h else None,
                     locus_group=approved[h]["locus_group"] if h else None))
smap = pd.DataFrame(rows); smap.to_csv(OUT / "symbol_map_count_matrix.csv", index=False)
print("count-matrix symbols:", len(smap), "| matched:", smap.match.value_counts().to_dict(), "| protein-coding:", int((smap.locus_group == PC).sum()))

# Ensembl gene id -> HGNC symbol map for the GSE77938 count matrices (rows are Ensembl gene ids)
ens = hg[hg.ensembl_gene_id != ""][["ensembl_gene_id", "symbol", "hgnc_id", "locus_group"]].rename(columns={"symbol": "hgnc_symbol"})
ens.to_csv(OUT / "ensembl_to_hgnc.csv", index=False)
print("Ensembl ids with an approved HGNC symbol:", len(ens))

# ------------------------------------------------------------------ genomic layer
xl = ROOT / "data/genomic/Merged_GWAS_ClinVar_Genes.xlsx"
ents = pd.read_excel(xl, sheet_name="Merged Genes")
cv = pd.read_csv(ROOT / "data/genomic/clinvar_selected_variants.csv")
ents = pd.concat([ents[ents.Source == "GWAS"], pd.DataFrame({"Gene Entity": cv.gene, "Source": "ClinVar"})], ignore_index=True)
gw = pd.read_excel(xl, sheet_name="Filtered GWAS (P < 5e-8)")
gw.columns = ["variant", "p_value", "mapped_genes", "reported_trait", "study", "location"]
gw["rsid"] = gw.variant.str.extract(r"^(rs\d+)")
gw["effect_allele"] = gw.variant.str.extract(r"-([ACGT?])$")
gw[["chr", "pos"]] = gw.location.str.split(":", expand=True); gw["pos"] = gw.pos.astype(int)
studies = pd.read_csv(ROOT / "data/genomic/gwas_studies.csv")
gw = gw.merge(studies[["study_accession", "pmid", "first_author", "year"]], left_on="study", right_on="study_accession", how="left").drop(columns="study_accession")

# independent loci: per chromosome, variants within 500 kb of the previous one share a locus
gw["chr_sort"] = gw.chr.map(lambda c: int(c) if c.isdigit() else 99)
gw = gw.sort_values(["chr_sort", "pos"]).reset_index(drop=True)
lid, last = [], None
for c, p in zip(gw.chr, gw.pos):
    if last is None or c != last[0] or p - last[1] > LOCUS_KB: lid.append((lid[-1] + 1) if lid else 1)
    else: lid.append(lid[-1])
    last = (c, p)
gw["locus"] = lid
loc = gw.groupby("locus").agg(chr=("chr", "first"), start=("pos", "min"), end=("pos", "max"), n_assoc=("p_value", "size"),
                              n_studies=("study", "nunique"), best_p=("p_value", "min"),
                              genes=("mapped_genes", lambda x: "; ".join(dict.fromkeys(g for s in x for g in s.split(", "))))).reset_index()
gw.drop(columns="chr_sort").to_csv(OUT / "gwas_associations.csv", index=False)
loc.to_csv(OUT / "gwas_loci.csv", index=False)

# gene entities: classify with HGNC; attach evidence
gene_to_rows = {}
for i, r in gw.iterrows():
    for g in r.mapped_genes.split(", "): gene_to_rows.setdefault(g, []).append(i)
recs = []
for _, e in ents.iterrows():
    g, src = e["Gene Entity"], e["Source"]
    h, how = hgnc(g); lg = approved[h]["locus_group"] if h else "no HGNC match"
    idx = gene_to_rows.get(g, [])
    recs.append(dict(gene_entity=g, source=src, hgnc_symbol=h, hgnc_match=how, locus_group=lg, protein_coding=(lg == PC),
                     n_associations=len(idx), studies="; ".join(sorted(set(gw.loc[idx, "study"]))),
                     best_p=gw.loc[idx, "p_value"].min() if idx else np.nan,
                     lead_variants="; ".join(sorted(set(gw.loc[idx, "rsid"].dropna()))), loci="; ".join(map(str, sorted(set(gw.loc[idx, "locus"]))))))
G = pd.DataFrame(recs); G.to_csv(OUT / "genomic_layer_entities.csv", index=False)

n_assoc, n_loci = len(gw), gw.locus.nunique()
multi = loc[loc.n_studies >= 2]
print(f"\nGWAS associations (P<5e-8): {n_assoc} from {gw.study.nunique()} studies; independent loci (500 kb): {n_loci}; loci seen in >=2 studies: {len(multi)}")
print(gw.groupby("study").size().to_dict())
print(f"gene entities: {len(G)} ({G.source.value_counts().to_dict()}); by HGNC class: {G.locus_group.value_counts().to_dict()}")
print("protein-coding genomic genes:", int(G.protein_coding.sum()), "| from GWAS:", int(((G.source == 'GWAS') & G.protein_coding).sum()),
      "| ClinVar:", G[(G.source != 'GWAS')][["gene_entity", "locus_group"]].values.tolist())
print("protein-coding genes with evidence in >=2 studies:", G[G.protein_coding & (G.studies.str.count(';') >= 1)].gene_entity.tolist())
print("loci seen in >=2 studies:\n", multi[["locus", "chr", "start", "n_studies", "genes"]].to_string(index=False))
pd.Series(dict(n_associations=n_assoc, n_studies=gw.study.nunique(), n_loci=n_loci, n_loci_multi_study=len(multi),
               n_entities=len(G), n_gwas_entities=int((G.source == "GWAS").sum()), n_clinvar_entities=int((G.source != "GWAS").sum()),
               n_protein_coding=int(G.protein_coding.sum()), n_noncoding_or_other=int((~G.protein_coding).sum()))).to_csv(OUT / "genomic_layer_summary.csv", header=["value"])
