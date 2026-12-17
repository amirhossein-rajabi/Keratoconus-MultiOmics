# 03a_fetch_string.py
# Retrieves the STRING v12.5 functional network (version-specific address) for the genes of both layers (needs internet).
#   Query = protein-coding genomic-layer genes + transcriptomic layer (results/02_deseq2/transcriptomic_layer_GSE151631.csv). Writes data/string/*.
#   Edges are requested with all channels at combined score >= 0.40; text mining is removed later (03_network_and_enrichment.py) by
#   recomputing the combined score from the six non-text-mining channels.
# Usage (repository root):  python scripts/03a_fetch_string.py
import json, os, time, urllib.parse, urllib.request, datetime, io
from pathlib import Path
import pandas as pd
ROOT = Path(os.environ.get("KC_ROOT", ".")).resolve(); SD = ROOT / "data/string"; SD.mkdir(parents=True, exist_ok=True)
BASE = "https://version-12-5.string-db.org/api"
ge = pd.read_csv(ROOT / "results/01_inputs/genomic_layer_entities.csv"); tl = pd.read_csv(ROOT / "results/02_deseq2/transcriptomic_layer_GSE151631.csv")
query = sorted(set(ge[ge.protein_coding].hgnc_symbol) | set(tl.hgnc_symbol)); (SD / "query_genes.txt").write_text("\n".join(query) + "\n")
def call(method, **p):
    p.update(species=9606, caller_identity="KeratoconusMultiOmics")
    req = urllib.request.Request(f"{BASE}/tsv/{method}", data=urllib.parse.urlencode(p).encode())
    for k in range(3):
        try: return urllib.request.urlopen(req, timeout=180).read().decode()
        except Exception as e: print("retry", method, e); time.sleep(5)
    raise SystemExit("STRING request failed")
ver = [l.split("\t") for l in call("version").strip().split("\n")]
v = dict(zip(ver[0], ver[1])); v["retrieved_at"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
json.dump(v, open(SD / "string_version.json", "w"), indent=1); print(v)
mp = pd.read_csv(io.StringIO(call("get_string_ids", identifiers="\r".join(query), limit=1, echo_query=1)), sep="\t")[["queryItem", "stringId", "preferredName"]]
mp.to_csv(SD / "string_identifiers.tsv", sep="\t", index=False)
print("genes queried:", len(query), "| mapped:", mp.queryItem.nunique(), "| unmapped:", sorted(set(query) - set(mp.queryItem)))
(SD / "string_network_score_ge_0.4.tsv").write_text(call("network", identifiers="\r".join(mp.stringId), required_score=400, network_type="functional", add_nodes=0))
print("edge rows:", len(pd.read_csv(SD / "string_network_score_ge_0.4.tsv", sep="\t")))
