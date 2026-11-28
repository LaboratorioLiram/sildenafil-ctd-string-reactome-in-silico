"""STRING network of the primary gene set (35 genes, Mus musculus records in CTD).

STRING: Homo sapiens (9606), functional network, minimum confidence 0.700, no additional
interactors. Louvain communities with seed = 42 (as stated in the Methods).

Outputs (outputs/): string_edges.tsv, string_ppi_enrichment.json, string_version.json,
network_metrics.json, node_table.csv, louvain_communities.csv
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import requests, networkx as nx, pandas as pd
from networkx.algorithms.community import louvain_communities
from common import *

SEED, SCORE = 42, 700
m = pd.read_csv(os.path.join(OUT, "gene_mapping_table.csv"), dtype=str)
genes = sorted(m[m.in_primary_set == "Yes"].human_symbol.unique())
assert len(genes) == 35, len(genes)

def api(endpoint, **kw):
    r = requests.post("https://string-db.org/api/json/" + endpoint,
                      data=dict(identifiers="\r".join(genes), species=9606, required_score=SCORE,
                                caller_identity="sildenafil_ctd_string", **kw), timeout=90)
    r.raise_for_status(); return r.json()

ver = requests.get("https://string-db.org/api/json/version", timeout=30).json()
edges = api("network", add_nodes=0, network_type="functional")
ppi = api("ppi_enrichment")
json.dump(ver, open(os.path.join(OUT, "string_version.json"), "w"), indent=1)
json.dump(ppi, open(os.path.join(OUT, "string_ppi_enrichment.json"), "w"), indent=1)
pd.DataFrame(edges).to_csv(os.path.join(OUT, "string_edges.tsv"), sep="\t", index=False)

G = nx.Graph(); G.add_nodes_from(genes)
for e in edges:
    G.add_edge(e["preferredName_A"], e["preferredName_B"], weight=float(e["score"]))
comm = louvain_communities(G.subgraph([n for n in G if G.degree(n) > 0]), weight="weight", seed=SEED)
comm = sorted(comm, key=lambda c: (-len(c), sorted(c)[0]))
cid = {n: i + 1 for i, c in enumerate(comm) for n in c}
pd.DataFrame([dict(gene=n, community=cid.get(n, "isolated"), degree=G.degree(n)) for n in genes]
             ).sort_values(["community", "degree"], ascending=[True, False]).to_csv(os.path.join(OUT, "node_table.csv"), index=False)
pd.DataFrame([dict(community=i + 1, size=len(c), genes=" ".join(sorted(c))) for i, c in enumerate(comm)]
             ).to_csv(os.path.join(OUT, "louvain_communities.csv"), index=False)

# share of edges with evidence other than text mining (experiments, databases, co-expression; score >= 0.4)
non_text = sum(1 for e in edges if max(e["escore"], e["dscore"], e["ascore"]) >= 0.4)
cc = sorted(nx.connected_components(G), key=len, reverse=True)
deg = sorted(G.degree, key=lambda x: -x[1])
metrics = dict(string_version=ver[0]["string_version"], species=9606, required_score=SCORE / 1000, louvain_seed=SEED,
               nodes=G.number_of_nodes(), edges=G.number_of_edges(), density=round(nx.density(G), 4),
               connected_genes=sum(1 for n in G if G.degree(n) > 0), connected_components_with_edges=sum(1 for c in cc if len(c) > 1),
               largest_component=len(cc[0]), average_degree=round(2 * G.number_of_edges() / G.number_of_nodes(), 2),
               top_degree=deg[:6], expected_edges=ppi[0]["expected_number_of_edges"], ppi_enrichment_p=ppi[0]["p_value"],
               edges_with_non_text_mining_evidence=non_text, pct_edges_with_non_text_mining_evidence=round(100 * non_text / G.number_of_edges(), 1),
               louvain_community_sizes=[len(c) for c in comm])
json.dump(metrics, open(os.path.join(OUT, "network_metrics.json"), "w"), indent=1)
print(json.dumps(metrics, indent=1))
for i, c in enumerate(comm): print(i + 1, sorted(c))
