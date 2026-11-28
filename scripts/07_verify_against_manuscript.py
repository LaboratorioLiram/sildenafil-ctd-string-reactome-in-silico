"""Compare every number reported in the manuscript with the value reproduced by this pipeline.
Writes outputs/verification_against_manuscript.csv (and prints it)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from common import *

net = json.load(open(os.path.join(OUT, "network_metrics.json")))
ora_s = json.load(open(os.path.join(OUT, "ora_summary.json")))
t5 = pd.read_csv(os.path.join(OUT, "table5_clusters.csv"), dtype=str)
gm = pd.read_csv(os.path.join(OUT, "gene_mapping_table.csv"), dtype=str)
rec = pd.read_csv(os.path.join(OUT, "sildenafil_ctd_records.csv"), dtype=str)
pm = lambda col: len(set(p for v in gm[gm.mapped == "Yes"][col].fillna("") for p in v.replace(" ", "").split("|") if p))
pm_mouse = len(set(p for v in gm[gm.in_primary_set == "Yes"].pmids_mouse.fillna("") for p in v.replace(" ", "").split("|") if p))
hubs = dict(net["top_degree"])

T5 = {  # Table 5 of the manuscript: representative, overlap/size, FDR, mouse articles, max genes from one article, LOSO, Sens.
 1: ("Interleukin-4 and Interleukin-13 signaling", "9/111", "1.0e-08", "6", "5", "12/12", "4/4"),
 2: ("Transcriptional regulation of white adipocyte differentiation", "8/84", "2.0e-08", "3", "6", "11/12", "4/4"),
 3: ("Nitric oxide stimulates guanylate cyclase", "3/23", "4.0e-03", "4", "1", "12/12", "4/4"),
 4: ("Syndecan interactions", "3/27", "5.0e-03", "3", "3", "11/12", "4/4"),
 5: ("Differentiation of T cells", "4/88", "6.0e-03", "2", "3", "11/12", "3/4"),
 6: ("Peptide hormone metabolism", "4/86", "6.0e-03", "3", "2", "11/12", "3/4"),
 7: ("Intrinsic Pathway for Apoptosis", "3/55", "1.4e-02", "2", "3", "11/12", "3/4"),
 8: ("Transcriptional regulation of granulopoiesis", "3/58", "1.4e-02", "2", "2", "10/12", "3/4"),
 9: ("Extra-nuclear estrogen signaling", "3/75", "2.7e-02", "4", "1", "10/12", "4/4"),
 10: ("Transcriptional regulation by RUNX3", "3/86", "3.3e-02", "2", "2", "10/12", "3/4"),
 11: ("Signaling by ALK in cancer", "3/93", "3.5e-02", "3", "1", "9/12", "1/4"),
 12: ("Integration of energy metabolism", "3/108", "4.6e-02", "1", "3", "11/12", "1/4"),
}
checks = [  # (what, manuscript value, reproduced value)
 ("CTD genes for sildenafil citrate", 79, len(gm)),
 ("genes mapped to human symbols", 77, int((gm.mapped == "Yes").sum())),
 ("primary set (Mus musculus), genes", 35, int((gm.in_primary_set == "Yes").sum())),
 ("distinct PubMed articles, 77 mapped genes", 56, pm("pmids_all")),
 ("distinct PubMed articles, 35 mouse genes", 12, pm_mouse),
 ("articles for PDE5A / NOS3 / CASP3 / VEGFA / BCL2", "17 / 7 / 6 / 5 / 4",
  " / ".join(str(gm[gm.human_symbol == g].articles_all.iloc[0]) for g in ["PDE5A", "NOS3", "CASP3", "VEGFA", "BCL2"])),
 ("STRING version", "12.5", net["string_version"]),
 ("STRING edges (35 genes, score >= 0.700)", 109, net["edges"]),
 ("expected edges", 19, net["expected_edges"]),
 ("PPI enrichment P", "6.3e-45", "%.1e" % net["ppi_enrichment_p"]),
 ("genes connected", 33, net["connected_genes"]),
 ("largest component", 31, net["largest_component"]),
 ("hubs TNF / INS / TGFB1 / PPARG (degree)", "19 / 17 / 15 / 13", " / ".join(str(hubs[g]) for g in ["TNF", "INS", "TGFB1", "PPARG"])),
 ("edges with experimental/database/co-expression evidence", "47%", "%.0f%%" % net["pct_edges_with_non_text_mining_evidence"]),
 ("Louvain communities (sizes)", "9, 8, 7, 7, 2", ", ".join(map(str, net["louvain_community_sizes"]))),
 ("Reactome background genes", 11990, ora_s["primary"]["background"]),
 ("significant pathways (primary)", 24, ora_s["primary"]["significant_pathways"]),
 ("clusters (primary)", 12, ora_s["primary"]["clusters"]),
 ("all organisms: pathways / clusters", "78 / 36", "%d / %d" % (ora_s["sensitivity"]["all_organisms"]["pathways"], ora_s["sensitivity"]["all_organisms"]["clusters"])),
 ("clusters also significant, all organisms", 11, ora_s["sensitivity"]["all_organisms"]["primary_clusters_recovered"]),
 ("clusters also significant, restricted background", 10, ora_s["sensitivity"]["mouse_ctd_background"]["primary_clusters_recovered"]),
 ("restricted background size (Reactome genes studied in mice)", 10407, ora_s["sensitivity"]["mouse_ctd_background"]["background"]),
 ("clusters also significant, >= 2 records", 9, ora_s["sensitivity"]["records_ge2"]["primary_clusters_recovered"]),
 ("clusters also significant, direct record", 7, ora_s["sensitivity"]["direct_record"]["primary_clusters_recovered"]),
 ("leave-one-study-out analyses", 12, ora_s["loso_analyses"]),
]
for k, (rep, ov, fdr, arts, mx, loso, sens) in T5.items():
    r = t5[t5.cluster == str(k)].iloc[0]
    checks += [("Table 5 cluster %d: representative" % k, rep, r.representative_pathway),
               ("Table 5 cluster %d: overlap/size" % k, ov, "%s/%s" % (r.overlap, r.pathway_size)),
               ("Table 5 cluster %d: FDR (2 significant digits)" % k, fdr, "%.1e" % float("%.2g" % float(r.fdr))),
               ("Table 5 cluster %d: articles (max genes from one article)" % k, "%s (%s)" % (arts, mx), "%s (%s)" % (r.mouse_articles, r.max_cluster_genes_from_one_article)),
               ("Table 5 cluster %d: LOSO" % k, loso, r.loso_robust),
               ("Table 5 cluster %d: sensitivity" % k, sens, r.sensitivity)]
v = pd.DataFrame([dict(item=a, manuscript=str(b), reproduced=str(c), match="yes" if str(b) == str(c) else "NO") for a, b, c in checks])
# FDR in the manuscript table is rounded to 1-2 digits for some rows; treat equal to 1 significant digit as a match
def fdr_ok(r):
    if "FDR" not in r["item"] or r["match"] == "yes": return r["match"]
    return "yes (rounding)" if float("%.1g" % float(r.manuscript)) == float("%.1g" % float(r.reproduced)) else "NO"
v["match"] = v.apply(fdr_ok, axis=1)
v.to_csv(os.path.join(OUT, "verification_against_manuscript.csv"), index=False)
print(v[v.match == "NO"].to_string() if (v.match == "NO").any() else "all match")
print("checks: %d | match: %d | differ: %d" % (len(v), v.match.str.startswith("yes").sum(), (v.match == "NO").sum()))
