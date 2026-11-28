"""Extract the sildenafil citrate records from CTD, map genes to human symbols and
compare the result with the frozen Supplementary Table S1.

Outputs (outputs/):
  sildenafil_ctd_records.csv   all CTD records for sildenafil citrate (one row per record)
  gene_mapping_table.csv       one row per CTD gene identifier: organisms, human symbol, mapped, set, articles, PMIDs
  excluded_identifiers.csv     identifiers that could not be mapped (with the reason)
  comparison_with_frozen_S1.txt  row-by-row agreement with Supplementary Table S1
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from common import *

ix = read_ctd_ixns()
s = ix[ix.ChemicalID == CHEM_ID].copy()
s.to_csv(os.path.join(OUT, "sildenafil_ctd_records.csv"), index=False)
gi = read_human_gene_info()
human_ids = dict(zip(gi.GeneID, gi.Symbol))

def pmids(series):
    out = set()
    for v in series.dropna():
        out.update(p for p in v.split("|") if p)
    return out

rows = []
for (sym, gid), g in s.groupby(["GeneSymbol", "GeneID"], sort=False):
    orgs = sorted(g.Organism.dropna().unique())
    allp = pmids(g.PubMedIDs); mp = pmids(g[g.Organism == MOUSE].PubMedIDs)
    if gid in human_ids:
        human, note = human_ids[gid], ""
    elif sym.upper() in RODENT_TO_HUMAN:
        human, note = RODENT_TO_HUMAN[sym.upper()], "Rodent identifier mapped to human ortholog " + RODENT_TO_HUMAN[sym.upper()]
    else:
        human, note = "", "Not mapped to a human gene (excluded from the analyses)"
    rows.append(dict(ctd_gene_symbol=sym, ctd_gene_id=gid, per_record_count=len(g), organisms="|".join(orgs),
                     human_symbol=human, mapped="Yes" if human else "No",
                     articles_all=len(allp), articles_mouse=len(mp), in_primary_set="Yes" if (human and MOUSE in orgs) else "No",
                     pmids_mouse=" | ".join(sorted(mp)), pmids_all=" | ".join(sorted(allp)), note=note))
m = pd.DataFrame(rows).sort_values(["in_primary_set", "articles_all", "per_record_count", "human_symbol"],
                                   ascending=[False, False, False, True]).reset_index(drop=True)
m.to_csv(os.path.join(OUT, "gene_mapping_table.csv"), index=False)
m[m.mapped == "No"].to_csv(os.path.join(OUT, "excluded_identifiers.csv"), index=False)

# ---- comparison with the frozen Table S1
f = read_frozen_table_s1().rename(columns={"CTD gene symbol": "ctd_gene_symbol", "CTD Gene ID": "ctd_gene_id",
        "Human symbol used": "human_symbol", "Mapped": "mapped", "Distinct PubMed articles (all organisms)": "articles_all",
        "Distinct PubMed articles (Mus musculus)": "articles_mouse", "In primary set (Mus musculus)": "in_primary_set",
        "PMIDs (all organisms)": "pmids_all", "PMIDs (Mus musculus)": "pmids_mouse"})
f["human_symbol"] = f.human_symbol.where(f.human_symbol.notna() & (f.mapped == "Yes"), "")
mm = m.merge(f[["ctd_gene_symbol", "ctd_gene_id", "human_symbol", "mapped", "articles_all", "articles_mouse", "in_primary_set", "pmids_all", "pmids_mouse"]],
             on=["ctd_gene_symbol", "ctd_gene_id"], how="outer", suffixes=("", "_frozen"), indicator=True)
lines = []
lines.append("Current CTD file vs frozen Supplementary Table S1")
lines.append("identifiers in current CTD file: %d | in frozen S1: %d | in both: %d" % (len(m), len(f), (mm._merge == "both").sum()))
for c in ["human_symbol", "mapped", "articles_all", "articles_mouse", "in_primary_set", "pmids_all", "pmids_mouse"]:
    both = mm[mm._merge == "both"]
    a = both[c].fillna("").astype(str); b = both[c + "_frozen"].fillna("").astype(str)
    if c.startswith("pmids"):
        diff = both[[x != y for x, y in zip(a.map(lambda v: sorted(v.replace(" ", "").split("|"))), b.map(lambda v: sorted(v.replace(" ", "").split("|"))))]]
    else:
        diff = both[a != b]
    lines.append("%-16s identical in %d of %d; differing: %s" % (c, len(both) - len(diff), len(both), ", ".join(diff.ctd_gene_symbol) or "none"))
lines.append("only in current: " + (", ".join(mm[mm._merge == "left_only"].ctd_gene_symbol) or "none"))
lines.append("only in frozen : " + (", ".join(mm[mm._merge == "right_only"].ctd_gene_symbol) or "none"))
lines.append("mapped genes: %d | primary set (Mus musculus): %d" % ((m.mapped == "Yes").sum(), ((m.in_primary_set == "Yes")).sum()))
mapped_ids = set(m[m.mapped == "Yes"].ctd_gene_id)
lines.append("distinct PMIDs across mapped genes (all organisms): %d | across the primary set in mouse: %d" % (
    len(pmids(s[s.GeneID.isin(mapped_ids)].PubMedIDs)),
    len(pmids(s[s.GeneID.isin(set(m[m.in_primary_set == "Yes"].ctd_gene_id)) & (s.Organism == MOUSE)].PubMedIDs))))
open(os.path.join(OUT, "comparison_with_frozen_S1.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
