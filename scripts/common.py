"""Shared paths and helpers."""
import os, gzip
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
RAW = os.path.join(ROOT, "data_raw")
INP = os.path.join(ROOT, "inputs")
OUT = os.path.join(ROOT, "outputs")
os.makedirs(OUT, exist_ok=True)

CHEM_ID = "D000068677"          # MeSH: sildenafil citrate
MOUSE = "Mus musculus"
CTD_COLS = ["ChemicalName", "ChemicalID", "CasRN", "GeneSymbol", "GeneID", "GeneForms",
            "Organism", "OrganismID", "Interaction", "InteractionActions", "PubMedIDs"]

# Rodent-specific identifiers that were mapped by hand to their human orthologs
# (stated in the Methods). Everything else is mapped through the NCBI human gene_info file.
RODENT_TO_HUMAN = {"INS1": "INS", "IL4RA": "IL4R", "AGTR1B": "AGTR1", "TXN1": "TXN"}

def read_ctd_ixns():
    return pd.read_csv(os.path.join(RAW, "CTD_chem_gene_ixns.csv.gz"), comment="#",
                       names=CTD_COLS, dtype=str, compression="gzip")

def read_human_gene_info():
    gi = pd.read_csv(os.path.join(RAW, "Homo_sapiens.gene_info.gz"), sep="\t", dtype=str,
                     compression="gzip", usecols=["#tax_id", "GeneID", "Symbol", "Synonyms", "type_of_gene"])
    return gi[gi["#tax_id"] == "9606"]

def read_frozen_table_s1():
    """Supplementary Table S1 as archived with the manuscript (header on the second row)."""
    t = pd.read_excel(os.path.join(INP, "Supplementary_Table_S1_genes_CTD.xlsx"), sheet_name="Table S1", header=1, dtype=str)
    return t
