"""Download the public source files into data_raw/ and write a SHA-256 manifest.

The raw files are not stored in this repository; they are re-downloaded by this script.
outputs/input_manifest.tsv records size, Last-Modified header and SHA-256 of the exact files used,
so any later difference can be detected.

* Reactome release 97 is an archived release and stays available at the same address.
* CTD files are overwritten by CTD every month: the manuscript used the interaction file of
  29 September 2026; this run used the file recorded in the manifest. For sildenafil citrate the two
  files give identical results (see outputs/comparison_with_frozen_S1.txt).
"""
import hashlib, os, sys, time, io, zipfile, requests

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "data_raw")
OUT = os.path.join(HERE, "..", "outputs")
os.makedirs(RAW, exist_ok=True); os.makedirs(OUT, exist_ok=True)

FILES = {
    "CTD_chem_gene_ixns.csv.gz": "https://ctdbase.org/reports/CTD_chem_gene_ixns.csv.gz",
    "Homo_sapiens.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "ReactomePathways.gmt.zip": "https://download.reactome.org/97/ReactomePathways.gmt.zip",
}

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

rows = []
for name, url in FILES.items():
    path = os.path.join(RAW, name)
    lm = "(already downloaded)"
    if not os.path.exists(path):
        for attempt in range(5):
            try:
                with requests.get(url, stream=True, timeout=(30, 300), headers={"User-Agent": "reproducibility-script"}) as r:
                    r.raise_for_status()
                    lm = r.headers.get("Last-Modified", "")
                    expected = int(r.headers.get("Content-Length", 0))
                    with open(path + ".part", "wb") as fh:
                        for chunk in r.iter_content(1 << 20):
                            fh.write(chunk)
                if expected and os.path.getsize(path + ".part") != expected:
                    raise IOError("incomplete download")
                os.replace(path + ".part", path)
                break
            except Exception as e:
                print("retry", name, attempt + 1, str(e)[:80]); time.sleep(5)
        else:
            sys.exit("could not download " + name)
    rows.append((name, url, os.path.getsize(path), lm, sha256(path)))
    print(name, rows[-1][2], "bytes", rows[-1][4][:16])

with zipfile.ZipFile(os.path.join(RAW, "ReactomePathways.gmt.zip")) as z:
    z.extract("ReactomePathways.gmt", RAW)

with open(os.path.join(OUT, "input_manifest.tsv"), "w", encoding="utf-8") as fh:
    fh.write("file\turl\tbytes\tlast_modified\tsha256\tretrieved_utc\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\t" + time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n")
