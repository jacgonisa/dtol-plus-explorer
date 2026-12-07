#!/usr/bin/env python3
"""Collect every genome under discussion into site/data.json for the explorer page:
the 97 candidates, the 10 downsampled gymnosperms and the 120 class gap-fillers.
Scores are computed in the browser (thresholds are adjustable there)."""
import csv, json, math, os, re
import pandas as pd
S = os.path.dirname(os.path.abspath(__file__)); D = os.path.dirname(S)

# host-associated lifestyles (curated from the literature; low BUSCO often reflects genome reduction, not assembly quality)
HOST = {
 # parasites / pathogens
 "Giardia": "parasite", "Spironucleus": "parasite", "Trichomonas": "parasite", "Tritrichomonas": "parasite",
 "Entamoeba": "parasite", "Perkinsus": "parasite", "Plasmodiophora": "parasite", "Rozella": "parasite",
 "Batrachochytrium": "parasite", "Amoeboaphelidium": "parasite", "Piptocephalis": "parasite", "Paraphysoderma": "parasite",
 "Anthracocystis": "parasite", "Echinococcus": "parasite", "Schistosoma": "parasite", "Gyrodactylus": "parasite",
 "Trichuris": "parasite", "Neoechinorhynchus": "parasite", "Echinorhynchus": "parasite", "Raillietiella": "parasite",
 "Gordionus": "parasite", "Nectonema": "parasite", "Pneumocystis": "parasite", "Puccinia": "parasite",
 "Herpomyces": "parasite", "Entomophthora": "parasite", "Caulochytrium": "parasite", "Tieghemiomyces": "parasite",
 "Olpidium": "parasite", "Amoeboradix": "parasite", "Mikrocytos": "parasite", "Margolisiella": "parasite",
 "Aphanomyces": "parasite", "Mixia": "parasite", "Savitreella": "parasite", "Dicyema": "parasite",
 "Basidiobolus": "parasite", "Hyphochytrium": "parasite",
 # symbionts / commensals
 "Rhizophagus": "symbiont", "Monocercomonoides": "symbiont", "Chromera": "symbiont", "Malassezia": "symbiont",
 "Capniomyces": "symbiont", "Piromyces": "symbiont", "Entodinium": "symbiont", "Paramoeba": "symbiont",
 "Candelaria": "symbiont (lichen)", "Sclerophora": "symbiont (lichen)", "Arthonia": "symbiont (lichen)",
 "Bifiguratus": "symbiont", "Corallochytrium": "",
}
def group_from_lineage(lin):
    n = set(x.strip() for x in str(lin).split(";"))
    if "Metazoa" in n: return "Animals"
    if "Fungi" in n: return "Fungi"
    if "Embryophyta" in n:
        for k, gname in [("Acrogymnospermae", "gymnosperms"), ("Polypodiopsida", "ferns"), ("Lycopodiopsida", "lycophytes"), ("Magnoliopsida", "angiosperm backbone")]:
            if k in n: return "Land plants: " + gname
        return "Land plants: bryophytes"
    if "Streptophyta" in n: return "Archaeplastida: streptophyte algae"
    if "Viridiplantae" in n: return "Archaeplastida: green algae"
    if n & {"Rhodophyta", "Glaucocystophyceae"}: return "Archaeplastida: red & glaucophyte"
    if n & {"Opisthokonta", "Amoebozoa", "Breviatea", "Apusozoa"}: return "Protists: Amorphea"
    if "Discoba" in n: return "Protists: Discoba"
    if "Metamonada" in n: return "Protists: Metamonada"
    if "Sar" in n: return "Protists: TSAR"
    return "Protists: other supergroups"
GORDER = ["Animals", "Fungi", "Protists: Amorphea", "Protists: Discoba", "Protists: Metamonada", "Protists: TSAR",
          "Protists: other supergroups", "Archaeplastida: red & glaucophyte", "Archaeplastida: green algae",
          "Archaeplastida: streptophyte algae", "Land plants: bryophytes", "Land plants: lycophytes", "Land plants: ferns",
          "Land plants: gymnosperms", "Land plants: angiosperm backbone"]
def host(org): return HOST.get(str(org).split()[0].strip("[]"), "")
def num(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError): return None
def txt(x): return "" if x is None or (isinstance(x, float) and math.isnan(x)) else str(x)

def busco_pick(r):
    """eukaryota C (ours or paper) if present, else the lineage-specific / paper value."""
    c = num(r.get("BUSCO_C_pct"))
    if c is not None: return c, num(r.get("BUSCO_D_pct")), txt(r.get("BUSCO_lineage"))
    c = num(r.get("BUSCO2_C_pct"))
    if c is not None: return c, num(r.get("BUSCO2_D_pct")), txt(r.get("BUSCO2_lineage"))
    return None, None, ""

recs = []
xl = os.path.join(D, "to_add_candidates.xlsx")
for sheet, setname in [("Ian+Jacob_candidates", "candidate"), ("gymnosperms_downsampled", "downsampled gymnosperm")]:
    df = pd.read_excel(xl, sheet_name=sheet)
    df = df[df.source.isin(["Ian_to_add", "Jacob"])]
    for _, r in df.iterrows():
        r = r.to_dict(); c, d, bl = busco_pick(r)
        recs.append(dict(set=setname, source=r["source"], group=txt(r["group"]), lineage=txt(r["lineage"]),
                         cls=txt(r.get("NCBI_class")), order=txt(r.get("NCBI_order")), family=txt(r.get("NCBI_family")),
                         organism=txt(r["organism"]), accession=txt(r["accession"]), url=txt(r["url"]), data_source=txt(r["data_source"]),
                         level=txt(r["level"]), read_type=txt(r["read_type"]), tech=txt(r["sequencing_tech"]),
                         size_mb=num(r["total_length_Mb"]), n50_kb=num(r["contig_N50_kb"]), aun_kb=num(r["contig_auN_kb"]),
                         scaf_n50_kb=num(r["scaffold_N50_kb"]), busco_c=c, busco_d=d, busco_lineage=bl,
                         sole=txt(r.get("sole_lineage_rep")), host=host(r["organism"]),
                         note=txt(r.get("downsample_reason")) or txt(r["note"]), caveat=txt(r["exception_note"]),
                         gpu_h=num(r["est_Helixer_GPU_h"]), citation=txt(r["citation"])))
gf = pd.read_csv(os.path.join(D, "class_gap_fillers.tsv"), sep="\t")
for _, r in gf.iterrows():
    r = r.to_dict()
    recs.append(dict(set="class gap-filler", source="Jacob", group=group_from_lineage(r["ncbi_lineage"]), lineage=f"{txt(r['phylum'])}: {r['class']}",
                     cls=r["class"], order="", family="", organism=r["organism"], accession=r["accession"],
                     url=f"https://www.ncbi.nlm.nih.gov/datasets/genome/{r['accession']}/", data_source="NCBI",
                     level=r["level"], read_type=r["read_type"], tech=txt(r["sequencing_tech"]), size_mb=num(r["total_length_Mb"]),
                     n50_kb=num(r["contig_N50_kb"]), aun_kb=None, scaf_n50_kb=num(r["scaffold_N50_kb"]),
                     busco_c=num(r["NCBI_annotation_BUSCO_C"]) * 100 if num(r["NCBI_annotation_BUSCO_C"]) is not None and num(r["NCBI_annotation_BUSCO_C"]) <= 1 else num(r["NCBI_annotation_BUSCO_C"]),
                     busco_d=None, busco_lineage=(txt(r["NCBI_annotation_BUSCO_lineage"]) + " (NCBI annotation, proteins)") if txt(r["NCBI_annotation_BUSCO_lineage"]) else "",
                     sole=f"only genome of class {r['class']}", host=host(r["organism"]), note=txt(r.get("note")),
                     caveat=txt(r["QC_flags"]), gpu_h=num(r["est_Helixer_GPU_h"]), citation=""))
for x in recs:
    if x["url"] and not x["url"].startswith("http"):
        m = re.search(r"https?://\S+", x["url"]); x["url"] = m.group(0).rstrip(").,;") if m else ""
import datetime
meta = dict(groups=GORDER, built=datetime.date.today().isoformat(), n=len(recs), sets={s: sum(1 for x in recs if x["set"] == s) for s in ["candidate", "downsampled gymnosperm", "class gap-filler"]})
json.dump(dict(meta=meta, genomes=recs), open(os.path.join(S, "data.json"), "w"), indent=0, allow_nan=False)
print(meta, "host-associated:", sum(1 for x in recs if x["host"]))
