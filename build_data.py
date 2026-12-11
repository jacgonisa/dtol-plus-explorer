#!/usr/bin/env python3
"""Collect every genome under discussion into site/data.json for the explorer page:
the candidates (incl. the gymnosperms once downsampled), one duplicate assembly and the 120 class gap-fillers.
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

LQ = os.path.join(D, "local_qc")
def local_stats(key):
    f = os.path.join(LQ, "stats", f"{key}.stats.tsv")
    if not os.path.exists(f): return None
    r = next(csv.DictReader(open(f), delimiter="\t"), None)
    return r if r and r.get("contig_auN") else None
def local_busco(acc):
    f = os.path.join(LQ, "compleasm", f"{acc}.eukaryota_odb10.txt")
    if not os.path.exists(f): return None
    v = {k: float(x) for k, x in re.findall(r"^([SDFIM]):([\d.]+)%", open(f).read(), re.M)}
    if not v or v.get("M", 0) >= 100: return None      # all-missing = failed run (compleasm 0.2.7 bug), never a real 0%
    return (v["S"] + v["D"], v["D"])
GOAT = {}   # published BUSCO from GoaT (various lineages/tools): shown, never scored
_gf = os.path.join(LQ, "goat_busco.tsv")
if os.path.exists(_gf):
    for r in csv.DictReader(open(_gf), delimiter="\t"):
        if r["goat_busco_string"]: GOAT[r["accession"]] = f"{r['goat_busco_string']} ({r['goat_lineage']}, GoaT)"
def busco_pick(r):
    """eukaryota C (ours or paper) if present, else the lineage-specific / paper value."""
    c = num(r.get("BUSCO_C_pct"))
    if c is not None: return c, num(r.get("BUSCO_D_pct")), txt(r.get("BUSCO_lineage"))
    c = num(r.get("BUSCO2_C_pct"))
    if c is not None: return c, num(r.get("BUSCO2_D_pct")), txt(r.get("BUSCO2_lineage"))
    return None, None, ""

# literature-only genomes have no NCBI_class in the workbook: fill it from NCBI Taxonomy (genus -> class)
CLS_FIX = {"Ginkgo": "Ginkgoopsida", "Pinus": "Pinopsida", "Metasequoia": "Pinopsida", "Welwitschia": "Gnetopsida",
           "Huperzia": "Lycopodiopsida", "Isoetes": "Lycopodiopsida", "Selaginella": "Lycopodiopsida",
           "Alsophila": "Polypodiopsida", "Gymnosphaera": "Polypodiopsida", "Sphaeropteris": "Polypodiopsida",
           "Draparnaldia": "Chlorophyceae"}
recs = []
xl = os.path.join(D, "to_add_candidates.xlsx")
# no family/size restriction any more (Jacob, 2026-12-10): the gymnosperms once dropped by downsampling are candidates again,
# except a second assembly of a species already on the list (Cryptomeria japonica GCA_061253115.1)
CAND_ORG = set(pd.read_excel(xl, sheet_name="Ian+Jacob_candidates").organism.astype(str))
for sheet in ["Ian+Jacob_candidates", "gymnosperms_downsampled"]:
    df = pd.read_excel(xl, sheet_name=sheet)
    df = df[df.source.isin(["Ian_to_add", "Jacob"])]
    for _, r in df.iterrows():
        r = r.to_dict(); c, d, bl = busco_pick(r)
        dup = sheet == "gymnosperms_downsampled" and str(r["organism"]) in CAND_ORG
        setname = "duplicate assembly" if dup else "candidate"
        recs.append(dict(set=setname, source=r["source"], group=txt(r["group"]), lineage=txt(r["lineage"]),
                         cls=txt(r.get("NCBI_class")) or CLS_FIX.get(str(r["organism"]).split()[0], ""), order=txt(r.get("NCBI_order")), family=txt(r.get("NCBI_family")),
                         organism=txt(r["organism"]), accession=txt(r["accession"]), url=txt(r["url"]), data_source=txt(r["data_source"]),
                         level=txt(r["level"]), read_type=txt(r["read_type"]), tech=txt(r["sequencing_tech"]),
                         size_mb=num(r["total_length_Mb"]), n50_kb=num(r["contig_N50_kb"]), aun_kb=num(r["contig_auN_kb"]),
                         scaf_n50_kb=num(r["scaffold_N50_kb"]), busco_c=c, busco_d=d, busco_lineage=bl,
                         sole=txt(r.get("sole_lineage_rep")), host=host(r["organism"]),
                         note=(txt(r.get("downsample_reason")) if dup else txt(r["note"])), caveat=txt(r["exception_note"]),
                         gpu_h=num(r["est_Helixer_GPU_h"]), citation=txt(r["citation"])))
gf = pd.read_csv(os.path.join(D, "class_gap_fillers.tsv"), sep="\t")
for _, r in gf.iterrows():
    r = r.to_dict()
    recs.append(dict(set="class gap-filler", source="Jacob", group=group_from_lineage(r["ncbi_lineage"]), lineage=f"{txt(r['phylum'])}: {r['class']}",
                     cls=r["class"], order="", family="", organism=r["organism"], accession=r["accession"],
                     url=f"https://www.ncbi.nlm.nih.gov/datasets/genome/{r['accession']}/", data_source="NCBI",
                     level=r["level"], read_type=r["read_type"], tech=txt(r["sequencing_tech"]), size_mb=num(r["total_length_Mb"]),
                     n50_kb=num(r["contig_N50_kb"]), aun_kb=(round(int(local_stats(r["accession"])["contig_auN"]) / 1e3, 1) if local_stats(r["accession"]) else None),
                     scaf_n50_kb=num(r["scaffold_N50_kb"]),
                     busco_c=local_busco(r["accession"])[0] if local_busco(r["accession"]) else None,
                     busco_d=local_busco(r["accession"])[1] if local_busco(r["accession"]) else None,
                     busco_lineage="eukaryota_odb10 (compleasm, run locally)" if local_busco(r["accession"]) else "pending",
                     busco_pub=GOAT.get(r["accession"], ""),
                     sole=f"only genome of class {r['class']}", host=host(r["organism"]), note=txt(r.get("note")),
                     caveat=txt(r["QC_flags"]), gpu_h=num(r["est_Helixer_GPU_h"]), citation=""))
# alternative assemblies used by the Selection rules (long reads first, then contig N50): the re-picked gap-fillers
# (local_qc/gap_repick.json) and the best NCBI assembly of each candidate-only class (local_qc/cand_class_best.json)
_byc = {x["cls"]: x for x in recs if x["set"] == "class gap-filler"}
_byc_cand = {}
for x in recs:
    if x["set"] == "candidate" and x["cls"]: _byc_cand.setdefault(x["cls"], x)
_alts = [(a["cls"], a["new"], a["new_acc"], a["new_rt"], a["new_tech"], a["new_n50"], a["new_level"], a["new_mb"], "re-pick of the class gap-filler")
         for a in json.load(open(os.path.join(LQ, "gap_repick.json")))]
_alts += [(c, b["organism"], b["accession"], b["read_type"], b["tech"], b["n50_kb"], b["level"], b["mb"], "best NCBI assembly of a class covered only by candidates")
          for c, b in json.load(open(os.path.join(LQ, "cand_class_best.json"))).items()]
_have = {x["accession"] for x in recs}
for cl, org, acc, rt, tech, n50, lvl, mb, why in _alts:
    if acc in _have: continue
    _have.add(acc); base = _byc.get(cl) or _byc_cand.get(cl) or {}
    st, lb = local_stats(acc), local_busco(acc)
    recs.append(dict(set="alternative assembly", source="Jacob", group=base.get("group", ""), lineage=base.get("lineage", cl), cls=cl,
                     order="", family="", organism=org, accession=acc, url=f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/",
                     data_source="NCBI", level=lvl, read_type=rt, tech=tech or "", size_mb=num(mb), n50_kb=num(n50),
                     aun_kb=round(int(st["contig_auN"]) / 1e3, 1) if st else None, scaf_n50_kb=None,
                     busco_c=lb[0] if lb else None, busco_d=lb[1] if lb else None,
                     busco_lineage="eukaryota_odb10 (compleasm, run locally)" if lb else "", busco_pub=GOAT.get(acc, ""),
                     sole="", host=host(org) or base.get("host", ""), note=why, caveat="", gpu_h=None, citation=""))
# read type corrected from SRA run records / assembler (see read_type_evidence.tsv)
_rf = os.path.join(D, "read_type_evidence.tsv")
RT_FIX = {r["accession"]: r for r in csv.DictReader(open(_rf), delimiter="\t")} if os.path.exists(_rf) else {}
for x in recs:
    fx = RT_FIX.get(x["accession"])
    x["rt_evidence"] = fx["evidence"] if fx else ""
    if fx and fx["was"] != fx["now"]: x["read_type"] = fx["now"]; x["rt_evidence"] += f" (NCBI field suggested {fx['was']})"
# ---------------- addition rounds ----------------
ROUND = {"Ian_to_add": "1 · Ian", "Jacob": "2 · Jacob"}
for x in recs:
    x["round"] = "3 · Gap-filling" if x["set"] == "class gap-filler" else ("dropped (second assembly of the same species)" if x["set"] == "duplicate assembly" else "alternative (Selection rules)" if x["set"] == "alternative assembly" else ROUND[x["source"]])
def dscore(x):   # default thresholds: contig N50 >= 1 Mb, BUSCO >= 80%, HiFi/ONT/PacBio-unrecorded, auN >= 1 Mb
    lr = bool(re.search(r"HiFi|ONT|PacBio \(unresolved", x["read_type"] or ""))
    return sum([(x["n50_kb"] or 0) >= 1000, (x["busco_c"] or 0) >= 80, lr, (x["aun_kb"] or 0) >= 1000])
cand = pd.read_excel(xl, sheet_name="Ian+Jacob_candidates")
ndtol = {str(o): (int(n) if num(n) is not None else 0) for o, n in zip(cand.organism, cand["n_DTOL+_same_family"])}
for x in recs:
    x["family_key"] = re.sub(r"\s*\(.*\)$", "", x["family"] or x["order"] or "")
    x["redundant"] = ""
# no redundancy removal: every hand-picked genome stays (Jacob, 2026-12-10)
for x in recs:
    if x["url"] and not x["url"].startswith("http"):
        m = re.search(r"https?://\S+", x["url"]); x["url"] = m.group(0).rstrip(").,;") if m else ""
import datetime
plan = []
for rd in ["1 · Ian", "2 · Jacob", "3 · Gap-filling"]:
    xs = [x for x in recs if x["round"] == rd]; kept = [x for x in xs if not x["redundant"]]
    plan.append(dict(round=rd, proposed=len(xs), redundant=len(xs) - len(kept), kept=len(kept),
                     score4=sum(dscore(x) == 4 for x in kept), score3=sum(dscore(x) == 3 for x in kept)))
meta = dict(plan=plan, groups=GORDER, built=datetime.date.today().isoformat(), n=len(recs), sets={s: sum(1 for x in recs if x["set"] == s) for s in ["candidate", "duplicate assembly", "class gap-filler", "alternative assembly"]})
for x in recs:
    x.pop("gpu_h", None)   # compute cost is not the concern on the site (the final pangenome run is)
    for k in ("caveat", "note"):
        if x.get(k):
            x[k] = re.sub(r"\s*\(Helixer cost\)", "", x[k]).replace("Cheaper alternative", "Smaller alternative") \
                   .replace("so a cheap second fern clade", "a second fern clade")
json.dump(dict(meta=meta, genomes=recs), open(os.path.join(S, "data.json"), "w"), indent=0, allow_nan=False)
print(meta, "host-associated:", sum(1 for x in recs if x["host"]))
