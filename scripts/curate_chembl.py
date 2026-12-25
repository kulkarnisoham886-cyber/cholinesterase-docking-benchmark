"""
curate_chembl.py -- Rebuild the matched-pair benchmark from ChEMBL.

Downloads activity records for human BChE (CHEMBL1914) and human AChE
(CHEMBL220), applies the species audit, quality filters and covalent
exclusion described in Methods, aggregates by median pChEMBL, and writes the
matched-pair core set.

The raw download is cached in data/chembl_raw_activities.json so the curation
can be re-run offline and so the deposit carries the exact records used.

Outputs (to data/):
    chembl_raw_activities.json  raw API records, as retrieved
    chembl_release.txt          ChEMBL release this build used
    core_set.csv                matched-pair compounds, both enzymes
    curation_counts.txt         the attrition table

Usage:  python scripts/curate_chembl.py [--refresh]
"""

import argparse
import collections
import csv
import json
import re
import os
import statistics
import sys
import time

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")

BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGETS = {"CHEMBL1914": "BChE", "CHEMBL220": "AChE"}
PAGE = 1000

# Species audit. ChEMBL cholinesterase records include assays on non-human
# enzyme; descriptions are screened for these keywords and such records
# discarded. Descriptions stating human are kept; descriptions that state no
# species are also kept. This is a text heuristic, not a curated assignment.
#
# Matched on WORD BOUNDARIES, not as substrings: "rat" as a substring also
# matches "substrate" and "concentration", which appear in almost every
# Ellman-method assay description and would silently discard most of the
# database.
NON_HUMAN = [
    "eel", "eels", "electrophorus", "torpedo", "equine", "horse", "horses",
    "bovine", "cow", "cows", "calf", "bovis", "rat", "rats", "mouse", "mice",
    "murine", "rodent", "rodents", "rabbit", "rabbits", "dog", "dogs",
    "canine", "porcine", "pig", "pigs", "swine", "sheep", "ovine", "chicken",
    "zebrafish", "drosophila", "housefly", "musca", "aphid", "nematode",
    "feline", "monkey", "macaque", "fbs",
]
# Multi-word phrases, matched as phrases.
NON_HUMAN_PHRASES = [
    "electric ray", "electric eel", "guinea pig", "fetal bovine",
    "foetal bovine", "bovine serum", "horse serum", "equine serum",
]
HUMAN = ["human", "humans", "homo sapiens", "hbche", "hache", "hbuche",
         "h-bche", "h-ache", "rhache", "rhbche"]

# Covalent / mechanism-based exclusion. A decision about docking scope, not a
# definition of covalent inhibition: Vina models non-covalent binding only.
SMARTS_CARBAMATE = "[NX3][CX3](=[OX1])[OX2][#6]"
SMARTS_PHOSPHORUS = "[P]"

FIELDS = [
    "molecule_chembl_id", "target_chembl_id", "standard_type",
    "standard_relation", "standard_units", "standard_value",
    "pchembl_value", "data_validity_comment", "assay_type",
    "assay_description", "canonical_smiles", "assay_chembl_id",
]


# ------------------------------------------------------------------ fetch

def chembl_release():
    try:
        r = requests.get(BASE + "/status.json", timeout=60)
        r.raise_for_status()
        j = r.json()
        return j.get("chembl_db_version") or j.get("chembl_release") or "unknown"
    except Exception as e:
        return "unknown (%s)" % e


def fetch_target(target, session):
    """Page through /activity for one target."""
    out = []
    url = BASE + "/activity.json"
    params = {"target_chembl_id": target, "limit": PAGE, "offset": 0}
    while True:
        for attempt in range(5):
            try:
                r = session.get(url, params=params, timeout=180)
                r.raise_for_status()
                break
            except Exception as e:
                if attempt == 4:
                    raise
                print("    retry %d after %s" % (attempt + 1, e))
                time.sleep(5 * (attempt + 1))
        j = r.json()
        acts = j.get("activities", [])
        out.extend({k: a.get(k) for k in FIELDS} for a in acts)
        meta = j.get("page_meta", {})
        print("    %s: %d / %s" % (target, len(out), meta.get("total_count", "?")))
        if not meta.get("next"):
            break
        params["offset"] += PAGE
    return out


def download(refresh):
    cache = os.path.join(DATA, "chembl_raw_activities.json")
    if os.path.exists(cache) and not refresh:
        print("using cached download: %s" % cache)
        with open(cache) as fh:
            blob = json.load(fh)
        return blob["records"], blob.get("release", "unknown")

    rel = chembl_release()
    print("ChEMBL release: %s" % rel)
    session = requests.Session()
    session.headers["User-Agent"] = "cholinesterase-benchmark/1.0"
    records = []
    for t in TARGETS:
        print("  downloading %s (%s)" % (t, TARGETS[t]))
        records.extend(fetch_target(t, session))
    os.makedirs(DATA, exist_ok=True)
    with open(cache, "w") as fh:
        json.dump({"release": rel, "records": records}, fh)
    with open(os.path.join(DATA, "chembl_release.txt"), "w") as fh:
        fh.write(rel + "\n")
    return records, rel


# ------------------------------------------------------------------ filter

_WORD_RE = re.compile(r"\b(%s)\b" % "|".join(sorted(NON_HUMAN, key=len, reverse=True)))
_HUMAN_RE = re.compile(r"\b(%s)\b" % "|".join(sorted(HUMAN, key=len, reverse=True)))


def species_ok(desc):
    """True if the record survives the species audit.

    Explicitly human -> keep. Explicitly non-human -> discard. Species not
    stated (e.g. "BuChE (unknown origin)") -> keep, per Methods.
    """
    if not desc:
        return True                      # unstated species is kept
    d = desc.lower()
    if _HUMAN_RE.search(d):
        return True                      # explicitly human
    if _WORD_RE.search(d):
        return False                     # explicitly non-human
    if any(p in d for p in NON_HUMAN_PHRASES):
        return False
    return True                          # states no species


def quality_ok(r):
    if r.get("assay_type") != "B":
        return False
    if r.get("standard_relation") != "=":
        return False
    if r.get("standard_units") != "nM":
        return False
    if not r.get("pchembl_value"):
        return False
    if r.get("data_validity_comment"):
        return False
    if r.get("standard_type") not in ("IC50", "Ki"):
        return False
    if not r.get("canonical_smiles"):
        return False
    return True


def build_matchers():
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    return Chem.MolFromSmarts(SMARTS_CARBAMATE), Chem.MolFromSmarts(SMARTS_PHOSPHORUS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="re-download from ChEMBL")
    args = ap.parse_args()

    os.makedirs(DATA, exist_ok=True)
    records, rel = download(args.refresh)

    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    from rdkit.Chem.Scaffolds import MurckoScaffold
    RDLogger.DisableLog("rdApp.*")
    carbamate, phosphorus = build_matchers()

    counts = collections.OrderedDict()
    counts["ChEMBL activity records retrieved"] = len(records)

    kept = [r for r in records if species_ok(r.get("assay_description"))]
    counts["After species audit"] = len(kept)

    kept = [r for r in kept if quality_ok(r)]
    counts["After quality filters"] = len(kept)

    # Covalent exclusion, evaluated once per distinct structure.
    smiles_cache = {}
    excluded_covalent = set()

    def usable(smi):
        if smi in smiles_cache:
            return smiles_cache[smi]
        m = Chem.MolFromSmiles(smi)
        ok = m is not None and not (m.HasSubstructMatch(carbamate)
                                    or m.HasSubstructMatch(phosphorus))
        smiles_cache[smi] = (ok, m)
        return smiles_cache[smi]

    survivors = []
    for r in kept:
        ok, m = usable(r["canonical_smiles"])
        if ok:
            survivors.append(r)
        elif m is not None:
            excluded_covalent.add(r["molecule_chembl_id"])
    counts["After covalent exclusion (quality-filtered records)"] = len(survivors)

    # Aggregate: median pChEMBL per (compound, target, measurement type).
    agg = collections.defaultdict(list)
    smi_of = {}
    for r in survivors:
        key = (r["molecule_chembl_id"], r["target_chembl_id"], r["standard_type"])
        agg[key].append(float(r["pchembl_value"]))
        smi_of.setdefault(r["molecule_chembl_id"], r["canonical_smiles"])

    # Matched pairs on IC50 only, both enzymes, both active at 10 uM or better.
    per_cmpd = collections.defaultdict(dict)
    for (cid, tgt, typ), vals in agg.items():
        if typ != "IC50":
            continue
        per_cmpd[cid][TARGETS[tgt]] = (statistics.median(vals), len(vals))

    rows = []
    for cid, d in per_cmpd.items():
        if "BChE" not in d or "AChE" not in d:
            continue
        pb, nb = d["BChE"]
        pa, na = d["AChE"]
        if pb < 5.0 or pa < 5.0:
            continue
        smi = smi_of[cid]
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        try:
            scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=m)
        except Exception:
            scaf = ""
        sel = pb - pa
        if sel >= 1.0:
            stratum = "BChE>=10x"
        elif sel >= 0.5:
            stratum = "BChE 3-10x"
        elif sel > -0.5:
            stratum = "within 3x"
        elif sel > -1.0:
            stratum = "AChE 3-10x"
        else:
            stratum = "AChE>=10x"
        rows.append({
            "molecule_chembl_id": cid,
            "canonical_smiles": smi,
            "pIC50_BChE": "%.3f" % pb,
            "pIC50_AChE": "%.3f" % pa,
            "selectivity_log": "%.3f" % sel,
            "stratum": stratum,
            "n_BChE": nb,
            "n_AChE": na,
            "MW": "%.1f" % Descriptors.MolWt(m),
            "murcko_scaffold": scaf,
        })

    rows.sort(key=lambda r: r["molecule_chembl_id"])
    counts["Matched on both enzymes, both <= 10 uM"] = len(rows)
    counts["Distinct Murcko scaffolds"] = len({r["murcko_scaffold"] for r in rows})

    with open(os.path.join(DATA, "core_set.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    with open(os.path.join(DATA, "excluded_covalent.txt"), "w") as fh:
        fh.write("\n".join(sorted(excluded_covalent)) + "\n")

    sel_vals = [float(r["selectivity_log"]) for r in rows]
    lines = ["ChEMBL release: %s" % rel, ""]
    for k, v in counts.items():
        lines.append("%-55s %8d" % (k, v))
    lines += [
        "",
        "selectivity span: %.0f-fold AChE-selective to %.0f-fold BChE-selective"
        % (10 ** -min(sel_vals), 10 ** max(sel_vals)),
        "",
        "natural stratum distribution:",
    ]
    cnt = collections.Counter(r["stratum"] for r in rows)
    for s in ["BChE>=10x", "BChE 3-10x", "within 3x", "AChE 3-10x", "AChE>=10x"]:
        lines.append("  %-12s %5d  %5.1f%%" % (s, cnt[s], 100.0 * cnt[s] / len(rows)))
    text = "\n".join(lines)
    print("\n" + text)
    with open(os.path.join(DATA, "curation_counts.txt"), "w") as fh:
        fh.write(text + "\n")


if __name__ == "__main__":
    main()
