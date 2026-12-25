"""
parse_logs.py -- Parse the 300 AutoDock Vina log files into per-compound scores.

Reads every *.log in out_bche/ and out_ache/, extracts the run settings and the
mode table, verifies that settings are identical within each enzyme arm, and
writes the per-compound score tables used by analyse.py.

Outputs (to data/):
    vina_runs_raw.csv        one row per run (300 rows): all settings + all modes
    bche_results.csv         per-compound BChE score + activity annotation
    ache_results.csv         per-compound AChE score + activity annotation
    selectivity_results.csv  per-compound score(BChE), score(AChE), dScore

Usage:  python scripts/parse_logs.py
"""

import csv
import os
import re
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")

# Compound excluded from all analyses: prepare_ligand4.py kept the iodide
# counterion and discarded the 22-heavy-atom cation. See Methods.
EXCLUDED = {"CHEMBL1242180"}

RE_RECEPTOR = re.compile(r"^Rigid receptor:\s*(\S+)", re.M)
RE_LIGAND = re.compile(r"^Ligand:\s*(.+?)\s*$", re.M)
RE_CENTER = re.compile(r"^Grid center:\s*X\s*(\S+)\s*Y\s*(\S+)\s*Z\s*(\S+)", re.M)
RE_SIZE = re.compile(r"^Grid size\s*:\s*X\s*(\S+)\s*Y\s*(\S+)\s*Z\s*(\S+)", re.M)
RE_SPACE = re.compile(r"^Grid space\s*:\s*(\S+)", re.M)
RE_EXH = re.compile(r"^Exhaustiveness:\s*(\S+)", re.M)
RE_SEED = re.compile(r"random seed:\s*(-?\d+)")
RE_MODE = re.compile(r"^\s*(\d+)\s+(-?\d+\.?\d*)\s+(\S+)\s+(\S+)\s*$", re.M)


def parse_log(path):
    """Parse one Vina log. Returns a dict, or None if the log is a stub."""
    with open(path, "r", errors="replace") as fh:
        text = fh.read()

    if len(text.strip()) < 200:
        return None  # 22-byte stub log, records nothing

    rec = {}
    m = RE_RECEPTOR.search(text)
    rec["receptor"] = os.path.basename(m.group(1)) if m else None
    m = RE_LIGAND.search(text)
    rec["ligand_path"] = m.group(1) if m else None

    m = RE_CENTER.search(text)
    if m:
        rec["center_x"], rec["center_y"], rec["center_z"] = (float(g) for g in m.groups())
    m = RE_SIZE.search(text)
    if m:
        rec["size_x"], rec["size_y"], rec["size_z"] = (float(g) for g in m.groups())
    m = RE_SPACE.search(text)
    rec["spacing"] = float(m.group(1)) if m else None
    m = RE_EXH.search(text)
    rec["exhaustiveness"] = int(float(m.group(1))) if m else None

    # Vina 1.2.x DOES echo the seed in stdout: "Performing docking (random seed: N)".
    m = RE_SEED.search(text)
    rec["seed"] = int(m.group(1)) if m else None

    # Mode table. Take only the block after the header to avoid matching
    # anything in the citation banner.
    tail = text.split("-----+------------+----------+----------")[-1]
    modes = []
    for mm in RE_MODE.finditer(tail):
        idx, aff = int(mm.group(1)), float(mm.group(2))
        modes.append((idx, aff))
    modes.sort()
    rec["n_modes"] = len(modes)
    rec["score"] = modes[0][1] if modes else None
    rec["all_modes"] = ";".join("%.3f" % a for _, a in modes)
    return rec


def settings_signature(rec):
    """The tuple that must be identical across every run within an arm."""
    return (
        rec["receptor"],
        rec["center_x"], rec["center_y"], rec["center_z"],
        rec["size_x"], rec["size_y"], rec["size_z"],
        rec["spacing"], rec["exhaustiveness"], rec["seed"],
    )


def load_arm(dirname, enzyme):
    d = os.path.join(ROOT, dirname)
    if not os.path.isdir(d):
        sys.exit("missing directory: %s" % d)
    rows = []
    stubs = []
    for fn in sorted(os.listdir(d)):
        if not fn.endswith(".log"):
            continue
        cid = fn[:-4]
        rec = parse_log(os.path.join(d, fn))
        if rec is None:
            stubs.append(cid)
            continue
        rec["molecule_chembl_id"] = cid
        rec["enzyme"] = enzyme
        rows.append(rec)
    return rows, stubs


def load_activity():
    """Read pIC50 / stratum / property columns from docking_set_final.csv."""
    path = os.path.join(ROOT, "docking_set_final.csv")
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            out[r["molecule_chembl_id"]] = r
    return out


def main():
    os.makedirs(DATA, exist_ok=True)

    bche, bche_stubs = load_arm("out_bche", "BChE")
    ache, ache_stubs = load_arm("out_ache", "AChE")
    print("parsed: BChE %d runs (%d stubs), AChE %d runs (%d stubs)"
          % (len(bche), len(bche_stubs), len(ache), len(ache_stubs)))

    # --- settings audit -------------------------------------------------
    sigs = defaultdict(int)
    for rec in bche + ache:
        sigs[settings_signature(rec)] += 1
    print("\ndistinct settings signatures across all %d runs: %d"
          % (len(bche) + len(ache), len(sigs)))
    for sig, n in sorted(sigs.items(), key=lambda kv: -kv[1]):
        print("  n=%-4d receptor=%-28s centre=(%.3f, %.3f, %.3f) "
              "box=%gx%gx%g spacing=%g exh=%s seed=%s"
              % (n, sig[0], sig[1], sig[2], sig[3],
                 sig[4], sig[5], sig[6], sig[7], sig[8], sig[9]))

    mode_counts = defaultdict(int)
    for rec in bche + ache:
        mode_counts[rec["n_modes"]] += 1
    print("\nmodes returned: " + ", ".join(
        "%d modes x %d runs" % (k, v) for k, v in sorted(mode_counts.items(), reverse=True)))

    # --- raw dump -------------------------------------------------------
    cols = ["molecule_chembl_id", "enzyme", "receptor", "center_x", "center_y",
            "center_z", "size_x", "size_y", "size_z", "spacing",
            "exhaustiveness", "seed", "n_modes", "score", "all_modes"]
    with open(os.path.join(DATA, "vina_runs_raw.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for rec in sorted(bche + ache, key=lambda r: (r["enzyme"], r["molecule_chembl_id"])):
            w.writerow(rec)

    # --- per-compound tables --------------------------------------------
    act = load_activity()
    sb = {r["molecule_chembl_id"]: r["score"] for r in bche}
    sa = {r["molecule_chembl_id"]: r["score"] for r in ache}

    docked = sorted(set(sb) & set(sa))
    analysed = [c for c in docked if c not in EXCLUDED]
    print("\ndocked in both arms: %d" % len(docked))
    print("analysable after excluding %s: %d" % (sorted(EXCLUDED), len(analysed)))

    missing = [c for c in analysed if c not in act]
    if missing:
        print("WARNING: no activity record for %d compounds: %s" % (len(missing), missing[:5]))

    prop = ["pIC50_BChE", "pIC50_AChE", "selectivity_log", "stratum", "MW",
            "rot_bonds", "formal_charge", "longest_dim_A", "smiles_pH74"]

    def write(path, extra_cols, rowfn):
        with open(os.path.join(DATA, path), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["molecule_chembl_id"] + extra_cols + prop)
            for cid in analysed:
                a = act.get(cid, {})
                w.writerow([cid] + rowfn(cid) + [a.get(k, "") for k in prop])

    write("bche_results.csv", ["score_BChE"], lambda c: ["%.3f" % sb[c]])
    write("ache_results.csv", ["score_AChE"], lambda c: ["%.3f" % sa[c]])
    write("selectivity_results.csv", ["score_BChE", "score_AChE", "dScore"],
          lambda c: ["%.3f" % sb[c], "%.3f" % sa[c], "%.3f" % (sb[c] - sa[c])])

    print("\nwrote vina_runs_raw.csv, bche_results.csv, ache_results.csv, "
          "selectivity_results.csv to %s" % DATA)


if __name__ == "__main__":
    main()
