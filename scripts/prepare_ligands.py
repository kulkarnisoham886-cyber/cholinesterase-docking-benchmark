"""
prepare_ligands.py -- Protonation rules and stratified sampling.

Two independent pieces, both documented in Methods:

  protonate(smiles)   rule-based pH 7.4 assignment (not a pH model)
  sample_subset()     stratified draw of 30 per stratum, <=2 per Murcko
                      scaffold, preferring better-measured compounds,
                      random.seed(7)

Default run verifies the protonation rules against the deposited
docking_set_final.csv, which is the check that matters: it confirms the rule
set reproduces the SMILES actually docked.

Usage:
    python scripts/prepare_ligands.py            # verify protonation
    python scripts/prepare_ligands.py --sample   # redo the stratified draw
"""

import argparse
import collections
import csv
import os
import random
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")

STRATA = ["BChE>=10x", "BChE 3-10x", "within 3x", "AChE 3-10x", "AChE>=10x"]
PER_STRATUM = 30
MAX_PER_SCAFFOLD = 2
SAMPLE_SEED = 7

CARBOXYLIC_ACID = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")


def _is_aliphatic_amine(atom):
    """The amine conditions stated in Methods, all of which must hold."""
    if atom.GetSymbol() != "N":
        return False
    if atom.GetFormalCharge() != 0:
        return False
    if atom.GetIsAromatic():
        return False
    if atom.GetHybridization() != Chem.HybridizationType.SP3:
        return False
    if atom.GetTotalDegree() > 3:
        return False
    for nb in atom.GetNeighbors():
        if nb.GetIsAromatic():
            return False
        if nb.GetSymbol() in ("O", "N", "S"):
            return False
        for bond in nb.GetBonds():
            if bond.GetBondType() != Chem.BondType.SINGLE:
                other = bond.GetOtherAtom(nb)
                if other.GetSymbol() in ("O", "N", "S"):
                    return False
    return True


def protonate(smiles):
    """Assign a pH 7.4 protonation state by rule. Returns a SMILES string.

    Carboxylic acids are deprotonated; qualifying aliphatic amines are
    protonated. A molecule matching neither is returned unchanged. If the
    modified structure fails sanitisation it is returned in its original
    form rather than dropped.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    rw = Chem.RWMol(mol)
    changed = False

    for match in mol.GetSubstructMatches(CARBOXYLIC_ACID):
        oh = match[2]
        a = rw.GetAtomWithIdx(oh)
        if a.GetTotalNumHs() >= 1 and a.GetFormalCharge() == 0:
            a.SetFormalCharge(-1)
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(0)
            changed = True

    for atom in mol.GetAtoms():
        if _is_aliphatic_amine(atom):
            a = rw.GetAtomWithIdx(atom.GetIdx())
            a.SetFormalCharge(+1)
            a.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
            a.SetNoImplicit(True)
            changed = True

    if not changed:
        return Chem.MolToSmiles(mol)
    out = rw.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception:
        return Chem.MolToSmiles(mol)      # keep the original form
    return Chem.MolToSmiles(out)


def verify():
    """Regenerate protonated SMILES for the docked set and compare."""
    path = os.path.join(ROOT, "docking_set_final.csv")
    rows = list(csv.DictReader(open(path, newline="")))
    core = {}
    cpath = os.path.join(DATA, "core_set.csv")
    if os.path.exists(cpath):
        core = {r["molecule_chembl_id"]: r["canonical_smiles"]
                for r in csv.DictReader(open(cpath, newline=""))}

    if not core:
        sys.exit("need data/core_set.csv (run scripts/curate_chembl.py first)")

    same = diff = absent = 0
    mismatches = []
    for r in rows:
        cid = r["molecule_chembl_id"]
        if cid not in core:
            absent += 1
            continue
        got = protonate(core[cid])
        want = r["smiles_pH74"]
        # compare canonically
        a = Chem.MolFromSmiles(got)
        b = Chem.MolFromSmiles(want)
        ca = Chem.MolToSmiles(a) if a else got
        cb = Chem.MolToSmiles(b) if b else want
        if ca == cb:
            same += 1
        else:
            diff += 1
            mismatches.append((cid, cb, ca))

    print("protonation rule check against docking_set_final.csv")
    print("  reproduced exactly : %d" % same)
    print("  differ             : %d" % diff)
    print("  not in core set    : %d" % absent)
    for cid, want, got in mismatches[:15]:
        print("\n  %s\n    deposited: %s\n    rule     : %s" % (cid, want, got))
    if diff > 15:
        print("\n  ... and %d more" % (diff - 15))

    # charge distribution, as reported in Results
    chg = collections.Counter()
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles_pH74"])
        if m:
            chg[Chem.GetFormalCharge(m)] += 1
    print("\nformal charge over the %d docked structures: %s"
          % (len(rows), ", ".join("%d at %+d" % (v, k) for k, v in sorted(chg.items()))))
    return diff == 0


def sample_subset():
    """Redo the stratified draw from the core set."""
    cpath = os.path.join(DATA, "core_set.csv")
    if not os.path.exists(cpath):
        sys.exit("need data/core_set.csv (run scripts/curate_chembl.py first)")
    rows = list(csv.DictReader(open(cpath, newline="")))

    random.seed(SAMPLE_SEED)
    picked = []
    for stratum in STRATA:
        pool = [r for r in rows if r["stratum"] == stratum]
        # Prefer compounds supported by more measurements; shuffle first so
        # that ties are broken at random under the fixed seed.
        random.shuffle(pool)
        pool.sort(key=lambda r: -(int(r["n_BChE"]) + int(r["n_AChE"])))
        used = collections.Counter()
        take = []
        for r in pool:
            s = r["murcko_scaffold"]
            if used[s] >= MAX_PER_SCAFFOLD:
                continue
            used[s] += 1
            take.append(r)
            if len(take) == PER_STRATUM:
                break
        picked.extend(take)
        print("  %-12s pool %4d -> drew %d" % (stratum, len(pool), len(take)))

    out = os.path.join(DATA, "docking_set_resampled.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) + ["smiles_pH74"])
        w.writeheader()
        for r in picked:
            r = dict(r)
            r["smiles_pH74"] = protonate(r["canonical_smiles"])
            w.writerow(r)
    print("\nwrote %s (%d compounds)" % (out, len(picked)))

    original = {r["molecule_chembl_id"]
                for r in csv.DictReader(open(os.path.join(ROOT, "docking_set_final.csv"), newline=""))}
    drawn = {r["molecule_chembl_id"] for r in picked}
    print("overlap with the docked 150: %d compounds" % len(original & drawn))
    print("NOTE: the draw is not expected to reproduce the original subset "
          "exactly.\n      The core set has grown by one ChEMBL release, which "
          "changes both the\n      pool and the order ties are broken in. The "
          "deposited docking_set_final.csv\n      remains the authoritative "
          "record of what was docked.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", action="store_true",
                    help="redo the stratified draw instead of verifying")
    args = ap.parse_args()
    if args.sample:
        sample_subset()
    else:
        verify()


if __name__ == "__main__":
    main()
