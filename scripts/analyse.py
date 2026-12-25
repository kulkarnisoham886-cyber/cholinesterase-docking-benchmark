"""
analyse.py -- Reproduce every statistic reported in the manuscript Results.

Reads data/selectivity_results.csv (from parse_logs.py) and, if present,
data/core_set.csv (from curate_chembl.py, needed only for the reweighting
analysis). Prints a labelled report; every line is a number that appears in
the manuscript, so the two can be compared directly.

Usage:  python scripts/analyse.py
"""

import csv
import math
import os
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")

N_BOOT = 5000          # bootstrap resamples, as stated in Methods
N_DRAWS = 200000       # six-compound resampling draws, as stated in Methods
CALIB_N = 6
SEED = 20261215        # fixed so this report is reproducible

STRATA = ["BChE>=10x", "BChE 3-10x", "within 3x", "AChE 3-10x", "AChE>=10x"]


# ---------------------------------------------------------------- helpers

def spearman(x, y):
    return stats.spearmanr(x, y).statistic


def partial_spearman(x, y, z):
    """First-order partial correlation of x,y controlling z, on Spearman rs."""
    rxy, rxz, ryz = spearman(x, y), spearman(x, z), spearman(y, z)
    denom = math.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    return (rxy - rxz * ryz) / denom if denom else float("nan")


def boot_ci(fn, n, rng, n_boot=N_BOOT, lo=2.5, hi=97.5):
    """Percentile bootstrap over resamples of compounds (paired, by index)."""
    vals = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        vals[b] = fn(idx)
    return np.percentile(vals, lo), np.percentile(vals, hi), vals


def auc_from(delta_b, delta_a):
    """P(BChE-selective ranked below AChE-selective by dScore), ties half.

    A perfect predictor gives dScore more negative for BChE-selective
    compounds, so correct ordering is delta_b < delta_a.
    """
    diff = delta_b[:, None] - delta_a[None, :]
    return float((np.sum(diff < 0) + 0.5 * np.sum(diff == 0)) / diff.size)


def fmt(v, nd=3):
    return ("%+.*f" % (nd, v)) if v >= 0 else ("%.*f" % (nd, v))


def head(title):
    print("\n" + "=" * 72)
    print(title)
    print("=" * 72)


# ---------------------------------------------------------------- load

def load():
    path = os.path.join(DATA, "selectivity_results.csv")
    if not os.path.exists(path):
        sys.exit("run scripts/parse_logs.py first (missing %s)" % path)
    rows = list(csv.DictReader(open(path, newline="")))
    d = {}
    d["cid"] = np.array([r["molecule_chembl_id"] for r in rows])
    for k, col in [("sb", "score_BChE"), ("sa", "score_AChE"), ("ds", "dScore"),
                   ("pb", "pIC50_BChE"), ("pa", "pIC50_AChE"),
                   ("sel", "selectivity_log"), ("mw", "MW"),
                   ("rot", "rot_bonds"), ("chg", "formal_charge"),
                   ("dim", "longest_dim_A")]:
        d[k] = np.array([float(r[col]) for r in rows])
    d["stratum"] = np.array([r["stratum"] for r in rows])
    d["smiles"] = np.array([r["smiles_pH74"] for r in rows])
    return d


def rdkit_props(smiles):
    """cLogP, TPSA, HBD, largest-fragment MW, n components."""
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        return None
    out = {k: [] for k in ["clogp", "tpsa", "hbd", "mw_frag", "ncomp"]}
    for smi in smiles:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            for k in out:
                out[k].append(float("nan"))
            continue
        frags = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=False)
        big = max(frags, key=lambda f: Descriptors.MolWt(f))
        out["clogp"].append(Crippen.MolLogP(m))
        out["tpsa"].append(rdMolDescriptors.CalcTPSA(m))
        out["hbd"].append(rdMolDescriptors.CalcNumHBD(m))
        out["mw_frag"].append(Descriptors.MolWt(big))
        out["ncomp"].append(len(frags))
    return {k: np.array(v) for k, v in out.items()}


# ---------------------------------------------------------------- report

def main():
    rng = np.random.default_rng(SEED)
    d = load()
    n = len(d["cid"])
    sb, sa, ds = d["sb"], d["sa"], d["ds"]
    pb, pa, sel, mw = d["pb"], d["pa"], d["sel"], d["mw"]

    print("analysable compounds: %d" % n)
    print("bootstrap resamples: %d   calibration draws: %d   seed: %d"
          % (N_BOOT, N_DRAWS, SEED))

    props = rdkit_props(d["smiles"])

    # ---------------------------------------------------- benchmark span
    head("THE DOCKED SET")
    print("pIC50 BChE range      : %.2f to %.2f  (span %.2f log units, %.0f-fold)"
          % (pb.min(), pb.max(), pb.max() - pb.min(), 10 ** (pb.max() - pb.min())))
    print("pIC50 AChE range      : %.2f to %.2f" % (pa.min(), pa.max()))
    print("log-selectivity range : %.2f to %.2f" % (sel.min(), sel.max()))
    print("BChE score span       : %.2f kcal/mol (%.3f to %.3f)"
          % (sb.max() - sb.min(), sb.min(), sb.max()))
    print("\nstratum composition:")
    for s in STRATA:
        print("  %-12s %d" % (s, int(np.sum(d["stratum"] == s))))
    print("\nformal charge: " + ", ".join(
        "%d at %+d" % (int(np.sum(d["chg"] == c)), c) for c in sorted(set(d["chg"].astype(int)))))

    head("PROPERTIES OF THE DOCKED SET (min / Q1 / median / Q3 / max)")
    table = [("Molecular weight (Da)", mw), ("Rotatable bonds", d["rot"]),
             ("Longest dimension (A)", d["dim"])]
    if props:
        table += [("cLogP (Crippen)", props["clogp"]), ("TPSA (A^2)", props["tpsa"]),
                  ("H-bond donors", props["hbd"])]
    table += [("pIC50 BChE", pb), ("pIC50 AChE", pa)]
    for name, v in table:
        q = np.percentile(v, [0, 25, 50, 75, 100])
        print("  %-22s %8.2f %8.2f %8.2f %8.2f %8.2f" % (name, *q))

    # ---------------------------------------------------- potency ranking
    head("DOCKING SCORE vs MEASURED POTENCY")
    for label, p, s in [("BChE", pb, sb), ("AChE", pa, sa)]:
        rho = spearman(p, s)
        lo, hi, _ = boot_ci(lambda i: spearman(p[i], s[i]), n, rng)
        pear = stats.pearsonr(p, s).statistic
        print("  rho(pIC50, score) %s : %s   95%% CI [%s, %s]"
              % (label, fmt(rho), fmt(lo), fmt(hi)))
        print("      Pearson r %s, variance explained %.1f%%" % (fmt(pear), 100 * pear ** 2))

    dlo, dhi, _ = boot_ci(
        lambda i: spearman(pb[i], sb[i]) - spearman(pa[i], sa[i]), n, rng)
    print("  difference rho(BChE) - rho(AChE) : %s   95%% CI [%s, %s]"
          % (fmt(spearman(pb, sb) - spearman(pa, sa)), fmt(dlo), fmt(dhi)))

    print("\n  rho(MW, score) BChE : %s" % fmt(spearman(mw, sb)))
    print("  rho(MW, score) AChE : %s" % fmt(spearman(mw, sa)))
    print("  rho(MW, pIC50 BChE) : %s" % fmt(spearman(mw, pb)))

    pbb = partial_spearman(pb, sb, mw)
    plo, phi, _ = boot_ci(lambda i: partial_spearman(pb[i], sb[i], mw[i]), n, rng)
    print("\n  partial rho(pIC50, score | MW) BChE : %s  95%% CI [%s, %s]"
          % (fmt(pbb), fmt(plo), fmt(phi)))
    print("  partial rho(pIC50, score | MW) AChE : %s"
          % fmt(partial_spearman(pa, sa, mw)))

    # ------------------------------------------------ potency extremes
    head("TWO FURTHER DESCRIPTIONS OF THE SAME FAILURE")
    k = 14
    order = np.argsort(pb)
    lowk, highk = order[:k], order[-k:]
    print("  %d most potent : mean pIC50 %.2f, mean score %.3f" % (k, pb[highk].mean(), sb[highk].mean()))
    print("  %d least potent: mean pIC50 %.2f, mean score %.3f" % (k, pb[lowk].mean(), sb[lowk].mean()))
    print("  score difference: %.2f kcal/mol" % (sb[lowk].mean() - sb[highk].mean()))

    print("\n  enrichment by ranking on score:")
    for thr in (7.0, 8.0):
        act = pb >= thr
        n_act = int(act.sum())
        top = np.argsort(sb)[:n_act]           # most negative = best
        hits = int(act[top].sum())
        prec = 100.0 * hits / n_act
        chance = 100.0 * n_act / n
        print("    pIC50 >= %.0f : %d of %d active; top %d by score contain %d"
              % (thr, n_act, n, n_act, hits))
        print("        precision %.1f%% vs %.1f%% by chance, enrichment factor %.2f"
              % (prec, chance, prec / chance))

    # ---------------------------------------------------- selectivity
    head("CROSS-ENZYME SCORE DIFFERENCE vs MEASURED SELECTIVITY")
    rho_sel = spearman(sel, ds)
    slo, shi, _ = boot_ci(lambda i: spearman(sel[i], ds[i]), n, rng)
    print("  rho(selectivity, dScore) : %s   95%% CI [%s, %s]"
          % (fmt(rho_sel), fmt(slo), fmt(shi)))
    print("  Pearson r                : %s" % fmt(stats.pearsonr(sel, ds).statistic))
    print("  rho(MW, dScore)          : %s" % fmt(spearman(mw, ds)))
    print("  dScore > 0 for %d of %d compounds" % (int(np.sum(ds > 0)), n))

    mb = d["stratum"] == "BChE>=10x"
    ma = d["stratum"] == "AChE>=10x"
    auc = auc_from(ds[mb], ds[ma])
    ib, ia = np.where(mb)[0], np.where(ma)[0]
    aucs = np.empty(N_BOOT)
    for b in range(N_BOOT):
        aucs[b] = auc_from(ds[rng.choice(ib, ib.size)], ds[rng.choice(ia, ia.size)])
    print("\n  AUC (>=10x BChE-sel vs >=10x AChE-sel) : %.3f  95%% CI [%.3f, %.3f]"
          % (auc, *np.percentile(aucs, [2.5, 97.5])))
    print("  bootstrap resamples below 0.50         : %.1f%%" % (100.0 * np.mean(aucs < 0.5)))

    print("\n  by measured stratum:")
    print("    %-12s %4s %9s %9s  %s" % ("stratum", "n", "mean dS", "median", "predicted BChE-preferring"))
    for s in STRATA:
        m = d["stratum"] == s
        print("    %-12s %4d %9s %9s  %d / %d"
              % (s, int(m.sum()), fmt(ds[m].mean()), fmt(np.median(ds[m])),
                 int(np.sum(ds[m] < 0)), int(m.sum())))
    correct = int(np.sum(ds[mb] < 0)) + int(np.sum(ds[ma] > 0))
    tot = int(mb.sum() + ma.sum())
    print("\n  sign-of-dScore classifier on the two extreme strata:")
    print("    %d of %d strongly BChE-selective called correctly" % (int(np.sum(ds[mb] < 0)), int(mb.sum())))
    print("    %d of %d strongly AChE-selective called correctly" % (int(np.sum(ds[ma] > 0)), int(ma.sum())))
    print("    overall accuracy %.1f%% (%d/%d) against 50%% by chance"
          % (100.0 * correct / tot, correct, tot))

    # ---------------------------------------------------- noise
    head("dSCORE AGAINST THE RUN-TO-RUN NOISE ESTIMATE")
    sd = 0.20
    for k_sd in (1, 2, 3):
        c = int(np.sum(np.abs(ds) <= k_sd * sd))
        print("  |dScore| within %d SD (%.2f kcal/mol): %d of %d (%.1f%%)"
              % (k_sd, k_sd * sd, c, n, 100.0 * c / n))

    # ---------------------------------------------------- sensitivity
    head("LEAVE ONE STRATUM OUT")
    print("  %-14s %5s %12s %12s" % ("removed", "n", "rho(pIC50,s)", "rho(sel,dS)"))
    print("  %-14s %5d %12s %12s" % ("none", n, fmt(spearman(pb, sb)), fmt(rho_sel)))
    for s in STRATA:
        m = d["stratum"] != s
        print("  %-14s %5d %12s %12s"
              % (s, int(m.sum()), fmt(spearman(pb[m], sb[m])), fmt(spearman(sel[m], ds[m]))))

    if props:
        head("MULTI-COMPONENT STRUCTURES")
        single = props["ncomp"] == 1
        print("  multi-component ligands in the analysed set: %d of %d"
              % (int(np.sum(~single)), n))
        over = (~single) & (np.abs(mw - props["mw_frag"]) > 0.5)
        if over.any():
            diff = (mw - props["mw_frag"])[over]
            print("  of these, %d carry the whole-species MW, overstating by "
                  "%.1f Da on average and up to %.1f Da"
                  % (int(over.sum()), diff.mean(), diff.max()))
        print("\n  %-22s %5s %10s %10s %10s %10s %10s %9s"
              % ("variant", "n", "rho(p,s)B", "rho(MW,s)B", "part|MW B",
                 "part|MW A", "rho(sel,dS)", "dS>0"))
        for label, m, mwv in [
            ("all, MW as recorded", np.ones(n, bool), mw),
            ("single-component only", single, mw),
            ("all, MW largest frag", np.ones(n, bool), props["mw_frag"]),
        ]:
            print("  %-22s %5d %10s %10s %10s %10s %10s %4d/%d"
                  % (label, int(m.sum()),
                     fmt(spearman(pb[m], sb[m])), fmt(spearman(mwv[m], sb[m])),
                     fmt(partial_spearman(pb[m], sb[m], mwv[m])),
                     fmt(partial_spearman(pa[m], sa[m], mwv[m])),
                     fmt(spearman(sel[m], ds[m])),
                     int(np.sum(ds[m] > 0)), int(m.sum())))

    # ---------------------------------------------------- reweighting
    core = os.path.join(DATA, "core_set.csv")
    head("REWEIGHTING TO THE NATURAL SELECTIVITY DISTRIBUTION")
    if not os.path.exists(core):
        print("  SKIPPED: data/core_set.csv not present (run scripts/curate_chembl.py)")
    else:
        rows = list(csv.DictReader(open(core, newline="")))
        nat = {}
        for s in STRATA:
            nat[s] = sum(1 for r in rows if r["stratum"] == s) / len(rows)
        print("  natural mix over %d matched compounds:" % len(rows))
        for s in STRATA:
            print("    %-12s %5.1f%%" % (s, 100 * nat[s]))
        w = np.array([nat[s] / max(np.sum(d["stratum"] == s), 1) for s in d["stratum"]])
        w = w / w.sum()
        rw_p = np.empty(N_BOOT)
        rw_s = np.empty(N_BOOT)
        for b in range(N_BOOT):
            idx = rng.choice(n, n, p=w)
            rw_p[b] = spearman(pb[idx], sb[idx])
            rw_s[b] = spearman(sel[idx], ds[idx])
        print("\n  rho(pIC50, score)       : %s  95%% CI [%s, %s]"
              % (fmt(np.median(rw_p)), fmt(np.percentile(rw_p, 2.5)), fmt(np.percentile(rw_p, 97.5))))
        print("  rho(selectivity, dScore): %s  95%% CI [%s, %s]"
              % (fmt(np.median(rw_s)), fmt(np.percentile(rw_s, 2.5)), fmt(np.percentile(rw_s, 97.5))))
        print("  reweighted resamples giving the correct (negative) sign: %.1f%%"
              % (100.0 * np.mean(rw_s < 0)))

    # ---------------------------------------------------- calibration
    head("A %d-COMPOUND CALIBRATION SET" % CALIB_N)
    draws = np.empty(N_DRAWS)
    for i in range(N_DRAWS):
        idx = rng.choice(n, CALIB_N, replace=False)
        draws[i] = spearman(pb[idx], sb[idx])
    pct = np.percentile(draws, [2.5, 25, 50, 75, 97.5])
    print("  true rho over all %d compounds : %s" % (n, fmt(spearman(pb, sb))))
    print("  median over %d draws          : %s" % (N_DRAWS, fmt(pct[2], 2)))
    for name, v in zip(["2.5th", "25th", "75th", "97.5th"], [pct[0], pct[1], pct[3], pct[4]]):
        print("  %-28s: %s" % (name + " percentile", fmt(v, 2)))
    print("  draws giving the wrong sign (rho > 0)      : %.1f%%" % (100.0 * np.mean(draws > 0)))
    print("  draws giving rho > +0.5 (strongly inverted): %.1f%%" % (100.0 * np.mean(draws > 0.5)))
    print("  draws giving rho < -0.5 (strongly correct) : %.1f%%" % (100.0 * np.mean(draws < -0.5)))
    print("  Monte Carlo uncertainty on a ~32%% figure   : +/-%.1f pp"
          % (100.0 * 1.96 * math.sqrt(0.317 * 0.683 / N_DRAWS)))


if __name__ == "__main__":
    main()
