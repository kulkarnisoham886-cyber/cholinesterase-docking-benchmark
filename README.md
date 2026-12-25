# A matched-pair cholinesterase docking benchmark

**Does AutoDock Vina's score tell you which cholinesterase inhibitors are potent, or which enzyme they prefer? Across 149 compounds measured against both human enzymes: no, and no.**

This repository holds the full study — the curation pipeline, the 300 docking
runs, every log and pose, the statistics, and the figures. Everything needed to
reproduce every number is here, and the scripts rebuild the benchmark from
ChEMBL on a clean machine.

[![Data: CC BY-SA 3.0](https://img.shields.io/badge/data-CC%20BY--SA%203.0-blue.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25385582-blue.svg)](https://doi.org/10.5281/zenodo.25385582)

---

## The question

Butyrylcholinesterase (BChE) matters in late Alzheimer's disease. In a healthy
brain acetylcholinesterase (AChE) does most of the work of breaking down
acetylcholine, but as the disease advances AChE activity falls while BChE
activity rises, until BChE is carrying much of the load. That makes
BChE-selective inhibition an attractive target, and it makes *selectivity*
between the two enzymes a design goal rather than an afterthought.

Molecular docking is the standard first filter for finding such compounds. It
poses a molecule in a binding site and returns a score in kcal/mol. The
universal, usually unstated assumption is that a better score means a better
compound — and when two enzymes are docked, that the score difference tracks
which enzyme the compound prefers.

This project tests that assumption directly, on real measured data.

## The design

The hard part of this question is the control. A compound can score well
against BChE for reasons that have nothing to do with BChE — above all because
it is large, since Vina's score grows with buried surface area. So the
benchmark is built on **matched pairs**: compounds with measured IC₅₀ values
against *both* human enzymes, from the same curated source, so that every
compound is its own control for size, shape and chemistry.

```
28,501  ChEMBL_37 activity records retrieved
28,311  after species audit (human only)
12,383  after quality filters
10,480  after excluding covalent inhibitors (carbamates, organophosphates)
 1,423  matched on BOTH enzymes, both IC50 <= 10 uM   <- the core set
          764 distinct Murcko scaffolds
          selectivity span: 70,795x AChE-selective to 6,607x BChE-selective
   150  stratified random draw, docked against both enzymes
   149  analysed (one failed ligand preparation)
```

The 150 were drawn across five selectivity strata (strongly BChE-selective,
mildly BChE-selective, non-selective, mildly AChE-selective, strongly
AChE-selective) so the set spans the whole selectivity range rather than
whatever the literature happens to be enriched in.

Targets: human BChE (PDB **4BDS**) and human AChE (PDB **7XN1**). Docking with
**AutoDock Vina 1.2.7**, fixed box and seed, 300 runs in total.

## The result

### Score does not rank potency

![Vina score against measured potency for both enzymes](figures/fig1_score_vs_potency.png)

*Vina score against measured potency, for butyrylcholinesterase (a) and
acetylcholinesterase (b). Each point is one of the 149 compounds; open circles
are the 16 multi-component structures whose counterions were not stripped. The
grey line is the fit. Potency spans more than five orders of magnitude from
left to right, and the scores do not follow it.*

Spearman ρ between measured pIC₅₀ and Vina score, across 149 compounds:

| Enzyme | ρ (pIC₅₀, score) | 95% CI | Variance explained |
|---|---|---|---|
| BChE | **−0.235** | [−0.384, −0.074] | 3.6% |
| AChE | **−0.102** | [−0.263, +0.061] | 2.3% |

*(Vina scores are negative, so a negative ρ is the direction you want — a
better, more negative score going with higher potency. The magnitudes are what
matter here, and they are small.)*

Then control for molecular weight with a first-order partial correlation, and
almost all of even that disappears:

| Enzyme | partial ρ (pIC₅₀, score \| MW) |
|---|---|
| BChE | **−0.099** |
| AChE | **−0.002** |

For comparison, the correlation between score and molecular weight alone is
**−0.539** (BChE) and **−0.549** (AChE). The score is substantially a measure
of how big the molecule is.

Put another way: the 14 most potent compounds in the set average pIC₅₀ 9.18;
the 14 least potent average 5.15 — four orders of magnitude apart in measured
potency. Their mean Vina scores differ by **0.37 kcal/mol**.

### Score difference does not predict selectivity

![Cross-enzyme score difference against measured selectivity](figures/fig2_selectivity.png)

*The cross-enzyme score difference against measured selectivity. If the score
difference worked, points would climb from bottom-left to top-right. Instead
they sit almost entirely above the zero line at every measured selectivity —
the score prefers BChE for nearly every compound, including the ones measured
as strongly AChE-selective.*

The cross-enzyme score difference ΔScore versus measured log-selectivity:
ρ = **+0.146**, CI [−0.009, +0.291].

Worse, the score is systematically biased: **135 of 149** compounds score
better against BChE, regardless of which enzyme they actually prefer. As a
classifier on the two extreme strata it is worse than a coin flip —
**46.7% accuracy**, and an AUC of **0.388** (below 0.5 in 92.9% of bootstrap
resamples).

### Why small validation sets mislead

![Distribution of Spearman rho from 6-compound calibration sets](figures/fig3_calibration_size-v1.png)

*What a 6-compound calibration set can show. Each draw is a random 6 of the
149; the blue line is the true value over all 149. The spread covers almost
the whole possible range, and the shaded region — about a third of all draws —
gets the sign backwards. (The figure reads 31.7% from an earlier Monte Carlo
draw; the current run gives 31.8%, and the Monte Carlo uncertainty on that
figure is ±0.2 percentage points.)*

The common practice is to validate a docking protocol on a handful of known
actives. Drawing 6 compounds at random from this set, 200,000 times, and
computing ρ each time:

- median ρ: −0.26 (close to the true −0.235)
- but the 95% interval runs from **−0.89 to +0.66**
- **31.8%** of draws give the *wrong sign* entirely
- 6.1% give ρ > +0.5 — strongly inverted, and would look like a confident result

A six-compound calibration tells you almost nothing, and has about a one-in-three
chance of actively misleading you.

## What this does and does not claim

It **does** claim: for these two targets, this scoring function, and this
compound set, Vina's score does not usefully rank potency or selectivity, and
most of its apparent signal is molecular size.

It does **not** claim docking is useless. Docking's job is pose prediction and
hit enrichment, and the enrichment here is real if modest (EF 1.33 at
pIC₅₀ ≥ 7). The target is the specific, widespread practice of reading the
score as a potency or selectivity estimate.

Honest limitations, all quantified in the paper: a single scoring function;
one compound subset; 16 of the 149 ligands are multi-component structures
whose recorded MW is that of the whole species (shown not to change any
conclusion); and the run-to-run noise estimate rests on a small seed study.

## Repository layout

| Path | Contents |
|---|---|
| `data/core_set.csv` | 1,423 matched-pair compounds: pIC₅₀ against both enzymes, log-selectivity, stratum, Murcko scaffold, measurement counts |
| `data/docking_set_final.csv` | the 150 docked compounds, protonated SMILES, computed properties |
| `data/bche_results.csv`, `data/ache_results.csv` | per-compound Vina score, one file per enzyme |
| `data/selectivity_results.csv` | score(BChE), score(AChE) and ΔScore per compound |
| `data/vina_runs_raw.csv` | one row per docking run (300): box centre and size, spacing, exhaustiveness, seed, every returned mode |
| `data/chembl_raw_activities.json` | the 28,501 ChEMBL_37 records as retrieved, so curation runs offline against the exact input |
| `data/curation_counts.txt` | the attrition table and natural stratum distribution |
| `data/analysis_report.txt` | every statistic in the Results, regenerated |
| `logs/bche/`, `logs/ache/` | the 300 AutoDock Vina log files |
| `poses/bche/`, `poses/ache/` | the 300 output PDBQT files, every mode for every ligand — ready for rescoring with another function |
| `receptors/` | prepared PDBQT receptors and co-crystal reference ligands |
| `batch/` | batch scripts carrying box parameters and seed |
| `scripts/` | the pipeline |
| `figures/` | Figures 1–3 |
| `paper/manuscript.pdf` | the full write-up, with complete Methods |
| `docs/VERIFICATION.md` | record of an independent rebuild of the pipeline from the Methods alone, and the checks it passed |

## Reproducing the results

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt      # Windows
# .venv/bin/pip install -r requirements.txt        # macOS / Linux

python scripts/curate_chembl.py     # rebuild core_set.csv from ChEMBL
python scripts/parse_logs.py        # parse the 300 logs into the results CSVs
python scripts/analyse.py           # recompute every Results statistic
python scripts/prepare_ligands.py   # verify the protonation rules
```

Python 3.12. `curate_chembl.py` uses the cached download in `data/` by default;
pass `--refresh` to fetch a current ChEMBL release instead — note that a later
release gives slightly different totals, as `docs/VERIFICATION.md` records.

Re-running the docking itself needs AutoDock Vina 1.2.7 and MGLTools; the
batch scripts in `batch/` carry the exact parameters. The deposited logs and
poses mean you do not have to.

## Two things to know before reusing this

**The species audit is a text heuristic.** Its keywords are matched on *word
boundaries*. This matters more than it looks: matching `rat` as a substring
also matches *substrate* and *concentration*, which appear in nearly every
Ellman-method assay description, and would silently discard most of the
database.

**Sixteen of the 149 analysed ligands are multi-component structures** whose
counterions were present during docking, and whose recorded molecular weight is
that of the whole species. The analysis shows no conclusion depends on this,
but anyone building on the ligand files should re-prepare those 16 as parent
structures.

## Open directions

The poses are deposited precisely so these are cheap for anyone to do:

- **Rescore with another function.** Vinardo, AutoDock4 or a CNN scorer, run
  over `poses/` — does the null result hold, or is it specific to Vina's
  function?
- **A second independent subset.** `data/docking_set_resampled.csv` is an
  independent stratified draw of 150 from the rebuilt core set (68 overlap the
  docked set), ready to dock.
- **Re-prepare the 16 multi-component ligands** as parent structures.
- **Run-to-run variance** over more compounds and seeds, to tighten the noise
  estimate.

## Citation

> Kulkarni, S. S. *A matched-pair benchmark of human cholinesterase inhibitors
> for assessing docking scoring functions.* Zenodo, 2026.
> https://doi.org/10.5281/zenodo.25385582

Cite the version DOI so the files you cite are the exact snapshot the results
came from.

## Licence

Data derived from ChEMBL, released under
[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The scripts are
offered under the same terms. See [LICENSE](LICENSE).

Protein structures from the RCSB PDB (4BDS, 7XN1). AutoDock Vina is
distributed separately under the Apache 2.0 licence and is not included here.
