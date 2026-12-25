# A matched-pair cholinesterase docking benchmark

Data, logs, poses and code for *A 149-Compound Benchmark: AutoDock Vina Scores
Rank Neither Cholinesterase Potency nor Selectivity.*

Everything needed to reproduce every number in the paper is here. The
`scripts/` pipeline rebuilds the benchmark from ChEMBL and recomputes the
statistics from the raw docking logs.

## Layout

| Path | Contents |
|---|---|
| `data/core_set.csv` | 1,423 matched-pair compounds, pIC₅₀ against both enzymes, log-selectivity, stratum, Murcko scaffold, measurement counts |
| `data/docking_set_final.csv` | the 150 docked compounds, protonated SMILES, stratum, computed properties |
| `data/bche_results.csv`, `data/ache_results.csv` | per-compound Vina score, one file per enzyme (149 analysed compounds) |
| `data/selectivity_results.csv` | score(BChE), score(AChE) and ΔScore per compound |
| `data/vina_runs_raw.csv` | one row per docking run (300): receptor, box centre and size, grid spacing, exhaustiveness, random seed, every returned mode |
| `data/chembl_raw_activities.json` | the 28,501 ChEMBL_37 activity records as retrieved, so the curation runs offline against the exact input used |
| `data/curation_counts.txt` | the attrition table and the natural stratum distribution |
| `data/analysis_report.txt` | the regenerated statistics, every figure in the paper's Results |
| `data/excluded_covalent.txt` | compounds removed by the carbamate and phosphorus filters |
| `data/docking_set_resampled.csv` | an independent stratified draw of 150 from the rebuilt core set (68 overlap the docked set); not used in the paper |
| `logs/bche/`, `logs/ache/` | the 300 AutoDock Vina log files, 150 per enzyme |
| `poses/bche/`, `poses/ache/` | the 300 output PDBQT files, 150 per enzyme, every mode returned for every ligand; these are the poses the paper's Limitations section offers for rescoring |
| `receptors/` | prepared PDBQT receptors and the co-crystal reference ligands |
| `batch/` | the batch scripts carrying the box parameters and seed |
| `scripts/` | the pipeline (see `scripts/README.md`) |
| `figures/` | Figures 1–3 |
| `VERIFICATION.md` | record of an independent rebuild of the pipeline from the Methods section alone, and the checks it passed |

## Reproducing the results

```
python -m venv .venv
.venv/Scripts/pip install -r scripts/requirements.txt

python scripts/curate_chembl.py     # rebuild core_set.csv from ChEMBL
python scripts/parse_logs.py        # parse the 300 logs into the results CSVs
python scripts/analyse.py           # recompute every Results statistic
python scripts/prepare_ligands.py   # verify the protonation rules
```

`curate_chembl.py` uses the cached download in `data/` by default; pass
`--refresh` to fetch a current ChEMBL release instead. Note that a later
release will give slightly different totals — see `VERIFICATION.md`.

## Two things to know before reusing this

**The species audit is a text heuristic**, as the paper states. Its keywords
are matched on *word boundaries*. This matters more than it looks: matching
`rat` as a substring also matches *substrate* and *concentration*, which occur
in nearly every Ellman-method assay description, and silently discards most of
the database.

**Sixteen of the 149 analysed ligands are multi-component structures** whose
counterions were present during docking, and whose recorded molecular weight
is that of the whole species. The paper quantifies this and shows no
conclusion depends on it, but anyone building on the ligand files should
re-prepare those 16 as parent structures.

## Citation

This deposit:

> Kulkarni, S. S. *A matched-pair benchmark of human cholinesterase inhibitors
> for assessing docking scoring functions.* Zenodo, 2026.
> https://doi.org/10.5281/zenodo.25385582

Cite the version DOI above rather than the concept DOI, so the files you cite
are the exact snapshot the results came from.

## Licence

Data derived from ChEMBL, which is released under CC BY-SA 3.0. The scripts
are offered under the same terms.
