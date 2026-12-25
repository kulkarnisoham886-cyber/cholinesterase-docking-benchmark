# Pipeline scripts

Rebuilt 15 December 2026 from the Methods section. Run in this order:

```
python scripts/curate_chembl.py     # download ChEMBL, build core_set.csv
python scripts/parse_logs.py        # parse the 300 Vina logs
python scripts/analyse.py           # reproduce every Results statistic
python scripts/prepare_ligands.py   # verify the protonation rules
```

Environment: `.venv/` (Python 3.12). Note the `python` on PATH is MGLTools'
Python 2.7 and will not run these.

`curate_chembl.py` caches its download in `data/chembl_raw_activities.json`;
pass `--refresh` to re-download. The cached file is the exact record set the
deposited `core_set.csv` was built from and should be deposited with it.

`prepare_ligands.py --sample` redraws the stratified subset. It is not
expected to reproduce the original 150: the core set has grown by one ChEMBL
release. `docking_set_final.csv` remains the authoritative record of what was
docked.

## Species audit

The audit is a text heuristic over assay descriptions, as Methods states.
Keywords are matched on **word boundaries**. This is not cosmetic: matching
`rat` as a substring also matches *substrate* and *concentration*, which
occur in nearly every Ellman-method description, and silently discards most
of the database.
