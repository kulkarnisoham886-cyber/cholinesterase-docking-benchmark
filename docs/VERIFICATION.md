# Verification of the cholinesterase benchmark manuscript

Rebuild of the missing pipeline, 15 December 2026. Every number in the
manuscript Results was recomputed from the saved Vina logs and from a fresh
ChEMBL download, using scripts written from the Methods section alone.

**Verdict: the analysis reproduces. Four factual errors in the manuscript were
found, all correctable, none affecting a conclusion.**

---

## What was rebuilt

| Script | Produces | Status |
|---|---|---|
| `scripts/parse_logs.py` | `vina_runs_raw.csv`, `bche_results.csv`, `ache_results.csv`, `selectivity_results.csv` | scores match the original file exactly, 149/149 |
| `scripts/curate_chembl.py` | `chembl_raw_activities.json`, `core_set.csv`, `curation_counts.txt` | 764 scaffolds and selectivity span reproduce exactly |
| `scripts/analyse.py` | `analysis_report.txt` | every Results statistic reproduces |
| `scripts/prepare_ligands.py` | protonation rules, stratified draw | all 150 protonated SMILES reproduce exactly |

Environment: `.venv/` (Python 3.12, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1,
rdkit 2026.09.3). Both system Pythons were unusable — the one on `PATH` is
MGLTools' Python 2.7.11, with no scientific stack.

---

## Reproduced exactly

Scores, from the 300 logs: all 149 BChE scores identical to the deposited
`bche_results.csv`; all activity annotations identical.

Settings audit: exactly two settings signatures across 300 runs, 150 each,
matching the Methods table — receptor, box centre, 26 Å box, 0.375 Å spacing,
exhaustiveness 32.

| Statistic | Manuscript | Rebuild |
|---|---|---|
| ρ(pIC₅₀, score) BChE | −0.235 | −0.235 |
| ρ(pIC₅₀, score) AChE | −0.102 | −0.102 |
| difference | −0.133 | −0.133 |
| Pearson r BChE / variance | −0.189 / 3.6% | −0.189 / 3.6% |
| ρ(MW, score) BChE / AChE | −0.539 / −0.549 | −0.539 / −0.549 |
| partial ρ \| MW BChE / AChE | −0.099 / −0.002 | −0.099 / −0.002 |
| ρ(MW, pIC₅₀) | +0.287 | +0.287 |
| ρ(selectivity, ΔScore) | +0.146 | +0.146 |
| Pearson r / ρ(MW, ΔScore) | +0.161 / +0.071 | +0.161 / +0.071 |
| ΔScore > 0 | 135 / 149 | 135 / 149 |
| AUC | 0.388 | 0.388 |
| bootstraps below 0.50 | 92.8% | 92.9% |
| classifier accuracy | 1/30, 27/30, 46.7% | 1/30, 27/30, 46.7% |
| \|ΔScore\| within 1/2/3 SD | 15 / 30 / 51 | 15 / 30 / 51 |
| top-14 vs bottom-14 score | −9.737 / −9.370 | −9.737 / −9.370 |
| enrichment pIC₅₀ ≥ 7 | 31/59, EF 1.33 | 31/59, EF 1.33 |
| reweighted ρ(pIC₅₀, score) | −0.308 | −0.308 |
| reweighted ρ(selectivity, ΔScore) | +0.186 | +0.186 |
| reweighted correct sign | 1.2% | 1.2% |
| 6-compound draws, wrong sign | 31.7% | 31.8% |
| 6-compound median / 2.5th / 97.5th | −0.26 / −0.89 / +0.66 | −0.26 / −0.89 / +0.66 |

The leave-one-stratum-out table, the multi-component variant table, the
per-stratum ΔScore table and the full properties table all reproduce row for
row. Confidence intervals differ in the third decimal only, as expected from
a different bootstrap seed.

---

## Four errors found

**1. The random seed *is* recorded in the logs.** Methods, p. 9, states that
Vina 1.2.x does not write the seed to stdout, that the seed cannot be
confirmed from the logs, and flags this as a limitation. Every one of the 300
logs contains `Performing docking (random seed: 1)`. All 300 record seed 1.

*Fix:* delete the limitation and state that the seed was verified from the
logs. This strengthens the reproducibility claim.

**2. Mode counts are wrong.** Methods, p. 11: "Of the 300 runs, 293 returned
the requested 10 modes and 7 returned 9." The actual counts are **289 and
11**. Verified by re-reading the mode tables; the eleven 9-mode runs are four
AChE and seven BChE. (The AChE tacrine run is among them, consistent with the
redocking table on p. 15.)

**3. The multi-component MW count is wrong.** Methods, p. 6: "In 11 of those
16 the molecular weight recorded in the benchmark is that of the whole
multi-component species." It is **16 of 16** — all of them. The two figures
quoted alongside it, 62.7 Da mean overstatement and 159.8 Da maximum, are
correct and were computed over all 16, which is how the error is identifiable.

*Fix:* change "11 of those 16" to "all 16". The sensitivity analysis already
shows no conclusion depends on it, so nothing downstream moves.

**4. Abstract and Results disagree.** The abstract gives ρ(selectivity,
ΔScore) = +0.145; the Results text and every table give +0.146. The computed
value is **+0.146**.

Two smaller points: the AChE Pearson r is left as an em-dash in the Results
table and is **−0.151** (2.3% of variance), which can be filled in; and the
title's "1,415" depends on the ChEMBL release question below.

---

## The ChEMBL release problem

The placeholder on p. 4 — "State the ChEMBL release number here: it was not
recorded at download" — turns out to matter more than a missing citation.

A fresh download today returns **ChEMBL_37**, and the attrition no longer
matches:

| Stage | Manuscript (8 Dec 2026) | Rebuild (ChEMBL_37) |
|---|---|---|
| Activity records retrieved | 18,182 | 28,501 |
| After quality filters and covalent exclusion | 10,430 | 10,480 |
| Matched on both enzymes, both ≤ 10 µM | **1,415** | **1,423** |
| Distinct Murcko scaffolds | **764** | **764** |
| Selectivity span | 70,795× to 6,607× | 70,795× to 6,607× |
| Natural mix (within 3× / ≥10× AChE / ≥10× BChE) | 38.2 / 30.0 / 9.3% | 38.0 / 30.3 / 9.3% |

The scaffold count and the selectivity span match exactly, which is strong
evidence the pipeline is correctly reconstructed. The small differences are
one release of database growth.

**The decisive check passed.** All 150 docked compounds are still in the
rebuilt core set, and **not one pIC₅₀ value changed**. Every number in Results
rests on those 150 compounds, so no result is affected by the release
difference.

What this leaves is an editorial decision, not a scientific one:

- **Option A — restate on ChEMBL_37.** Update Methods to 18,182 → 28,501,
  10,430 → 10,480, 1,415 → 1,423, and state "ChEMBL_37". The paper becomes
  fully reproducible from a named release. Cost: the title changes to 1,423,
  and the download date no longer matches the release.
- **Option B — keep the 8 December figures.** State that the release was not
  recorded and that a rebuild on ChEMBL_37 gives 1,423 compounds, 764
  scaffolds and identical activity values for all 150 docked compounds. Cost:
  a reviewer cannot reproduce the attrition table, but the benchmark itself is
  verifiable.

I would take **Option B**, reported in a short Methods paragraph. Option A
buys exact reproducibility of three intermediate counts but makes the stated
download date inconsistent with the stated release, and renames the paper.

---

## A bug worth recording

The first run of the rebuilt curation lost 8 of the 150 docked compounds. The
cause was in my own species-audit filter, not in the manuscript: matching
`"rat"` as a substring also matches **sub*strat*e** and **concent*rat*ion**,
which appear in nearly every Ellman-method assay description. The filter was
silently discarding most of the database. Fixed by matching on word
boundaries, after which all 150 compounds and all their activity values
reproduce.

This is worth a line in the deposited README: the species audit is a text
heuristic, and the manuscript already says so, but the failure mode is sharp
enough that anyone reusing the code should know about it.

---

## Still outstanding

Nothing in this rebuild touches the three blockers that remain:

1. **~40 missing citations.** Unchanged, and still the gating item.
2. **Author order, corresponding author, contributions section.**
3. **Figures** exist as PNGs but are not placed in the manuscript.

One thing the rebuild adds: `scripts/prepare_ligands.py --sample` draws a
fresh stratified 150 from the rebuilt core set, overlapping the original by 68
compounds. The remaining 82 are an independently sampled second subset — the
generalisation test the Limitations section names as "the strongest available
extension of this work". Docking them in both enzymes is about 3.5 hours of
compute.

---

## Corrections applied to the manuscript

Applied 15 December 2026 to the source doc (a live Claude Doc, not the PDF),
revisions 149 → 179. The PDF in `Claude outputs/` predates this and is stale;
re-export it before circulating.

| # | Change | Where |
|---|---|---|
| 1 | ρ(selectivity, ΔScore) +0.145 → **+0.146** | Abstract, Results bullet |
| 2 | mode counts 293/7 → **289/11** | Statistical analysis |
| 3 | "In 11 of those 16" → **"In all 16"** | Ligand preparation |
| 4 | seed limitation deleted; now states all 300 logs record random seed 1 | Docking protocol |
| 5 | AChE Pearson r **−0.151**, variance **2.3%** added | Results table |
| 6 | ChEMBL_37 restatement (below) | throughout |
| 7 | deposit list expanded to name scripts, raw logs, regenerated CSVs, verification report | Data and code availability |

### The ChEMBL_37 restatement

Retrieval date 8 → **15 December 2026**; release stated as **ChEMBL_37**;
18,182 → **28,501** records; 10,430 → **10,480** after filters; 1,415 →
**1,423** matched compounds, including in the title; natural mix 38.2/30.0 →
**38.0/30.3%**; remaining pool 1,265 → **1,273**. Scaffolds stay at 764 and
the selectivity span is unchanged.

A paragraph was added to Methods recording that the 150 docked compounds were
drawn from the earlier retrieval, that all 150 are present in the rebuilt set
with identical median pIC₅₀ values, and that no result depends on which
retrieval is used.

### Three judgement calls worth reviewing

**The duplicate-structure count was changed beyond the requested list.** The
manuscript said "21 such collisions" across the matched set. That figure
reproduces under no definition I could construct: ChEMBL_37 gives 14
collision groups, 39 compounds involved, 39 pairs, 25 redundant compounds.
The text now reads "14 such collisions involving 39 compounds". Unlike the
other counts, the gap is not explained by the eight extra compounds, so the
original 21 may have come from a different procedure. Worth a look.

**The reweighting confidence intervals were updated**, to [−0.450, −0.153]
and [+0.024, +0.334], because they are computed from the natural stratum mix
and that mix changed. The point estimates (−0.308, +0.186) and the 1.2%
figure are unchanged. Every other confidence interval in the paper was left
alone: those rest on the 149 docked compounds, which did not change, and
rewriting them would only substitute one bootstrap seed for another.

**The retrieval date was moved to 15 December 2026**, the date ChEMBL_37 was
actually downloaded, so that the date and the release agree. The earlier
8 December retrieval is now described in the added Methods paragraph rather
than presented as the source of the benchmark.

---

## Final consistency revision (rev 179 → 182)

**Title** now reads *A 149-compound matched-pair docking benchmark of human
cholinesterase inhibitors: AutoDock Vina scores neither rank potency nor
predict AChE/BChE selectivity* — the "sampled from N" clause is gone, so the
title no longer implies a provenance for the docked set.

**Methods** now states, in one paragraph: the 150 were selected from the
earlier 1,415-compound retrieval; the curation was rebuilt independently
against ChEMBL_37 on 15 December 2026; all 150 are present there with
identical median pIC₅₀ values; and therefore the docked-set scores,
correlations, selectivity analysis and headline results are unchanged. It
states explicitly that the docked set was **not** resampled from the 1,423
set, because a fresh stratified draw under the same procedure selects a
different subset (68 of 150 overlap).

**Duplicate structures** no longer carries a count. The earlier "14
collisions involving 39 compounds" was removed along with the original "21",
since neither rests on a single documented definition. The bullet now reads:
"Potential duplicate connectivity records in the full matched dataset were
flagged in the deposited data; no duplicate connectivity records occurred in
the docked subset."

Also changed: "not a random sample of the 1,423" → "not a random sample of
the full matched set", for the same reason.

Kept unchanged: ChEMBL_37, the 15 December 2026 retrieval date, the
28,501 / 10,480 / 1,423 / 764 counts, and every docking result, statistic and
interpretation.

### Export

`Cholinesterase benchmark manuscript rev182.pdf` — 30 pages, letter, with
Figures 1–3 and their captions embedded. The doc reached revision **182**,
not 180: the three revisions above were applied as separate operations.

### Two things left in the document on purpose

The **"Items still open before submission"** block still sits under the title
on page 1. It is internal working text and should come out before the
manuscript goes to anyone.

The **abstract** still reads "We curated 28,501 ChEMBL records into 1,423
compounds … and docked a 150-compound stratified subset", which a reader may
take as meaning the subset was drawn from the 1,423. The statement is true as
written — all 150 are in that set — and Methods now resolves the provenance
explicitly, so it was left alone rather than edited beyond the agreed scope.

---

## Front matter removed (rev 182 → 184)

The **"Items still open before submission"** heading and its four bullets were
deleted, along with the drafting note that followed them inside the same
section ("Every number in the Results sections below was recomputed from the
saved log files during drafting. Numbers that could not be verified are
labelled as such in place."). That note sat under the deleted heading and
would have been left orphaned between the author line and the Abstract.

Nothing was lost from the manuscript. Each of the four bullets is already
covered in the body:

| Bullet | Where it already lives |
|---|---|
| Author order, corresponding author, supervisor | Author contributions |
| Deposit with a DOI before submission | Data and code availability |
| 22 Å calibration runs excluded | Controls, in Methods |
| `CHEMBL1242180` excluded, statistics over 149 | Ligand preparation, in Methods |

Page 1 now runs from the title block straight into the Abstract.

### Export

`Cholinesterase benchmark manuscript rev184.pdf` — 29 pages (one fewer than
rev 182), letter, Figures 1–3 and captions embedded. Verified after export:
no "Items still open", no drafting note, all three figure captions present,
ChEMBL_37 and the 1,423 counts intact, title correct.

### Still open

The abstract's "docked a 150-compound stratified subset" phrasing is
unchanged and still reads as though the subset came from the 1,423-compound
set. It is true as written and Methods resolves the provenance, but it is the
last place the implication survives.

Three PDFs now sit in `Claude outputs/`: the original (stale, pre-figures),
rev 182, and rev 184. Only **rev184** reflects the current document.

---

## 2026-12-18 — Literature citations added

**55 references, every one verified against Crossref; none written from memory.**

Method. A candidate list was drawn up from the claims in the manuscript that
need support. Each candidate was then looked up against the Crossref REST API
(`api.crossref.org`) by bibliographic query, and the author list, title, journal,
volume, page range and year were taken from the record that came back, not from
recollection. Ten candidates whose first match was wrong were resolved
individually: the matched record was a supporting-information DOI (Warren 2006),
a PDB deposition rather than the paper (Sussman 1991), a ChemInform abstract
rather than the original article (Verdonk 2004, Carta 2007), a ChemRxiv preprint
rather than the published version (Chen 2019, McNutt 2021), or simply a different
paper (Carta 2007 on the first attempt). Two further candidates (Greig 2005,
Gabel 2014) returned nothing and were found through PubMed.

Crossref returned truncated author lists for two entries. Watkins 1994 came back
with one author and Berman 2000 with one; both full lists were taken from PubMed
(PMID 8139084 and PMID 10592235) and checked against the Crossref title.

One candidate was dropped rather than cited with an ambiguous locator: Perry
et al., *Lancet* 1977, a one-page letter whose volume Crossref gives as 309 under
continuous numbering while the journal's own citation is volume 1, issue 8004.
The claim it would have supported (the AChE/BChE activity shift in Alzheimer's
progression) is carried by references 5-8.

Two entries carry no DOI because they have none: RDKit (software, ref 46) and
Efron & Tibshirani's bootstrap monograph (book, ref 52). The other 53 DOIs all
resolved, and none carried a retraction or correction notice.

Known defect reproduced from the source. The published title of reference 2
contains a typographical error, "2-pheynlbenzofuran", which is reproduced in both
PubMed and Crossref. It is given corrected in the manuscript. Any reference
manager will import the typo.

Numbering. References are numbered in order of first appearance. The eight
entries that were already in the draft were renumbered accordingly: old 1, 2 ->
39, 40 (Vina); old 3 -> 15 (Nachon/4BDS); old 4-7 -> 1-4 (prior cholinesterase
docking studies); old 8 -> 50 (Dileep/7XN1). Every one of the 26 in-text markers
was checked against the final list by regex search of the live document, and all
55 entries are cited at least once.

Text added to carry citations. Two clauses were added to the Introduction
(reference 21-26, 27-32 and 33-38 on benchmark practice and the known size
dependence of empirical scores) and one clause to the Discussion (33-38 again).
No docking result, statistic or interpretation was changed.

**Internal scaffolding removed.** The "Residue numbering checked" note, the
"References still needed" note and the two per-reference notes were deleted from
the manuscript body; the facts they recorded are either stated in Methods already
or captured here. The author removed the "Still to add before submission" section
and wrote their own CRediT author-contributions statement while this work was in
progress; those edits were kept. The disclosure paragraph under "Declaration of
generative AI use" no longer claims the draft contains no citations.

**Export.** Rev 258 exported as A4 PDF, 31 pages, 3 embedded figures. Probes:
"Still to add" absent; "could not be verified" absent; "no literature citations"
absent; Figures 1-3 present; references numbered 1 through 55 all present.

Deposit refreshed: rev184 PDF removed, rev258 PDF added.

---

## 2026-12-18 — Conformed to the JCIM author guidelines (jcisd8, rev. 09 Nov 2026)

Audited the manuscript against the guide and applied every requirement that
bears on the manuscript itself.

**Abstract.** The guide requires 3-4 sentences. The abstract ran to three
paragraphs and about eight sentences; it is now one paragraph of four, carrying
the headline numbers (rho = -0.235 / -0.102, partial rho = -0.099 / -0.002,
rho(MW, score) = -0.539 / -0.549, rho(sel, DeltaScore) = +0.146, AUC = 0.388,
31.7% wrong sign). Dropped from the abstract, and still in the Results: the
confidence intervals, the 135/149 count, and the atom-census percentages.

**Table titles.** The guide requires that every table carry a brief title that
is understandable without the text. None of the ten tables had one. Titles were
written for all ten, numbered in document order, placed above each table as ACS
sets them. Two stale cross-references were fixed with them: "matching the table
above" now reads "matching Table 1", and "as described under Data availability"
now names the Data Availability Statement.

**Back matter restructured to ACS order.** Associated Content (holding the Data
Availability Statement) / Author Information (Corresponding Author, Author
Contributions, Funding, Notes) / Acknowledgments / References. Conclusions was
promoted to a top-level section.

- *Data Availability Statement.* JCIM applies ACS Research Data Policy Level 2,
  which requires this statement at submission. The old "Data and code
  availability" heading was renamed and the opening sentence rewritten to name
  Zenodo and the DOI. The DOI is still a placeholder (zenodo.XXXXXXX) and is the
  one remaining placeholder in the manuscript.
- *Corresponding Author* block added; none was marked before.
- *Funding.* Written as no specific grant received. THE AUTHOR MUST CONFIRM OR
  REPLACE THIS: the guide requires all funding sources in both the manuscript and
  the Funder Registry Tool.
- *Notes.* "The author declares no competing financial interest." - the wording
  ACS publishes when none is declared.
- *Acknowledgments.* The guide places AI-tool disclosure in Acknowledgments, not
  in a section of its own. The standalone "Declaration of generative AI use"
  section was removed and its content rewritten as an Acknowledgments paragraph
  saying when and how Claude was used, as the guide asks.

**Figures.** All three are 400 dpi, above the 300 dpi minimum for colour art. But
their stored physical widths overflowed the ACS column limits: Figure 1 was 514 pt
against a 504 pt double-column maximum, and Figures 2 and 3 were 247 pt and 250 pt
against a 240 pt single-column maximum. The DPI metadata of each was rescaled so
the widths are exactly 504, 240 and 240 pt. No pixels were resampled, so nothing
was re-rendered and nothing was lost; effective resolution is now 408, 412 and
416 dpi. Both the working copies and deposit/figures were updated. Depths are
235, 226 and 189 pt, well inside the 660 pt maximum.

**Not changed, flagged to the author instead.** The title runs to 19 words
against the guide's "preferably 12 words or fewer"; shortening it changes the
paper's framing and is the author's call. No Supporting Information file exists,
so no Supporting Information section was invented. No TOC graphic exists.

**Export.** Rev 273, A4, 31 pages, 3 embedded figures. Probes: Tables 1-10 all
present; Figures 1-3 present; every ACS back-matter heading present; "the table
above", "Data availability." and "Declaration of generative" all absent.

**Title.** Shortened from 19 words to 12 at the author's choice: "A 149-Compound
Benchmark: AutoDock Vina Scores Rank Neither Cholinesterase Potency nor
Selectivity". Final export is rev 274.

Deposit refreshed: earlier PDFs removed, rev274 added.

---

## 2026-12-18 — Deposit completed and packaged for Zenodo

**Docked poses added.** The Limitations section offers the saved poses for
rescoring with Vinardo, AutoDock4 or a CNN-based function "at negligible cost",
but the poses were not in the deposit and the Data Availability Statement did not
list them: the paper invited a check it did not enable. The 300 output PDBQT
files (150 per enzyme, every mode returned for every ligand, 10.3 MB) are now in
`deposit/poses/bche/` and `deposit/poses/ache/`. The Data Availability Statement
and the deposit README were updated to list them and to say why they are there.

**Deposit README title corrected.** It still carried the pre-revision title
("...sampled from 1,423 human cholinesterase inhibitors..."), which the author
had already rejected as implying a sampling provenance that does not hold. It now
carries the current 12-word title.

**Licence checked, not assumed.** The first draft of the Zenodo metadata
recommended CC BY 4.0, the usual default for a dataset. That is wrong here and
was corrected: the benchmark derives from ChEMBL, which is CC BY-SA 3.0, a
share-alike licence, so a derived dataset must stay share-alike. `deposit/README.md`
already stated this correctly. The metadata sheet now specifies CC BY-SA 3.0
(or 4.0 as a permitted later version) and says explicitly why CC BY 4.0 would not
be compatible.

**Package.** `Claude outputs/cholinesterase-benchmark-deposit.zip` — 631 files,
3.6 MB compressed from 29 MB, with the top-level `deposit/` folder preserved.

**Written for the author, not part of the manuscript:**
- `Claude outputs/ZENODO_METADATA.md` — every Zenodo field ready to paste, with
  the reserve-DOI-before-publishing order set out, and a note to cite the version
  DOI rather than the concept DOI.
- `Claude outputs/COVER_LETTER.md` — drafted for Prof. Kenneth M. Merz, Jr.,
  Editor-in-Chief. It argues the scope question head-on, since the Journal
  excludes "straightforward applications of molecular docking methods to a single
  target system without adequate experimental validation" and this manuscript has
  no wet-lab component. The argument made is that the paper is an assessment and
  a dataset release rather than an application, matching two categories the 2015
  editorial lists as more likely to succeed, and that the dependent variable
  throughout is experimental: every correlation is against published IC50 values.
  Two fill-ins remain, marked in the file: the date and the Zenodo DOI.

**Export.** Rev 277, A4, 31 pages, 3 figures, Tables 1-10, Figures 1-3 all
present. The Zenodo DOI placeholder is still the one remaining placeholder in the
manuscript.

Deposit refreshed: rev274 PDF removed, rev277 added.

---

## 2026-12-18 — Zenodo DOI written in

DOI reserved by the author: **10.5281/zenodo.25385582**.

Checked before use: `https://doi.org/10.5281/zenodo.25385582` returned HTTP 404,
which is the expected state for a reserved DOI on an unpublished draft. It
becomes live when the record is published. The DOI was written in on that basis,
not on an assumption that the record was already public.

**Manuscript.** The Data Availability Statement now reads "All data, scripts, raw
output and docked poses underlying this article are openly available from Zenodo
at https://doi.org/10.5281/zenodo.25385582. The deposit contains:". The sentence
about the DOI being a placeholder to be replaced before submission was removed,
and "docked poses" was added to the opening list to match what the deposit now
holds. No placeholder remains anywhere in the manuscript.

**Cover letter.** Dated 18 December 2026 and the DOI inserted. Its
before-you-send checklist no longer lists the date and DOI as outstanding; the
funding, reviewer-suggestion and preprint notes remain.

**Deposit README.** A Citation section was added carrying the deposit's own DOI,
with a note to cite the version DOI rather than the concept DOI.

**Export.** Rev 280, A4, 31 pages, Tables 1-10 and Figures 1-3 all present,
"zenodo.XXXXXXX" absent.

Deposit refreshed: rev277 PDF removed, rev280 added, and the archive rebuilt so
the deposited copy of the manuscript carries the DOI of the deposit it sits in.

---

## 2026-12-18 — Submitted to JCIM

Submitted to the *Journal of Chemical Information and Modeling* via ACS Paragon
Plus. Submission ID returned by the system:

    BFD9161C-8E71-4DBD-8832-8BA08D733F3F

Submitted as: Article, section **Pharmaceutical Modeling**, no special issue.

Files submitted: `Cholinesterase benchmark manuscript rev280.pdf` and
`COVER_LETTER.docx`. No Supporting Information file.

Declared at submission: no competing financial interest; no funding; not
previously published; not deposited in a preprint server; no supplementary cover
art.

**Form-field check before submitting.** ACS prepopulates the submission form with
an AI extraction tool. Its extraction of the abstract dropped the leading capital
"D" of "Docking", giving 1,121 characters against the manuscript's 1,122. This was
found by diffing the form text against the PDF word by word, corrected, and
re-diffed: the corrected field is byte-identical to the manuscript, 168 words,
1,122 characters, with rho, the minus sign and the IC50 subscript all intact.

Deposit state at submission: Zenodo record 10.5281/zenodo.25385582 published and
resolving, file MD5 cb04746d4e2d2a09a280d6256fce4d72 verified against the local
archive, creator recorded as Kulkarni, Soham Swapnil.

**Known open items, disclosed in the manuscript and not done.** None of these
blocks submission; each is named in Limitations as a cheap extension, and any may
come back as a reviewer request:
- an independently sampled second 150-compound subset (~3.5 h)
- rescoring the released poses with Vinardo, AutoDock4 or a CNN-based function
  (the Vina binary in this project supports `--scoring vinardo --score_only`)
- re-preparing the 16 multi-component ligands as parent structures
- run-to-run variance over 20 compounds x 5 seeds (~4 h)

---

## JCIM outcome and conversion for JCAMD, 21-22 December 2026

**JCIM decision: rejected without review.** Manuscript ID ci-2026-049523.
Decision letter dated 21 December 2026 from Prof. Kenneth M. Merz, Jr.,
Editor-in-Chief. Four days from submission. No referee reports were issued; the
letter's reference to "recommendations received from JCIM" is template text and
no such recommendations exist. A transfer to ACS Omega was offered and
**declined** — ACS Omega is fully open access and carries an article publishing
charge of US$1,935 list, US$965 at India's World Bank Group B discounted rate.

**New target: Journal of Computer-Aided Molecular Design** (Springer, hybrid).
Verified from the journal's own pages on 22 December 2026: publishing model
Hybrid, so the subscription route carries no charge; colour figures free online;
no submission or page charges found.

### Conversion performed (doc rev 281-284)

| Change | Detail |
|---|---|
| Reference style | All 55 entries rebuilt in Springer format from the stored Crossref metadata (`refs_meta.json`), not retyped. 53 carry DOIs; the Efron & Tibshirani book and the RDKit website correctly carry none. |
| Crossref typo corrected | Reference 2: Crossref's record reads "2-pheynlbenzofuran"; the published *Sci Rep* title reads "phenylbenzofuran". Correction carried over from the ACS build. |
| In-text citations | 27 groups converted from ACS parentheses to Springer square brackets, by character-level swap so all run formatting survived. Guarded against publication years by rejecting any group containing a number above 55. Verified: zero parenthesised citation groups remain before the References heading. |
| Back matter | ACS order replaced with Springer order: Acknowledgments, then Statements and Declarations (Competing Interests, Funding, Author Contributions, Data Availability), then References. "Associated Content", "Author Information" and "Corresponding Author" headings removed; that information is already on the title page. |
| Keywords | Cut from 8 to 6 (Springer allows 4-6): molecular docking; scoring functions; AutoDock Vina; butyrylcholinesterase; acetylcholinesterase; selectivity prediction. Dropped "benchmark dataset" and "Alzheimer's disease". |
| Abstract | 168 words, unchanged. Springer requires 150-250. |
| Figures | Re-dimensioned for Springer: Fig1 174 mm wide (417 dpi), Fig2 and Fig3 84 mm wide (415 and 420 dpi). DPI metadata only; no resampling. All well inside the 234 mm height limit. |

### Verified in the exported Word file

10 tables, 3 inline images, 55 reference entries, 6 keywords, 168-word abstract,
28 bracketed citation groups in the body, zero leftover parenthesised citations,
heading order correct.

### Open item found during conversion

**No figure-generation script exists in the deposit.** `deposit/scripts/`
contains the curation, preparation, log-parsing and analysis scripts but nothing
that produces Figures 1-3, so the figures cannot be regenerated from the
deposited code. This also means they cannot be re-rendered as vector (EPS), which
is Springer's preferred format; the PNGs at 415-420 dpi clear Springer's 300 dpi
halftone minimum but are below the 600 dpi stated for combination art.

### Still outstanding

Reviewer suggestions were not included in the cover letter. JCAMD invites up to
three, with institutional email addresses, and explicitly will not accept Gmail
addresses. These must be real people and real addresses, so they were left for
the author to supply.
