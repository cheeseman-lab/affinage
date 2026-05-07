# Concordance audit re-adjudication

## Overview

After Affinage's two-pass run (Pass 1 + deterministic structural-QC retry on
6,049 flagged genes), a post-hoc concordance audit using Claude Haiku 3.5
compared all 19,291 narratives against UniProt's curated function field.
Haiku flagged **694 narratives** across four suspect categories.

This re-adjudication evaluates each of the 694 flags to separate **true
positives** (genuine Affinage errors) from **false alarms** (Haiku
over-strict due to thin UniProt, unrecognized dual gene roles, or normal
model-organism usage).

## Verdict distribution

| Operon verdict | Count | % | Description |
|---|---|---|---|
| `HAIKU_OVERSTRICT` | 341 | 49% | Narrative biologically correct; Haiku over-flagged |
| `TRUE_REFUSAL_MISSED` | 141 | 20% | Affinage refused but PubMed has mechanism literature |
| `TRUE_ORTHOLOG_FOCUSED` | 91 | 13% | Narrative relies on non-human ortholog data |
| `TRUE_WRONG_GENE` | 65 | 9% | Narrative about a different gene entirely |
| `MIXED` | 29 | 4% | Partially correct, partially tangent |
| `TRUE_ALT_PRODUCT` | 27 | 4% | Narrative about lncRNA/circRNA at protein-coding locus |

## Key findings

### 49% of Haiku flags are false positives

Haiku was **systematically over-strict** when UniProt's function field was
empty or sparse. Many narratives that Haiku flagged as `WRONG_GENE` are
biologically correct — Haiku simply didn't recognise that a protein can have
multiple complex memberships (e.g. INTS3 = Integrator + SOSS1), or that
using mouse/zebrafish data to study a human gene is standard practice.

### Alias collision is the dominant hallucination mode

Of 65 `TRUE_WRONG_GENE` cases, **35 (54%) are alias collisions** — genes
whose HGNC symbol is shared with (or resembles) a different protein's common
abbreviation. Examples:

| Gene | Symbol collision |
|---|---|
| ALG2 | ALG2 (mannosyltransferase) vs ALG-2 (PDCD6, calcium sensor) |
| PDK1 | PDK1 (pyruvate dehydrogenase kinase) vs PDPK1 (PI3K effector) |
| TTF1 | TTF1 (Pol I termination factor) vs NKX2-1 (thyroid TF "TTF-1") |
| SF1 | SF1 (splicing factor) vs NR5A1 (steroidogenic factor "SF-1") |
| TPP1 | TPP1 (tripeptidyl peptidase 1) vs ACD (shelterin "TPP1") |

Cross-species homonyms account for 29% (19 genes): e.g. BIN2
(Arabidopsis GSK3 vs human BAR-domain protein), CRB2 (yeast DNA-damage
checkpoint vs human Crumbs polarity protein).

### A three-signal discrete triage resolves 88% of cases

Three signals — computable without any LLM — explain most of the variance:

1. **gene2pubmed overlap** — fraction of narrative PMIDs in NCBI's curated
   gene2pubmed for the query gene (g2p=0 → likely wrong gene; g2p>0.5 →
   likely correct)
2. **UniProt annotation depth** — empty/sparse/medium/rich
3. **Narrative text patterns** — "Parse failed", lncRNA/circRNA terms,
   opening gene-symbol mismatch (regex, no LLM)

This classifies 612/694 (88%) of cases:
- **CLEARED** (293 genes): 86% truly OK
- **SUSPECT** (319 genes): 84% truly problematic

The remaining 82 genes (12%) are **AMBIGUOUS** — primarily alias collisions
with moderate g2p (0.15–0.5), where some PMIDs are valid for the gene symbol
but describe a different protein sharing the abbreviation. These require
biological knowledge or a curated ambiguous-symbol list.

## Actionable remediation tiers

| Tier | Action | Count | Description |
|---|---|---|---|
| 🔴 1 | Rewrite | 65 | Narrative about wrong gene (alias collision, cross-species homonym, paralog) |
| 🔴 2 | Rerun | 141 | Refusal/parse failure; PubMed literature exists |
| 🟡 3 | Filter | 27 | Narrative describes lncRNA/circRNA instead of protein |
| 🟡 4 | Improve | 26 | Human literature available but ortholog data used |
| 🟡 5 | Review | 29 | Partially correct, partially tangent |
| 🟢 — | Fine | 406 | Haiku was wrong to flag; narrative is correct |

## Calibration

Five genes were spot-checked before the run and used as calibration anchors:

| Gene | Expected | Result | ✓ |
|---|---|---|---|
| INTS3 | `HAIKU_OVERSTRICT` | `HAIKU_OVERSTRICT` | ✅ |
| HID1 | `HAIKU_OVERSTRICT` | `HAIKU_OVERSTRICT` | ✅ |
| RHBDL3 | `TRUE_WRONG_GENE/paralog` | `TRUE_WRONG_GENE/paralog` | ✅ |
| SLA2 | `TRUE_WRONG_GENE/cross_species_homonym` | `TRUE_WRONG_GENE/cross_species_homonym` | ✅ |
| CER1 | `TRUE_WRONG_GENE/cross_species_homonym` | `TRUE_WRONG_GENE/cross_species_homonym` | ✅ |

## Files

- `suspect_verdicts_operon_adjudicated.csv` — Full 694-row adjudication
  (all original columns + `operon_verdict`, `operon_subtype`, `operon_reasoning`)
- `actionable_genes.csv` — 288 genes requiring action (Tiers 1–5 only)
