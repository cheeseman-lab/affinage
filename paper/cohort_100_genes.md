# Supplementary: 100-gene validation cohort

**Method.** A deterministic stress-test cohort built by `scripts/build_cohort.py` (seed=0) from the V0 production database. The design target was a balanced failure/control split: ~50 prior-failure genes drawn by audit-subtype quota (`recall_miss ×15, alt_product ×10, alias_collision ×12, paralog ×5`) plus over-refusal probes (genes V0 refused despite a ≥20-paper corpus, plus ATR as a forced probe), and ~50 clean controls (real V0 narrative, no flag) stratified by corpus size (sparse <5 / moderate 5–20 / rich >20 papers). The cohort is failure-enriched **by design** so the pipeline is tested where V0 was weakest; its refusal/flag rates are therefore **not** genome-representative. The identical set runs through every variant and comparison.

**Realized composition** (re-classified here against the current audit rules): 57 failure-class, 43 control. (A few build-time controls now carry flags under the hardened R1–R10 rules, so the realized split is not exactly 50/50.)

## Failure-class genes

| Gene | Selection basis |
|---|---|
| OXSR1 | V0 audit flag — alias_collision |
| PDPK1 | V0 audit flag — alias_collision |
| SLC7A8 | V0 audit flag — alias_collision |
| F3 | V0 audit flag — alias_collision |
| GRID1 | V0 audit flag — alias_collision |
| MRLN | V0 audit flag — alias_collision |
| RGL4 | V0 audit flag — alias_collision |
| GRID2 | V0 audit flag — alias_collision |
| C6ORF89 | V0 audit flag — alias_collision |
| MOGAT2 | V0 audit flag — alias_collision |
| CDKN2AIP | V0 audit flag — alias_collision |
| NOL3 | V0 audit flag — alias_collision |
| NUTM2B | V0 audit flag — alt_product |
| LRP2BP | V0 audit flag — alt_product |
| ZNF593OS | V0 audit flag — alt_product |
| SMIM7 | V0 audit flag — alt_product |
| ZKSCAN1 | V0 audit flag — alt_product |
| KRTAP5-6 | V0 audit flag — alt_product |
| NOVA2 | V0 audit flag — alt_product |
| VPS9D1 | V0 audit flag — alt_product |
| OR13C9 | V0 audit flag — alt_product |
| C14ORF132 | V0 audit flag — alt_product |
| C4A_2 | V0 audit flag — paralog |
| LMBRD1 | V0 audit flag — paralog |
| SLC16A4 | V0 audit flag — paralog |
| IQCJ | V0 audit flag — paralog |
| KHDC1 | V0 audit flag — paralog |
| PC | V0 audit flag — recall_miss |
| FZR1 | V0 audit flag — recall_miss |
| PEF1 | V0 audit flag — recall_miss |
| MAFA | V0 audit flag — recall_miss |
| LDLRAD3 | V0 audit flag — recall_miss |
| KRTAP19-1 | V0 audit flag — recall_miss |
| FAHD2B | V0 audit flag — recall_miss |
| KRTAP12-2 | V0 audit flag — recall_miss |
| MIF | V0 audit flag — recall_miss |
| KRTAP13-2 | V0 audit flag — recall_miss |
| KRTAP9-7 | V0 audit flag — recall_miss |
| STAG1 | V0 audit flag — recall_miss |
| TAS2R45 | V0 audit flag — recall_miss |
| IMP4 | V0 audit flag — recall_miss |
| H2BW2 | V0 audit flag — recall_miss |
| ATR | V0 audit flag — recall_miss |
| CAD | V0 audit flag — recall_miss |
| CGA | V0 audit flag — recall_miss |
| CAT | V0 audit flag — recall_miss |
| FBP2 | V0 audit flag — recall_miss |
| TP53TG3 | V0 audit flag — uncited_synthesis |
| DMRTC2 | V0 audit flag — uncited_synthesis |
| BOD1 | V0 audit flag — uncited_synthesis |
| GPR21 | V0 audit flag — uncited_synthesis |
| LMNTD1 | V0 audit flag — uncited_synthesis |
| CFAP68 | V0 audit flag — uncited_synthesis |
| ZBTB45 | V0 audit flag — uncited_synthesis |
| HBZ | over-refusal probe (V0 refused, corpus=130) |
| SCG2 | over-refusal probe (V0 refused, corpus=130) |
| GTF3C2 | over-refusal probe (V0 refused, corpus=50) |

## Control genes

| Gene | Selection basis |
|---|---|
| FAM227B | clean control — corpus moderate (10 papers) |
| LCE1D | clean control — corpus moderate (13 papers) |
| BRME1 | clean control — corpus moderate (14 papers) |
| ARK2C | clean control — corpus moderate (15 papers) |
| SLC9A7 | clean control — corpus moderate (15 papers) |
| MOBP | clean control — corpus moderate (16 papers) |
| TTC7B | clean control — corpus moderate (18 papers) |
| COLEC10 | clean control — corpus moderate (19 papers) |
| PLD4 | clean control — corpus moderate (19 papers) |
| NUGGC | clean control — corpus moderate (9 papers) |
| CD8B | clean control — corpus rich (100 papers) |
| KCNIP3 | clean control — corpus rich (100 papers) |
| CA14 | clean control — corpus rich (111 papers) |
| SLC25A5 | clean control — corpus rich (130 papers) |
| LENG1 | clean control — corpus rich (25 papers) |
| CEP135 | clean control — corpus rich (29 papers) |
| NFATC2IP | clean control — corpus rich (35 papers) |
| DPY19L2 | clean control — corpus rich (39 papers) |
| RABEP1 | clean control — corpus rich (39 papers) |
| MAIP1 | clean control — corpus rich (40 papers) |
| MRPL39 | clean control — corpus rich (49 papers) |
| ENOX2 | clean control — corpus rich (50 papers) |
| SF3A3 | clean control — corpus rich (53 papers) |
| PEAR1 | clean control — corpus rich (62 papers) |
| CDS2 | clean control — corpus rich (72 papers) |
| SOCS4 | clean control — corpus rich (77 papers) |
| ESCO2 | clean control — corpus rich (90 papers) |
| MACROH2A1 | clean control — corpus rich (95 papers) |
| CCDC92B | clean control — corpus sparse (0 papers) |
| RPS6KA1 | clean control — corpus sparse (0 papers) |
| CCDC194 | clean control — corpus sparse (0 papers) |
| OR4S1 | clean control — corpus sparse (1 papers) |
| DEFB131A | clean control — corpus sparse (1 papers) |
| TSTD3 | clean control — corpus sparse (1 papers) |
| PPIAL4D | clean control — corpus sparse (2 papers) |
| ZNF764 | clean control — corpus sparse (2 papers) |
| SPEM2 | clean control — corpus sparse (3 papers) |
| OR5AK2 | clean control — corpus sparse (3 papers) |
| KRCC1 | clean control — corpus sparse (3 papers) |
| OR5J2 | clean control — corpus sparse (4 papers) |
| OR5B12 | clean control — corpus sparse (4 papers) |
| EEF1AKMT1 | clean control — corpus sparse (4 papers) |
| ZNF705G | clean control — corpus sparse (4 papers) |
