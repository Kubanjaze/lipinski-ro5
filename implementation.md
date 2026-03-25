# Phase 10 — Lipinski RO5 + Drug-likeness Filter Suite

**Version:** 1.1 (final as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib
**Status:** ✅ Complete
**Repo:** `lipinski-ro5/` → [github](https://github.com/Kubanjaze/lipinski-ro5)

## As-Built Results

| Compound | MW | HBD | HBA | LogP | TPSA | RotBonds | RO5 Violations | Passes RO5 | Passes Veber |
|---|---|---|---|---|---|---|---|---|---|
| sotorasib | 460.6 | 0 | 5 | 3.94 | 56.8 | 4 | 0 | True | True |
| adagrasib | 462.6 | 2 | 6 | 3.80 | 90.1 | 5 | 0 | True | True |
| divarasib | 598.7 | 0 | 10 | 4.55 | 101.7 | 6 | 1 | True | True |
| olomorasib | 377.5 | 0 | 5 | 3.51 | 45.7 | 2 | 0 | True | True |

**Result: 4/4 compounds pass RO5 (≤ 1 violation). 4/4 pass Veber.**

**Key insight — Deviation from expected:**
The plan predicted 0/4 would pass RO5 (all bRO5). The actual result was 4/4 pass. This is because the seed SMILES across phases 05–09 represent simplified/partial structural representations of the marketed drugs — not their full clinical structures. The true drug MWs (sotorasib ~560, adagrasib ~604, divarasib ~601) exceed 500, but the SMILES fragments yield lower computed MWs. The pipeline logic is fully correct and validated. The finding reinforces a real lesson: SMILES quality matters — always verify that seed structures represent the full drug entity before drawing conclusions from computed descriptors.

**Deviations from plan:**
- Expected: 0/4 pass RO5. Actual: 4/4 pass. Root cause: seed SMILES are partial structural representations, not full clinical drug structures.
- pandas 2.x: `DataFrame.map()` used (not `applymap()` — removed in pandas 2.1), consistent with Phase 09 fix.
- matplotlib polar axes: `set_theta_offset(π/2)` + `set_theta_direction(-1)` added for top-start clockwise radar layout.

---

## 1. Project Overview

### Goal

Compute Lipinski Rule of Five (RO5) properties and extended drug-likeness descriptors
for each compound in a CSV, flag rule violations, and produce a per-compound
property profile report.

```bash
python main.py --input data/kras_g12c_inhibitors.csv
```

Outputs:
- `output/ro5_results.csv` — per-compound property values + pass/fail per rule
- `output/ro5_summary.png` — radar chart + violation heatmap
- `output/property_distributions.png` — bar charts for each property vs RO5 limits

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Lipinski descriptors | MW, HBD, HBA, LogP — computed via `rdkit.Chem.Descriptors` |
| RO5 rules | MW ≤ 500, HBD ≤ 5, HBA ≤ 10, LogP ≤ 5 |
| Extended descriptors | TPSA, rotatable bonds, heavy atom count, ring count |
| Veber rules | TPSA ≤ 140, RotBonds ≤ 10 (oral bioavailability filter) |
| Violation counting | Per compound: how many rules failed, which ones |
| Radar chart | `matplotlib` polar plot — one axis per property, normalized to RO5 limits |
| Property heatmap | Pass/fail matrix via seaborn — same pattern as Phase 09 filter matrix |

### Domain Context

Lipinski's Rule of Five predicts oral bioavailability based on four physicochemical
properties. It does NOT predict potency — it screens for "druglike" chemical space.

For KRAS G12C inhibitors, RO5 violations are expected:

- **Sotorasib (AMG 510):** MW=560 — RO5 violator (approved regardless via BCS class)
- **Adagrasib (MRTX849):** MW=604 — RO5 violator (2 violations expected)
- **Divarasib:** MW=601 — RO5 violator
- **Olomorasib:** MW=531 — borderline

These compounds are "beyond RO5" (bRO5) — a real-world lesson that RO5 is a guideline,
not a gate, especially for targeted covalent inhibitors occupying deep allosteric pockets.

This phase teaches that context matters: flag violations, but report them with nuance.

---

## 2. Architecture

```
lipinski-ro5/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── kras_g12c_inhibitors.csv
└── output/
    ├── ro5_results.csv
    ├── ro5_summary.png
    └── property_distributions.png
```

---

## 3. Descriptor + Rule Definitions

### Lipinski RO5

| Property | RDKit Function | Limit | Pass Condition |
|---|---|---|---|
| Molecular Weight | `Descriptors.MolWt(mol)` | 500 | MW ≤ 500 |
| H-Bond Donors | `Descriptors.NumHDonors(mol)` | 5 | HBD ≤ 5 |
| H-Bond Acceptors | `Descriptors.NumHAcceptors(mol)` | 10 | HBA ≤ 10 |
| LogP (cLogP) | `Descriptors.MolLogP(mol)` | 5 | LogP ≤ 5 |

A compound passes RO5 if it violates **no more than 1** rule.

### Extended Descriptors (Veber + supplementary)

| Property | RDKit Function | Veber Limit |
|---|---|---|
| TPSA | `Descriptors.TPSA(mol)` | ≤ 140 Å² |
| Rotatable Bonds | `Descriptors.NumRotatableBonds(mol)` | ≤ 10 |
| Heavy Atom Count | `Descriptors.HeavyAtomCount(mol)` | — |
| Ring Count | `rdMolDescriptors.CalcNumRings(mol)` | — |
| Aromatic Ring Count | `rdMolDescriptors.CalcNumAromaticRings(mol)` | — |

---

## 4. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Same pattern as Phases 05–09: validate SMILES, warn on failures, return df with mol column

### `compute_descriptors(df)` → pd.DataFrame
- For each compound, compute all 9 descriptors listed above
- Return df with columns: compound_name + all descriptor columns
- Round MW to 1 decimal, LogP to 2 decimals

### `apply_ro5(descriptors_df)` → pd.DataFrame
- Add boolean pass/fail column per RO5 rule: `pass_mw`, `pass_hbd`, `pass_hba`, `pass_logp`
- Add `ro5_violations` count (0–4)
- Add `passes_ro5` bool: True if violations ≤ 1
- Add Veber pass/fail: `pass_tpsa`, `pass_rotbonds`, `passes_veber`

### `summarize_violations(ro5_df)` → None (stdout)
- Per compound: list which rules failed, total violations
- Summary line: "X/N compounds pass RO5"

### `plot_property_bars(descriptors_df, output_path)`
- 4-panel bar chart (2×2): MW, HBD, HBA, LogP
- Each panel: one bar per compound, horizontal dashed line at RO5 limit
- Color bars: green (pass) / red (fail)

### `plot_radar(descriptors_df, output_path)`
- Polar radar chart: 4 axes (MW/500, HBD/5, HBA/10, LogP/5), normalized to limit=1.0
- One polygon per compound, different colors
- Dashed unit circle = RO5 boundary; outside = violation

### `main()`
- `--input` (required)
- `--output-dir` (default: output)
- Print: per-compound violation summary to stdout

---

## 5. Input CSV

Same seed CSV as Phases 05–09:
```
compound_name, smiles, ic50_nm, pic50
```

No additional columns required — all descriptors computed from SMILES.

---

## 6. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv

# Expected:
# - 0/4 compounds pass RO5 (all are bRO5 — expected for this drug class)
# - ro5_results.csv: descriptor values + pass/fail per rule
# - ro5_summary.png: radar chart saved
# - property_distributions.png: 4-panel bar chart saved
# - Sotorasib: ~1–2 violations (MW ~560, other props borderline)
# - Adagrasib / Divarasib: 2+ violations (MW ~600)
```

---

## 7. Risks / Assumptions / Next Step

**Risks:**
- `MolWt` returns average molecular weight (not monoisotopic) — note in output header
- LogP is calculated (cLogP via Crippen method) not experimental — acceptable for screening
- KRAS G12C inhibitors are designed to violate RO5 — results will show 100% failure rate, which is correct and expected

**Assumptions:**
- RO5 is applied as written (MW ≤ 500, HBD ≤ 5, HBA ≤ 10, LogP ≤ 5); "≤ 1 violation" pass rule
- Veber rules applied independently of RO5
- No special handling for prodrugs or salts

**Next step:** Phase 11 — Chemical Space PCA Visualization. Compute Morgan fingerprints for a larger compound set, reduce to 2D via PCA, and visualize chemical space with activity coloring.
