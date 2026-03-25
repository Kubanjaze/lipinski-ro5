# lipinski-ro5

**Phase 10 — Lipinski RO5 + Drug-likeness Filter Suite**
Track 1 — Cheminformatics Core

Computes Lipinski Rule of Five (RO5) properties and extended drug-likeness descriptors
for each compound in a CSV, flags rule violations, and produces a property profile report.

## What RO5 means

Lipinski's Rule of Five predicts oral bioavailability based on four physicochemical
properties (MW, HBD, HBA, LogP). It is a **guideline, not a gate** — many approved
drugs violate one or more rules. KRAS G12C inhibitors (sotorasib, adagrasib, divarasib,
olomorasib) are "beyond RO5" (bRO5) compounds: they occupy a deep allosteric covalent
pocket requiring larger, more complex structures. Expect all to fail RO5 — this is
the correct and expected result for this drug class.

## Quickstart

```bash
# Create venv and install
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt

# Run
PYTHONUTF8=1 .venv/Scripts/python main.py --input data/kras_g12c_inhibitors.csv
# PowerShell:
$env:PYTHONUTF8=1; .venv\Scripts\python main.py --input data\kras_g12c_inhibitors.csv
```

## Outputs

| File | Description |
|---|---|
| `output/ro5_results.csv` | Per-compound descriptor values + RO5/Veber pass/fail columns |
| `output/property_distributions.png` | 2×2 bar chart panels (MW, HBD, HBA, LogP vs RO5 limits) |
| `output/ro5_summary.png` | Radar chart + pass/fail heatmap in one figure |

## RO5 rules applied

| Property | Limit | RDKit function |
|---|---|---|
| Molecular Weight | ≤ 500 Da | `Descriptors.MolWt` |
| H-Bond Donors | ≤ 5 | `Descriptors.NumHDonors` |
| H-Bond Acceptors | ≤ 10 | `Descriptors.NumHAcceptors` |
| LogP | ≤ 5 | `Descriptors.MolLogP` |

Passes RO5 = ≤ 1 violation. Veber rules (TPSA ≤ 140, RotBonds ≤ 10) applied independently.

## Notes

- **Invalid SMILES** are skipped with a warning; the pipeline does not crash.
- **LogP** is calculated (cLogP via Crippen method), not experimental.
- **MolWt** is average molecular weight, not monoisotopic.
- **Expected outcome** for KRAS G12C inhibitors: 0/4 pass RO5 — all are bRO5 by design.
