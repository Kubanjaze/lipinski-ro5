import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import argparse
import os
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

warnings.filterwarnings("ignore", category=FutureWarning)


# ---------------------------------------------------------------------------
# 1. Data loading
# ---------------------------------------------------------------------------

def load_compounds(path: str) -> pd.DataFrame:
    """Load compound CSV; validate SMILES; return df with mol column."""
    df = pd.read_csv(path)
    required = {"compound_name", "smiles"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"CSV missing required columns: {missing}")

    mols, keep = [], []
    for _, row in df.iterrows():
        smi = str(row["smiles"]) if pd.notna(row["smiles"]) else ""
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            print(f"  [WARN] Invalid/empty SMILES for '{row['compound_name']}' — skipping")
            keep.append(False)
        else:
            keep.append(True)
        mols.append(mol)

    df["mol"] = mols
    n_total = len(df)
    df = df[keep].reset_index(drop=True)
    n_valid = len(df)
    print(f"Loaded {n_total} rows — {n_valid} valid, {n_total - n_valid} invalid/empty SMILES skipped.")
    return df


# ---------------------------------------------------------------------------
# 2. Descriptor computation
# ---------------------------------------------------------------------------

def compute_descriptors(df: pd.DataFrame) -> pd.DataFrame:
    """Compute all RO5 + extended descriptors for each compound."""
    rows = []
    for _, row in df.iterrows():
        mol = row["mol"]
        rows.append({
            "compound_name":   row["compound_name"],
            "smiles":          row["smiles"],
            "mw":              round(Descriptors.MolWt(mol), 1),
            "hbd":             int(Descriptors.NumHDonors(mol)),
            "hba":             int(Descriptors.NumHAcceptors(mol)),
            "logp":            round(Descriptors.MolLogP(mol), 2),
            "tpsa":            round(Descriptors.TPSA(mol), 1),
            "rotbonds":        int(Descriptors.NumRotatableBonds(mol)),
            "heavy_atoms":     int(Descriptors.HeavyAtomCount(mol)),
            "ring_count":      int(rdMolDescriptors.CalcNumRings(mol)),
            "aromatic_rings":  int(rdMolDescriptors.CalcNumAromaticRings(mol)),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 3. RO5 + Veber rule flagging
# ---------------------------------------------------------------------------

def apply_ro5(desc_df: pd.DataFrame) -> pd.DataFrame:
    """Add pass/fail columns for RO5 and Veber rules."""
    df = desc_df.copy()

    # RO5 individual rules
    df["pass_mw"]   = df["mw"]       <= 500
    df["pass_hbd"]  = df["hbd"]      <= 5
    df["pass_hba"]  = df["hba"]      <= 10
    df["pass_logp"] = df["logp"]     <= 5

    # RO5 aggregate
    ro5_cols = ["pass_mw", "pass_hbd", "pass_hba", "pass_logp"]
    df["ro5_violations"] = (~df[ro5_cols]).sum(axis=1).astype(int)
    df["passes_ro5"]     = df["ro5_violations"] <= 1

    # Veber rules
    df["pass_tpsa"]     = df["tpsa"]     <= 140
    df["pass_rotbonds"] = df["rotbonds"] <= 10
    df["passes_veber"]  = df["pass_tpsa"] & df["pass_rotbonds"]

    return df


# ---------------------------------------------------------------------------
# 4. Violation summary (stdout)
# ---------------------------------------------------------------------------

def summarize_violations(ro5_df: pd.DataFrame) -> None:
    """Print per-compound violation summary."""
    rule_labels = {
        "pass_mw":   ("MW",   "mw",      500),
        "pass_hbd":  ("HBD",  "hbd",     5),
        "pass_hba":  ("HBA",  "hba",     10),
        "pass_logp": ("LogP", "logp",    5),
    }

    print("RO5 Violation Summary")
    print("=" * 56)
    for _, row in ro5_df.iterrows():
        failed = []
        for col, (label, val_col, limit) in rule_labels.items():
            if not row[col]:
                failed.append(f"{label} ({row[val_col]} > {limit})")
        n = int(row["ro5_violations"])
        detail = ", ".join(failed) if failed else "none"
        print(f"  {row['compound_name']:<20}  {n} violation{'s' if n != 1 else ''}:  {detail}")

    n_pass = int(ro5_df["passes_ro5"].sum())
    n_total = len(ro5_df)
    n_veber = int(ro5_df["passes_veber"].sum())
    print(f"\nResult: {n_pass}/{n_total} compounds pass RO5 (≤ 1 violation)")
    print(f"Veber:  {n_veber}/{n_total} compounds pass (TPSA ≤ 140 AND RotBonds ≤ 10)")


# ---------------------------------------------------------------------------
# 5. Property bar charts (2x2)
# ---------------------------------------------------------------------------

def plot_property_bars(ro5_df: pd.DataFrame, output_path: str) -> None:
    """2x2 bar chart: MW, HBD, HBA, LogP vs RO5 limits."""
    if ro5_df.empty:
        print("No valid compounds — skipping property bars plot.")
        return

    panels = [
        ("mw",   "pass_mw",   500, "Molecular Weight (Da)",   "MW ≤ 500"),
        ("hbd",  "pass_hbd",  5,   "H-Bond Donors",           "HBD ≤ 5"),
        ("hba",  "pass_hba",  10,  "H-Bond Acceptors",        "HBA ≤ 10"),
        ("logp", "pass_logp", 5,   "cLogP",                   "LogP ≤ 5"),
    ]

    names = [n[:14] for n in ro5_df["compound_name"]]
    fig, axes = plt.subplots(2, 2, figsize=(13, 8))
    axes_flat = [axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]]

    for ax, (val_col, pass_col, limit, ylabel, title) in zip(axes_flat, panels):
        vals   = ro5_df[val_col].tolist()
        passes = ro5_df[pass_col].tolist()
        colors = ["#27ae60" if p else "#e74c3c" for p in passes]
        x = range(len(names))

        bars = ax.bar(x, vals, color=colors, edgecolor="white", linewidth=0.8)
        ax.axhline(limit, color="#2c3e50", linestyle="--", linewidth=1.2,
                   label=f"RO5 limit ({limit})")

        # Value labels above bars
        for bar, val in zip(bars, vals):
            offset = limit * 0.02
            ax.text(bar.get_x() + bar.get_width() / 2,
                    bar.get_height() + offset,
                    str(val), ha="center", va="bottom", fontsize=8.5, fontweight="bold")

        ax.set_xticks(list(x))
        ax.set_xticklabels(names, fontsize=9)
        ax.set_ylabel(ylabel, fontsize=9)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.legend(fontsize=8)
        ax.set_ylim(0, max(vals + [limit]) * 1.22)
        ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle("Lipinski RO5 Property Profiles — KRAS G12C Inhibitors",
                 fontsize=13, fontweight="bold", y=1.01)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Property bars saved: {output_path}")


# ---------------------------------------------------------------------------
# 6. Combined radar + heatmap (ro5_summary.png)
# ---------------------------------------------------------------------------

def plot_radar_and_heatmap(ro5_df: pd.DataFrame, output_path: str) -> None:
    """
    Single PNG with two panels:
    Left:  Radar chart — 4 RO5 axes normalized to limit=1.0
    Right: Pass/fail heatmap — rows=compounds, cols=rules
    """
    if ro5_df.empty:
        print("No valid compounds — skipping radar/heatmap plot.")
        return

    fig = plt.figure(figsize=(17, 7))
    ax_radar = fig.add_subplot(1, 2, 1, polar=True)
    ax_heat  = fig.add_subplot(1, 2, 2)

    # ------------------------------------------------------------------
    # Radar chart
    # ------------------------------------------------------------------
    props  = ["mw",   "hbd", "hba", "logp"]
    limits = [500.0,  5.0,   10.0,  5.0]
    labels = ["MW/500", "HBD/5", "HBA/10", "LogP/5"]
    colors = ["#2196F3", "#4CAF50", "#F44336", "#FF9800", "#9C27B0"]

    N = len(props)
    angles = [n / float(N) * 2 * np.pi for n in range(N)]
    angles += angles[:1]  # close polygon

    # Start at top, go clockwise
    ax_radar.set_theta_offset(np.pi / 2)
    ax_radar.set_theta_direction(-1)

    # Compute all normalized values to set y-axis limit
    all_norms = []
    for _, row in ro5_df.iterrows():
        for p, lim in zip(props, limits):
            all_norms.append(row[p] / lim)
    y_max = max(1.6, max(all_norms) * 1.15)
    ax_radar.set_ylim(0, y_max)

    # Draw compounds
    for i, (_, row) in enumerate(ro5_df.iterrows()):
        values = [row[p] / lim for p, lim in zip(props, limits)]
        values += values[:1]
        color = colors[i % len(colors)]
        name = row["compound_name"]
        ax_radar.plot(angles, values, color=color, linewidth=1.8, label=name)
        ax_radar.fill(angles, values, color=color, alpha=0.10)

    # RO5 boundary circle at 1.0
    boundary = [1.0] * (N + 1)
    ax_radar.plot(angles, boundary, color="#2c3e50", linestyle="--",
                  linewidth=1.2, label="RO5 limit (1.0×)")

    # Axis labels and grid
    ax_radar.set_xticks(angles[:-1])
    ax_radar.set_xticklabels(labels, fontsize=10, fontweight="bold")
    ax_radar.set_yticks([0.5, 1.0, 1.5])
    ax_radar.set_yticklabels(["0.5×", "1.0×", "1.5×"], fontsize=7.5, color="#666666")
    ax_radar.yaxis.grid(True, linestyle="--", alpha=0.4)

    ax_radar.legend(loc="upper right", bbox_to_anchor=(1.4, 1.15), fontsize=8.5,
                    frameon=True)
    ax_radar.set_title("RO5 Radar\n(normalized to limit = 1.0)",
                       fontsize=10, fontweight="bold", pad=18)

    # ------------------------------------------------------------------
    # Heatmap
    # ------------------------------------------------------------------
    hm_cols = ["pass_mw", "pass_hbd", "pass_hba", "pass_logp", "pass_tpsa", "pass_rotbonds"]
    hm_labels = ["MW", "HBD", "HBA", "LogP", "TPSA", "RotBonds"]

    matrix = ro5_df.set_index("compound_name")[hm_cols].astype(int)
    matrix.columns = hm_labels

    annot = matrix.map(lambda x: "✓" if x else "×")

    sns.heatmap(
        matrix,
        ax=ax_heat,
        cmap=["#ffcccc", "#ccffcc"],
        vmin=0,
        vmax=1,
        annot=annot,
        fmt="",
        linewidths=0.6,
        linecolor="#dee2e6",
        cbar=False,
        annot_kws={"size": 15},
    )

    ax_heat.set_title("RO5 / Veber Pass-Fail Matrix",
                      fontsize=11, fontweight="bold", pad=12)
    plt.setp(ax_heat.get_xticklabels(), rotation=0, fontsize=10)
    plt.setp(ax_heat.get_yticklabels(), rotation=0, fontsize=10)
    ax_heat.set_xlabel("")
    ax_heat.set_ylabel("")

    # Column annotations: show rule thresholds below x-axis labels
    thresholds = ["≤500", "≤5", "≤10", "≤5", "≤140", "≤10"]
    for i, (label, thresh) in enumerate(zip(hm_labels, thresholds)):
        ax_heat.text(i + 0.5, len(ro5_df) + 0.55, thresh,
                     ha="center", va="top", fontsize=7.5, color="#555555")

    fig.suptitle("Lipinski RO5 Summary — KRAS G12C Inhibitors",
                 fontsize=13, fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"RO5 summary plot saved: {output_path}")


# ---------------------------------------------------------------------------
# 7. Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Lipinski RO5 + Drug-likeness Filter Suite",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True, help="Path to compound CSV")
    parser.add_argument("--output-dir", default="output", help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # Pipeline
    df = load_compounds(args.input)

    if df.empty:
        print("No valid compounds — writing empty CSV and exiting.")
        empty_cols = [
            "compound_name", "smiles", "mw", "hbd", "hba", "logp", "tpsa",
            "rotbonds", "heavy_atoms", "ring_count", "aromatic_rings",
            "pass_mw", "pass_hbd", "pass_hba", "pass_logp",
            "ro5_violations", "passes_ro5",
            "pass_tpsa", "pass_rotbonds", "passes_veber",
        ]
        pd.DataFrame(columns=empty_cols).to_csv(
            os.path.join(args.output_dir, "ro5_results.csv"), index=False
        )
        return

    desc_df = compute_descriptors(df)
    ro5_df  = apply_ro5(desc_df)

    # Save CSV (drop mol column — already absent from desc_df)
    csv_path = os.path.join(args.output_dir, "ro5_results.csv")
    ro5_df.to_csv(csv_path, index=False)
    print(f"\nResults saved: {csv_path}")

    # Stdout summary
    print()
    summarize_violations(ro5_df)

    # Plots
    print()
    bars_path = os.path.join(args.output_dir, "property_distributions.png")
    plot_property_bars(ro5_df, bars_path)

    radar_path = os.path.join(args.output_dir, "ro5_summary.png")
    plot_radar_and_heatmap(ro5_df, radar_path)

    print("\nDone.")


if __name__ == "__main__":
    main()
