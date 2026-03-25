import sys
if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import rdMMPA


# ── Load ──────────────────────────────────────────────────────────────────────

def load_compounds(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    for col in ("compound_name", "smiles"):
        if col not in df.columns:
            sys.exit(f"ERROR: CSV must contain a '{col}' column.")
    if "pic50" not in df.columns and "ic50_nm" not in df.columns:
        sys.exit("ERROR: CSV must contain 'pic50' or 'ic50_nm'.")

    total = len(df)

    if "pic50" not in df.columns:
        df["pic50"] = np.nan
    if "ic50_nm" in df.columns:
        ic50 = pd.to_numeric(df["ic50_nm"], errors="coerce")
        valid = ic50 > 0
        computed = np.where(valid, 9 - np.log10(ic50.where(valid)), np.nan)
        df["pic50"] = df["pic50"].fillna(pd.Series(computed, index=df.index))
    df["pic50"] = pd.to_numeric(df["pic50"], errors="coerce")

    mols, smiles_ok = [], []
    for _, row in df.iterrows():
        smi = str(row["smiles"]).strip() if pd.notna(row["smiles"]) else ""
        mol = Chem.MolFromSmiles(smi) if smi else None
        mols.append(mol)
        smiles_ok.append(mol is not None)

    df["mol"] = mols
    df["_ok"] = smiles_ok
    n_bad_smi = (~df["_ok"]).sum()
    n_bad_act = (df["_ok"] & df["pic50"].isna()).sum()
    df = df[df["_ok"] & df["pic50"].notna()][
        ["compound_name", "smiles", "pic50", "mol"]
    ].reset_index(drop=True)

    print(f"Loaded {total} rows, {len(df)} valid, "
          f"{n_bad_smi} invalid/empty SMILES skipped, "
          f"{n_bad_act} missing activity dropped.")
    return df


# ── Fragment ──────────────────────────────────────────────────────────────────

def fragment_mol(mol, max_cuts: int = 1) -> list[tuple[str, str]]:
    """Return list of (core_smiles, rgroup_smiles) for single-cut fragmentation."""
    try:
        frags = rdMMPA.FragmentMol(mol, maxCuts=max_cuts, resultsAsMols=False)
    except Exception:
        return []
    results = []
    for frag in frags:
        if not isinstance(frag, (tuple, list)) or len(frag) < 2:
            continue
        core = frag[0]
        rgroup = frag[1]
        if core and rgroup:
            results.append((core, rgroup))
    return results


# ── Find MMPs ─────────────────────────────────────────────────────────────────

def find_mmps(df: pd.DataFrame, max_cuts: int = 1) -> pd.DataFrame:
    """
    Index fragments by core SMILES. Two compounds sharing a core = MMP.
    For each compound pair, keep the fragmentation with the largest abs_delta.
    Direction: always lower->higher activity (delta_pic50 positive).
    """
    core_index: dict[str, list] = defaultdict(list)
    for idx, row in df.iterrows():
        for core, rgroup in fragment_mol(row["mol"], max_cuts=max_cuts):
            core_index[core].append((idx, row["compound_name"], row["pic50"], rgroup))

    best: dict[tuple, dict] = {}

    for core, entries in core_index.items():
        if len(entries) < 2:
            continue
        for a in range(len(entries)):
            for b in range(a + 1, len(entries)):
                idx_a, name_a, pic50_a, rg_a = entries[a]
                idx_b, name_b, pic50_b, rg_b = entries[b]

                # Skip self-pairs and identity transformations
                if idx_a == idx_b or name_a == name_b or rg_a == rg_b:
                    continue

                if pic50_b >= pic50_a:
                    ci, cj = name_a, name_b
                    ri, rj = rg_a, rg_b
                    p_i, p_j = pic50_a, pic50_b
                else:
                    ci, cj = name_b, name_a
                    ri, rj = rg_b, rg_a
                    p_i, p_j = pic50_b, pic50_a

                delta = p_j - p_i
                abs_d = abs(delta)
                pair_key = (min(idx_a, idx_b), max(idx_a, idx_b))

                if pair_key not in best or abs_d > best[pair_key]["abs_delta"]:
                    best[pair_key] = {
                        "compound_i":     ci,
                        "compound_j":     cj,
                        "core_smiles":    core,
                        "rgroup_i":       ri,
                        "rgroup_j":       rj,
                        "transformation": f"{ri}>>{rj}",
                        "pic50_i":        round(p_i, 3),
                        "pic50_j":        round(p_j, 3),
                        "delta_pic50":    round(delta, 3),
                        "abs_delta":      round(abs_d, 3),
                    }

    rows = sorted(best.values(), key=lambda x: x["abs_delta"], reverse=True)
    return pd.DataFrame(rows)


# ── Plot ──────────────────────────────────────────────────────────────────────

def plot_summary(mmps_df: pd.DataFrame, output_path: Path) -> None:
    if mmps_df.empty:
        print("  No MMPs found — skipping plot.")
        return

    top = mmps_df.head(20)
    labels = [
        (t[:40] + "...") if len(t) > 40 else t
        for t in top["transformation"]
    ]
    deltas = top["delta_pic50"].tolist()
    annotations = (top["compound_i"] + " -> " + top["compound_j"]).tolist()
    colors = ["#2ca02c" if d > 0 else "#d62728" for d in deltas]

    n = len(top)
    fig, ax = plt.subplots(figsize=(10, max(3, n * 0.7)))
    bars = ax.barh(range(n), deltas, color=colors, edgecolor="white")
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("delta_pic50 (positive = improvement)")
    ax.set_title("MMP Transformations -- Ranked by |delta_pic50|", fontsize=12)
    ax.axvline(0, color="gray", linewidth=0.8, linestyle="--")
    ax.invert_yaxis()

    for bar, note in zip(bars, annotations):
        x = bar.get_width()
        ax.text(
            x + 0.05 if x >= 0 else x - 0.05,
            bar.get_y() + bar.get_height() / 2,
            note, va="center", ha="left" if x >= 0 else "right",
            fontsize=7, color="dimgray",
        )

    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ── CLI ───────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Matched molecular pair (MMP) analysis.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True,
                        help="CSV with compound_name, smiles, pic50/ic50_nm")
    parser.add_argument("--max-cuts", type=int, default=1,
                        help="Max bond cuts for MMP fragmentation")
    parser.add_argument("--output-dir", default="output", help="Output directory")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = load_compounds(Path(args.input))
    if len(df) < 2:
        print("Not enough valid compounds for MMP analysis.")
        pd.DataFrame().to_csv(output_dir / "mmps.csv", index=False)
        return

    print(f"Finding MMPs (maxCuts={args.max_cuts})...")
    mmps = find_mmps(df, max_cuts=args.max_cuts)

    csv_path = output_dir / "mmps.csv"
    mmps.to_csv(csv_path, index=False)
    print(f"  Saved: {csv_path} ({len(mmps)} MMPs)")

    if not mmps.empty:
        print("\nMMPs found (ranked by |delta_pic50|):")
        for _, row in mmps.iterrows():
            print(f"  {row['compound_i']:<20} vs {row['compound_j']:<20} "
                  f"delta_pic50={row['delta_pic50']:+.2f}  "
                  f"R: {str(row['rgroup_i'])[:20]} >> {str(row['rgroup_j'])[:20]}")
    else:
        print("  No MMPs found (no shared cores between compound pairs).")

    plot_summary(mmps, output_dir / "mmp_summary.png")


if __name__ == "__main__":
    main()
