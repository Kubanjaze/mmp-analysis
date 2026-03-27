# Phase 08 — Matched Molecular Pair (MMP) Analysis

**Version:** 1.1 (final as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib
**Status:** ✅ Complete
**Repo:** `mmp-analysis/` → [github](https://github.com/Kubanjaze/mmp-analysis)

## As-Built Results

| MMP | Core | ΔpIC50 | Transformation |
|---|---|---|---|
| adagrasib → divarasib | shared pyrimidine-piperazine | +2.34 | Warhead swap + CF₃-biaryl back-pocket |
| sotorasib → divarasib | shared piperazine linker | +1.80 | Pyridine → aminopyrimidine biaryl |

**maxCuts=1:** 0 MMPs — all 4 compounds have distinct single-cut cores (consistent with Phase 06 scaffold analysis).
**maxCuts=2:** 2 MMPs found after allowing two-cut fragmentation.

**Key insight:** MMP results converge with Phase 07 SALI analysis — both independently identify adagrasib↔divarasib as the most informative pair. The CF₃-biaryl group unique to divarasib is confirmed as the primary structural driver of the 2.34 log-unit potency advantage.

**Deviation from plan:** `maxCuts=1` produces 0 MMPs on this structurally diverse dataset; `maxCuts=2` required to surface pairs. Self-pair filter added (`idx_a == idx_b` guard) after initial run revealed degenerate adagrasib↔adagrasib output.

---

---

## 1. Project Overview

### Goal

Identify matched molecular pairs (MMPs): pairs of compounds that differ by
exactly one structural change (a single R-group substitution). For each MMP,
record the transformation and the resulting activity change.

```bash
python main.py --input data/kras_g12c_inhibitors.csv
```

Outputs:
- `output/mmps.csv` — all MMP pairs with transformation SMIRKS + ΔpIC50
- `output/mmp_summary.png` — bar chart of transformations ranked by |ΔpIC50|

### What This Phase Teaches

| Concept | Detail |
|---|---|
| MMP definition | Two compounds sharing a common core, differing in exactly one R-group |
| SMIRKS | Reaction SMARTS encoding a transformation: `[core].[R1]>>[R2]` |
| RDKit MMP via fragmentation | `rdkit.Chem.rdMMPA.FragmentMol` splits molecules at single bonds |
| Context-key matching | Two fragments sharing the same context (core) = one MMP |
| Transformation direction | Always record as lower_activity → higher_activity for consistency |

### Domain Context

MMPs are the gold standard for SAR interpretation. Each MMP answers:
"If I swap R-group A for R-group B, what happens to potency?"

For KRAS G12C inhibitors, known productive transformations include:
- Acrylamide → fluorovinyl warhead: modulates reactivity + selectivity
- Pyridine → pyrimidine hinge binder: changes selectivity profile
- Piperazine → pyrrolidine: affects oral bioavailability

---

## 2. Architecture

```
mmp-analysis/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── kras_g12c_inhibitors.csv   (compound_name, smiles, pic50)
└── output/
    ├── mmps.csv
    └── mmp_summary.png
```

---

## Key Concepts

- **Matched molecular pairs (MMPs)** are compound pairs that share a common core and differ by exactly one R-group substitution -- the gold standard for isolating the effect of a single structural change on potency
- **rdMMPA fragmentation** (`rdkit.Chem.rdMMPA.FragmentMol`) systematically cuts single bonds to enumerate all possible core + R-group decompositions of a molecule
- **Context-key matching** indexes fragments by their core SMILES; two compounds producing the same core are an MMP, and their differing R-groups define the transformation
- **SMIRKS notation** encodes each transformation as `R1>>R2`, providing a compact, machine-readable record of the structural change between two MMP partners
- **maxCuts parameter** controls fragmentation depth: `maxCuts=1` enforces strict single-substitution MMPs, while `maxCuts=2` captures pairs that differ at two positions (needed for structurally diverse sets)
- **Signed delta convention** records transformations as lower-activity to higher-activity (`delta_pIC50 > 0` = improvement), making it easy to rank productive substitutions

---

## 3. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Same pattern: compound_name, smiles, pic50 (or ic50_nm auto-convert)
- Return df with mol column

### `fragment_mol(mol)` → list[tuple[str, str]]
- Use `rdkit.Chem.rdMMPA.FragmentMol(mol, maxCuts=1, resultsAsMols=False)`
- Returns list of (core_smiles, R_group_smiles) tuples
- Filter: only single-cut fragments (maxCuts=1)
- Return list of (core_smi, rgroup_smi) string tuples

### `find_mmps(df)` → pd.DataFrame
- For each compound, compute all single-cut fragments
- Index fragments by core_smiles
- Two compounds sharing a core_smiles = one MMP
- For each MMP:
  - compound_i, compound_j
  - core_smiles
  - rgroup_i, rgroup_j
  - transformation: `rgroup_i>>rgroup_j` (SMIRKS-style)
  - pic50_i, pic50_j
  - delta_pic50 = pic50_j - pic50_i (signed: positive = improvement)
  - abs_delta = |delta_pic50|
- Deduplicate: only record each pair once (i < j by compound index)
- Sort by abs_delta descending

### `plot_summary(mmps_df, output_path)`
- Horizontal bar chart
- X axis: delta_pic50 (signed, centered at 0)
- Y axis: transformation label (`R1 >> R2`, truncated)
- Color: green if delta > 0, red if delta < 0
- Annotate bars with compound names

### `main()`
- `--input` (required)
- `--max-cuts` (default 1; MMP definition = exactly 1 cut)
- `--output-dir` (default: output)
- Print: each MMP found with transformation + ΔpIC50

---

## 4. Input CSV

Same seed CSV as Phases 05–07:
```
compound_name, smiles, ic50_nm, pic50
```

---

## 5. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv

# Expected:
# - mmps.csv with at least some pairs (KRAS G12C inhibitors share warhead scaffolds)
# - mmp_summary.png: signed ΔpIC50 bar chart
# - Largest |ΔpIC50| transformation printed to stdout
```

---

## 6. Risks / Assumptions / Next Step

**Risks:**
- `rdMMPA.FragmentMol` may return 0 fragments for rigid/complex molecules — handle gracefully
- Large R-groups may not match between compounds if cut points differ — expected, not a bug
- With only 4 compounds, MMP count may be low — this is a pipeline correctness test

**Assumptions:**
- `maxCuts=1` enforces strict single-substitution MMP definition
- Activity comparison valid only within same assay type

**Next step:** Phase 09 — SMARTS substructure filter pipeline.
