# mmp-analysis — Phase 08

Identify matched molecular pairs (MMPs): compound pairs differing by exactly
one R-group substitution. For each MMP, record the transformation and ΔpIC50.

## What it does

An MMP is two compounds sharing the same core scaffold with exactly one R-group
difference. MMPs are the gold standard for SAR interpretation — each one directly
answers: "If I swap R-group A for R-group B, what happens to potency?"

Transformations are always recorded as lower → higher activity (positive ΔpIC50).

## Inputs / Outputs

Input CSV required columns:
- `compound_name`
- `smiles`
- `pic50` (preferred) OR `ic50_nm` (auto-converted: `pic50 = 9 - log10(ic50_nm)`)

Outputs:
- `output/mmps.csv` — all MMP pairs: compound_i, compound_j, core_smiles, rgroup_i, rgroup_j, transformation, pic50_i, pic50_j, delta_pic50, abs_delta
- `output/mmp_summary.png` — signed ΔpIC50 bar chart per transformation

## Setup

### RDKit (recommended via conda)
```bash
conda create -n mmp-analysis python=3.11 rdkit -c conda-forge
conda activate mmp-analysis
pip install -r requirements.txt
```

### pip only
```bash
pip install rdkit
pip install -r requirements.txt
```

## Run

```bash
python main.py --input data/kras_g12c_inhibitors.csv
python main.py --help
```

## Populate SMILES

JDQ443 ships with a blank SMILES. Copy `canonical_smiles` from the Phase 05
PubChem fetch output into this CSV, then re-run.

## Notes

- Empty/invalid SMILES and missing activity rows are skipped without crashing
- `maxCuts=1` enforces strict single-substitution MMP definition
- When multiple fragmentations yield the same compound pair, the fragmentation
  with the largest |ΔpIC50| is kept
- With small N (< 10 compounds), MMP count may be low — expected behavior
- pIC50 values from different assays are not directly comparable
