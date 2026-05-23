# Test Data

This directory contains templates and examples for input data.

---

## Input Structure Requirements

1. **Antibody-antigen complex structures** in Maestro format (`.maegz`)
2. Structures should be prepared using Schrödinger Protein Preparation Wizard
3. Complex should include antibody (heavy + light chains) and antigen/ligand

---

## Creating Your Variant List

**Step 1:** Copy the template:

```bash
cp variants.csv.template variants.csv
```

**Step 2:** Edit `variants.csv` with your actual structure paths:

```csv
variant_name,structure_path
control_antibody,/scratch/user/structures/control.maegz
variant_A,/scratch/user/structures/variant_A.maegz
variant_B,/scratch/user/structures/variant_B.maegz
```

### Structure Naming Conventions

- Use descriptive variant names (e.g., `wt`, `mut_Y50A`, `humanized_v1`)
- Paths should be absolute or relative to the workflow execution directory
- Ensure all `.maegz` files exist before running the pipeline

---

## Validating Your Setup

Before running production pipelines, test with a short simulation:

```bash
nextflow run workflows/production.nf \
  --variant_list variants.csv \
  --md_time_ns 1 \
  --md_replicates 1 \
  -profile test
```