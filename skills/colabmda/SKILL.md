---
name: colabmda
description: Run biomolecular modeling, point mutations, 24-stage OpenMM molecular dynamics equilibration, resume-safe production MD, hybrid MACE-Polar ML/MM, and trajectory analysis locally or on Google Colab using the `cmda` (`colabmda`) CLI.
---

# ColabMDA Agent Skill

Use this skill whenever the user asks to prepare protein structures, model wild-type or point-mutant variants, equilibrate or run OpenMM molecular dynamics (locally, on HPC Slurm, or on Google Colab GPUs), run hybrid ML/MM (`MACE-Polar`), or analyze/compare MD trajectories with `ColabMDA` (`cmda`).

## 1. Core Operational Rules for AI Agents

1. **Separate Project Workspace**: Always execute `cmda` inside a dedicated working directory (e.g., `~/research/projects/<name>` or `/content/<name>` on Colab), never inside the `ColabMDA` source repository.
2. **Non-Interactive Execution**: Append `</dev/null` when running `setup.sh` in automated/headless shells so license prompts never block stdin.
3. **Credential Hygiene**: Never embed `KEY_MODELLER` or cookies as literal strings in CLI commands, committed scripts, or logs. Read license keys strictly from pre-configured environment variables or local mode-`0600` files, or prepare models locally and upload coordinates only.
4. **Automated Colab Sessions**:
   - For automated agent validation on Google Colab via `google-colab-cli` (`colab`), run directly in ephemeral `/content/<project>` — **do not mount Google Drive** in unattended agent runs (Drive mounting requires interactive browser OAuth and throttles small-file I/O; Drive is for human multi-hour persistence).
   - Always terminate cloud GPU VMs after testing (`colab stop -s <session>`) so compute units are never wasted.
5. **Native Biophysical Data Tree**: Keep `data/` strictly free of `.json` or `.tsv` receipt clutter. Stage completion and provenance live in plain-text logs under `logs/<state>/`.

## 2. Environment Check & Installation

Check whether the `cmda` conda environment is already installed before running `setup.sh`:

```bash
source ~/miniforge3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate cmda
cmda --help
```

If missing, install the full OpenMM + AmberTools + `colabmda` environment:

```bash
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh)" </dev/null
source ~/miniforge3/etc/profile.d/conda.sh
conda activate cmda
```

To upgrade only the Python CLI package inside an existing environment:

```bash
pip install -U colabmda
```

## 3. End-to-End `cmda` Pipeline

Run stages in order from the project root (`--state` is typically `apo` or `atpmg`):

1. **Fetch archive & verify residue mapping**:
   ```bash
   cmda fetch --pdb-id 1L2Y --chain A --range 1 20 --state apo
   # With UniProt + mutant verification:
   cmda fetch --pdb-id 4LDJ --uniprot-id P01116 --chain A --range 1 169 --mutations G12D --state apo
   ```
2. **Model WT and point mutants** *(skip if using direct experimental coordinates without Modeller)*:
   ```bash
   cmda model --state apo --variant WT
   cmda model --state apo --variant G12D
   ```
3. **Prepare solvated Amber `ff19SB` + OPC water box (`tleap` + PROPKA pH 7.4)**:
   ```bash
   cmda prep --state apo --variant WT --salt 0.15
   ```
4. **Equilibrate**:
   - **Research production (mandatory full 24-stage NVT/NPT ladder + physical QC)**:
     ```bash
     cmda sim eq --state apo --variant WT
     ```
   - **Fast agent/CI verification (~1–2 min smoke test)**:
     ```bash
     cmda sim eq --state apo --variant WT --protocol quick --software-test
     ```
5. **Production MD (chunked & resume-safe — rerun the same command to resume from `prod.chk`)**:
   - **Research production**:
     ```bash
     cmda sim md --state apo --variant WT --replica r1 --total-ns 100
     ```
   - **Fast agent/CI verification**:
     ```bash
     cmda sim md --state apo --variant WT --replica r1 --steps 1000 --software-test
     ```
6. **Merge, PBC-autoimage & strip solvent**:
   ```bash
   cmda merge --state apo --variant WT --replicas r1
   ```
7. **Analyze & compare variants**:
   ```bash
   cmda analyze --state apo --variant WT --replicas r1
   cmda compare --state apo --variants WT,G12D
   ```
8. **Check status & expected deliverables**:
   ```bash
   cmda status --state apo --variant WT --replica r1
   ```
   Verify key outputs exist:
   - `data/<state>/simulation/<variant>/prep/system.prmtop`
   - `data/<state>/simulation/<variant>/eq/eq.pdb`
   - `data/<state>/simulation/<variant>/md/r1/merge/stripped.dcd`
   - `data/<state>/analysis/<variant>/eq/figures/qc.png`
   - `data/<state>/analysis/<variant>/md/r1/figures/` and `tables/`

## 4. Hybrid ML/MM (`MACE-Polar`) Workflow

Requires completed classical `prep` (`system.prmtop`, `system.inpcrd`) and `eq` (`eq/npt.state.xml`), plus the `mlip` conda environment (`src/colabmda/mlip/setup.sh`). Auto-detects `ATP`/`GDP`/`GTP`/`ADP` + `MG` and derives formal charge dynamically (`GDP³⁻ + Mg²⁺ = -1`, `ATP⁴⁻ + Mg²⁺ = -2`):

```bash
MLIP_STATE=gdp_1mg MLIP_VARIANT=WT python -m colabmda.mlip.mlip
# Quick verification (~1-2 min):
SOFTWARE_TEST=1 MLIP_STATE=gdp_1mg MLIP_VARIANT=WT python -m colabmda.mlip.mlip
```

## 5. Small-Molecule GPU Virtual Screening (`cmda screen`)

Uses an isolated user-level `screen` environment (`src/colabmda/screen/setup.sh`: `unidock`, `rdkit`, `meeko`, `colabmda`, optional `WITH_GNINA=1`). CPU stages (`dataset`, `prep`, `box`, `collect`) require zero GPU; only `dock` uses a GPU with automatic chunk resume:

```bash
cmda screen box --state gdp_1mg --variant WT --site switch2 --residues 12,61,68,95,96,99 --size 26
cmda screen dataset --name zinc20_eeaa --url https://files.docking.org/2D/EE/EEAA.smi --purchasability in_stock --limit 1000
cmda screen prep --name zinc20_eeaa --profile drug-like --chunk-size 250
cmda screen dock --state gdp_1mg --variant WT --site switch2 --library zinc20_eeaa --search-mode balance
cmda screen collect --state gdp_1mg --variant WT --site switch2 --library zinc20_eeaa --top-k 20 --medchem-only --diverse
```

Portable local/HPC wrapper: `examples/screen/screen.sh` (runs locally with `bash` or on HPC with `sbatch`).
