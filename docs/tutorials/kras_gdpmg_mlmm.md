# KRAS (4LDJ) GDP–Mg²⁺ Hybrid ML/MM (MACE-Polar): Walkthrough

This tutorial walks through running a **Hybrid ML/MM** simulation of human **KRAS** (UniProt **P01116**, PDB **4LDJ**, residues **1–169**, **WT** or **G12D**) bound to guanosine diphosphate (**GDP**) and its coordinating magnesium ion ($\text{Mg}^{2+}$) inside the same **`kras-example`** project folder as [Tutorials 01–03](kras_gdpmg_colab.md).

The reactive cofactor center (**`GDP³⁻` + `Mg²⁺`**, `41` atoms, formal charge **`−1`** auto-derived from the AMBER topology) is modeled with the polarizable **`mace-polar-1-small`** neural interatomic potential via **OpenMM-ML**, while the surrounding KRAS protein, OPC 4-point water box, and physiological ions remain under **AMBER `ff19SB`**. Everything runs cleanly at the user level (no `sudo` required) on either a **Google Colab T4 GPU** or a **local/HPC NVIDIA GPU** using one standalone installer ([`setup.sh`](../../src/colabmda/mlip/setup.sh)) and one standalone script ([`mlip.py`](../../src/colabmda/mlip/mlip.py)).

---

Outputs appear after each stage. Paths are relative to the project root unless stated otherwise.

---

## 1. Connect to Google Colab (or Local GPU)

### Browser-only option
For browser use on Google Colab, select a GPU runtime (`T4` or better), mount Google Drive from the **Files** panel, open the **Terminal** panel, and run Sections 2–5 directly.

### Local or HPC GPU option
Run Sections 2–5 directly in your Linux/WSL2 terminal or Slurm GPU allocation with no Colab session required.

### 1.1. Launch Cloud GPU (CLI option)
From your local terminal (with `cmda` and `google-colab-cli` installed):

```bash
# 1. Launch a Colab T4 GPU instance:
colab new -s mlip --gpu T4

# 2. Mount Google Drive for persistent checkpoints:
colab drivemount --session mlip

# 3. Enter the Colab terminal:
colab ssh -s mlip
```

---

## 2. Environment Setup & Project Folder

`src/colabmda/mlip/setup.sh` creates an isolated user-level **`mlip`** conda environment with CUDA-matched **OpenMM**, **OpenMM-Torch**, **OpenMM-ML**, **MACE**, and **MDAnalysis**, without modifying your existing `cmda` or `screen` environments:

```bash
# 1. Install the standalone MLIP environment (skip if already installed on this machine):
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/mlip/setup.sh)"

# 2. Activate the environment in this terminal:
source "${COLABMDA_CONDA_ROOT:-$HOME/miniforge3}/etc/profile.d/conda.sh"
conda activate mlip
```

> [!NOTE]
> **HPC Storage:** Keep Conda in persistent storage (`~/miniforge3` by default; if `$HOME` quota is small, set `export COLABMDA_CONDA_ROOT=/your/persistent/path/miniforge3` before running `setup.sh` — avoid purged scratch for software installs).

---

## 3. Prerequisite: Classical Preparation & Equilibration

Hybrid ML/MM starts directly from the equilibrated classical `gdp_1mg` box built in [Tutorial 02 (KRAS Holo MD)](kras_gdpmg_colab.md):
- `data/gdp_1mg/simulation/WT/prep/system.prmtop`
- `data/gdp_1mg/simulation/WT/prep/system.inpcrd`
- `data/gdp_1mg/simulation/WT/eq/npt.state.xml`

> [!NOTE]
> Running classical production MD (`cmda sim md`) is **optional** before running `mlip.py`. Only `cmda prep` and 24-stage classical `cmda sim eq` (`eq/npt.state.xml`) are required.

Navigate to the **`kras-example`** project folder where you ran Tutorial 02:

**On Google Colab (with Drive mounted):**

```bash
cd /content/drive/MyDrive/research/projects/kras-example
```

**On Local Linux / WSL2 / HPC** *(or `cd` into your chosen project path)*:

```bash
cd ~/research/projects/kras-example
```

---

## 4. Hybrid ML/MM Partition & Protocol

| Component | Region | Representation | Key Details |
| :--- | :--- | :--- | :--- |
| **Cofactor Active Site** | ML | `mace-polar-1-small` (`OpenMM-ML`) | `GDP + MG` (`41` atoms), auto-detected with formal charge **`−1`** (`GDP³⁻ + Mg²⁺`), `multiplicity=1` |
| **Protein & Solvent** | MM | AMBER `ff19SB` + OPC 4-pt water | `KRAS (4LDJ, 1–169)` + 150 mM NaCl (`48,831` total atoms); OPC `EPW` virtual-site safeguard enabled |
| **ML/MM Coupling** | Hybrid | Mechanical embedding | Barostat stripped (box volume pre-equilibrated by classical NPT) |
| **Pre-MD Relaxation** | NVT | 50-step EM + `5.0 ps` NVT (`300 K`) | Smoothly adapts classical GDP/Mg²⁺ geometry to MACE forces (`dt = 1.0 fs`) |

---

## 5. Run Hybrid ML/MM

### 5.1. Quick Software Test (`~1–2 min` on Colab T4)

Verify the full ML/MM pipeline (`0.2 ps` NVT relaxation + `0.5 ps` production across two `0.25 ps` chunks + merge + 300-DPI figures) before launching a full nanosecond run:

```bash
SOFTWARE_TEST=1 MLIP_STATE=gdp_1mg MLIP_VARIANT=WT python -m colabmda.mlip.mlip
```

<details open>
<summary><b>Verified Colab T4 Output (`SOFTWARE_TEST=1`, `gdp_1mg/WT`)</b></summary>

```text
[MLIP] Chunk 0001/0002 committed (0.250 ps | 0.73 ns/day)
[MLIP] Chunk 0002/0002 committed (0.500 ps | 0.74 ns/day)
[MLIP] Complete. Summary written to data/gdp_1mg/analysis/WT/mlip/r1/tables/summary.txt
```

Summary (`data/gdp_1mg/analysis/WT/mlip/r1/tables/summary.txt`):

```text
model=mace-polar-1-small
ligand=GDP
platform=OpenCL
ml_atoms=41
ml_charge=-1
frames=10
total_ps=0.500
ca_rmsd_mean_nm=0.0371
atp_rmsd_mean_nm=0.0453
mg_min_o_atp_nm=0.1963
max_atp_bond_nm=0.1733
ns_per_day=0.74
```

Key physical checks: **`ml_atoms=41`** (40 GDP + 1 Mg²⁺), **`ml_charge=-1`**, tight first-shell **`Mg²⁺–GDP O` coordination (`1.96 Å`)**, and intact covalent GDP bond lengths (**`1.73 Å` max**).

</details>

### 5.2. Full 1.0 ns Production Run (Disconnect-Resumable)

Run `1.0 ns` of chunked NVT Hybrid ML/MM (`50 ps` per committed chunk) for **WT** and optionally **G12D**:

```bash
# Wild-Type (5.0 ps ML/MM NVT eq -> 1.0 ns in 50 ps chunks -> merge -> CSV & 300-DPI PNGs):
MLIP_STATE=gdp_1mg MLIP_VARIANT=WT python -m colabmda.mlip.mlip

# Optional: run G12D mutant in the same project:
# MLIP_STATE=gdp_1mg MLIP_VARIANT=G12D python -m colabmda.mlip.mlip
```

If Colab disconnects mid-run, re-running the exact same command skips completed equilibration and committed chunks (`chunks/0001.dcd`, `chunks/0002.dcd`, ...) and resumes seamlessly from `state.xml`.

### Environment Overrides

| Variable | Default | Purpose |
| :--- | :--- | :--- |
| `MLIP_STATE` | `atpmg` | State folder under `data/` (set `gdp_1mg` for KRAS) |
| `MLIP_VARIANT` | `WT` | Variant folder (`WT`, `G12D`, etc.) |
| `MLIP_RUN` | `r1` | Replica folder under `mlip/` |
| `MLIP_MODEL` | `mace-polar-1-small` | `OpenMM-ML` potential (`mace-polar-1-small` or `mace-off23-small`) |
| `MLIP_RESNAMES` | Auto-detected | Optional comma-separated ML residue override (e.g. `GDP,MG`, `GTP,MG`, `ATP,MG`) |
| `MLIP_TOTAL_NS` | `1.0` | Total ML/MM production time (ns) |

<details>
<summary><b>View MLIP stage outputs</b></summary>

```text
data/gdp_1mg/
├── simulation/WT/mlip/r1/
│   ├── npt.state.xml          # Starting classical NPT snapshot copied from eq/
│   ├── state.xml              # Latest committed ML/MM state (auto-resume point)
│   ├── eq/
│   │   ├── eq.pdb             # ML/MM relaxed solute coordinates (KRAS + GDP + Mg2+)
│   │   ├── nvt.state.xml      # Post-ML/MM NVT equilibrated state
│   │   └── nvt.log            # ML/MM NVT thermodynamics and active-site trace (CSV)
│   ├── chunks/
│   │   ├── 0001.dcd           # Committed solute trajectory chunk (%04d)
│   │   └── 0001.log           # Matching per-frame thermo and active-site metrics (CSV)
│   └── merge/
│       ├── stripped.dcd       # Merged solute trajectory across all chunks
│       └── stripped.pdb       # Matching solute topology coordinates
└── analysis/WT/mlip/r1/
    ├── tables/
    │   ├── active_site.csv    # Per-frame Mg2+–P_alpha, Mg2+–P_beta, Mg2+–GDP O, max bond
    │   ├── rmsd.csv           # Backbone C-alpha RMSD, Rg, and GDP heavy-atom RMSD
    │   ├── summary.csv        # Mean summary metrics
    │   └── summary.txt        # Human-readable summary report
    └── figures/
        ├── thermo_rmsd.png    # Temperature, C-alpha RMSD, and GDP pocket stability (300 DPI)
        ├── mg_coord.png       # Mg2+–P_alpha, Mg2+–P_beta, and Mg2+–GDP O distances (300 DPI)
        └── active_site.png    # Mg2+–GDP O, max GDP covalent bond, and backbone Rg (300 DPI)
```

Stage logs live outside `data/` in `logs/gdp_1mg/simulation/WT/mlip/r1/mlip.log` and `logs/gdp_1mg/analysis/WT/mlip/r1/analysis.log`.

</details>

---

## 6. Inspect Results & Visualize in PyMOL

Inspect `data/gdp_1mg/analysis/WT/mlip/r1/tables/summary.txt` and the three 300-DPI PNG figures under `figures/`. To inspect the merged ML/MM trajectory locally in PyMOL:

```bash
# If run on Colab, pull deliverables locally first:
# cmda pull -s mlip --traj

pymol data/gdp_1mg/simulation/WT/mlip/r1/merge/stripped.pdb data/gdp_1mg/simulation/WT/mlip/r1/merge/stripped.dcd
```

Inside PyMOL:

```pymol
hide everything
show cartoon, polymer.protein
color slate, polymer.protein
show sticks, resn GDP
show spheres, resn MG
color magenta, resn MG
select p_loop_mg, resi 12+16+17+35+57
show sticks, p_loop_mg
```

When finished on Colab, terminate the session:

```bash
colab stop -s mlip
```

> [!TIP]
> For kinase **ATP–$\text{Mg}^{2+}$** systems (`ml_charge = -2`), see the companion [CDKL5 ATP–Mg²⁺ Hybrid ML/MM walkthrough](cdkl5_atpmg_mlmm.md).

---

## Complete project directory structure

<details>
<summary><b>Click to expand the complete native project tree</b></summary>

```text
/content/drive/MyDrive/research/projects/kras-example/
├── data/
│   └── gdp_1mg/
│       ├── structure/P01116_4LDJ/
│       │   ├── raw/
│       │   ├── donors/4LDJ/
│       │   └── variants/WT/
│       ├── simulation/WT/
│       │   ├── prep/{model.pdb, solvated.pdb, system.prmtop, system.inpcrd}
│       │   ├── eq/{eq.pdb, npt.state.xml, nvt.state.xml, system.xml}
│       │   └── mlip/r1/
│       │       ├── npt.state.xml
│       │       ├── state.xml
│       │       ├── eq/{eq.pdb, nvt.state.xml, nvt.log}
│       │       ├── chunks/{0001.dcd, 0001.log, ...}
│       │       └── merge/{stripped.dcd, stripped.pdb}
│       └── analysis/WT/mlip/r1/
│           ├── tables/{active_site.csv, rmsd.csv, summary.csv, summary.txt}
│           └── figures/{active_site.png, mg_coord.png, thermo_rmsd.png}
└── logs/
    └── gdp_1mg/
        ├── simulation/WT/mlip/r1/mlip.log
        └── analysis/WT/mlip/r1/analysis.log
```

</details>

---

## Acknowledgements
- [OpenMM](https://openmm.org), [OpenMM-ML](https://github.com/openmm/openmm-ml), & [OpenMM-Torch](https://github.com/openmm/openmm-torch)
- [MACE](https://github.com/ACEsuit/mace) & [PyTorch](https://pytorch.org)
- [AmberTools](https://ambermd.org/AmberTools.php) & [MDAnalysis](https://www.mdanalysis.org)
- [Google Colab](https://colab.research.google.com) & [Miniforge/Conda](https://github.com/conda-forge/miniforge)

---

## Citation

If you use ColabMDA in your research, please cite the underlying studies:

> Paul SK, Saddam M, Rahaman KA, Choi JG, Lee SS, Hasan M. **Molecular modeling, molecular dynamics simulation, and essential dynamics analysis of grancalcin: An upregulated biomarker in experimental autoimmune encephalomyelitis mice.** *Heliyon*. 2022 Oct 23;8(10):e11232. doi: [10.1016/j.heliyon.2022.e11232](https://doi.org/10.1016/j.heliyon.2022.e11232). PMID: 36340004; PMCID: PMC9626934.
>
> [![Cited by](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.openalex.org%2Fworks%2Fhttps%3A%2F%2Fdoi.org%2F10.1016%2Fj.heliyon.2022.e11232&query=%24.cited_by_count&label=cited%20by&color=blue)](https://doi.org/10.1016/j.heliyon.2022.e11232)
>
> Paul SK, Saddam M, Tabassum N, Hasan M. **Molecular dynamics simulation of wild and mutant proteasome subunit beta type 8 (PSMB8) protein: Implications for restoration of inflammation in experimental autoimmune encephalomyelitis pathogenesis.** *Heliyon*. 2024 Dec 15;11(1):e41166. doi: [10.1016/j.heliyon.2024.e41166](https://doi.org/10.1016/j.heliyon.2024.e41166). PMID: 39802026; PMCID: PMC11719297.
>
> [![Cited by](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.openalex.org%2Fworks%2Fhttps%3A%2F%2Fdoi.org%2F10.1016%2Fj.heliyon.2024.e41166&query=%24.cited_by_count&label=cited%20by&color=blue)](https://doi.org/10.1016/j.heliyon.2024.e41166)
>
> Paul SK, Poudel P, Panday SK, Alexov E. **Decoding CDKL5 Deficiency Disorder: A Unified Molecular Mechanism for Diverse Disease-causing Genotypes.** *(Manuscript in revision).*

To cite the software archive directly:

> Paul SK. **ColabMDA: accessible cloud workflows for biomolecular modeling and machine learning.** Zenodo. doi: [10.5281/zenodo.24401155](https://doi.org/10.5281/zenodo.24401155).

```bibtex
@software{paul_colabmda_zenodo,
  author       = {Paul, Shamrat Kumar},
  title        = {ColabMDA: accessible cloud workflows for biomolecular modeling and machine learning},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24401155},
  url          = {https://doi.org/10.5281/zenodo.24401155}
}
```

---

<p align="center">
  <a href="../statistics.md"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fdownloads.json&label=Total%20Downloads&style=flat-square" alt="Total Downloads" /></a>
  <a href="https://pypi.org/project/colabmda/"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fpypi_downloads.json&label=PyPI%20Downloads&style=flat-square" alt="PyPI Downloads" /></a>
  <a href="https://github.com/paulshamrat/ColabMDA/releases"><img src="https://img.shields.io/github/downloads/paulshamrat/ColabMDA/total?label=GitHub%20Downloads&style=flat-square" alt="GitHub Release Downloads" /></a>
  <img src="https://komarev.com/ghpvc/?username=paulshamrat&repo=ColabMDA&label=Visitors&color=blue&style=flat-square" alt="Visitors" />
  <br />
  <sub>Repository active since April 8, 2023 &middot; PyPI &amp; traffic tracking started December 11, 2026 &middot; <a href="../statistics.md">Statistics</a></sub>
</p>
