# CDKL5 (4BGQ) ATP-Mg²⁺ Hybrid ML/MM (MACE-Polar): Walkthrough

This tutorial walks through running a **Hybrid ML/MM** simulation of human cyclin-dependent kinase-like 5 (**CDKL5**, UniProt **O76039**, PDB **4BGQ**, residues **1–303**) bound to adenosine triphosphate (**ATP**) and a coordinating magnesium ion ($\text{Mg}^{2+}$).

The reactive cofactor center (**ATP + $\text{Mg}^{2+}$**, formal charge **$-2$**) is modeled with the polarizable **`mace-polar-1-small`** machine learning interatomic potential (MLIP) via **OpenMM-ML**, while the surrounding protein, OPC 4-point water box, and physiological ions remain under **AMBER `ff19SB`**. Everything runs cleanly on either a **Google Colab T4 GPU** or a **local NVIDIA GPU** (tested on RTX 5070) using one standalone installer ([`setup.sh`](../../../src/colabmda/mlip/setup.sh)) and one standalone script ([`mlip.py`](../../../src/colabmda/mlip/mlip.py)).

---

Outputs appear after each stage. Paths are relative to the project root unless stated otherwise.

---

## 1. Connect to Google Colab (or Local GPU)

### Browser-only option
For browser use on Google Colab, use a GPU runtime (`T4` or better) and run the commands in Section 2 inside a notebook cell prefixed with `!` (or inside a Colab terminal).

### Local GPU option (e.g., RTX 5070)
Run Sections 2–6 directly in your local Linux/WSL2 terminal with no Colab session required.

### 1.1. Launch Cloud GPU (CLI option)
From your local terminal (with `cmda` and `google-colab-cli` installed):

```bash
# 1. Launch a Colab T4 GPU instance:
colab new -s mlip --gpu T4

# 2. Optional for persistent Drive storage (skip for quick ephemeral tests):
# colab drivemount --session mlip

# 3. Enter the Colab terminal:
colab ssh -s mlip
```

---

## 2. Environment Setup

`src/colabmda/mlip/setup.sh` creates an isolated **`mlip`** conda environment with CUDA-matched **OpenMM**, **OpenMM-Torch**, **OpenMM-ML**, **MACE**, and **MDAnalysis**, without touching your existing `cmda` environment:

```bash
# 1. Install the standalone MLIP environment (works on Colab T4 and local RTX GPUs):
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/mlip/setup.sh)"

# 2. Activate the environment in this terminal:
source ~/miniforge3/etc/profile.d/conda.sh
conda activate mlip
```

The installer creates an isolated Python 3.12 **`mlip`** conda environment with unified **`OpenMM`**, **`openmmtorch`**, **`openmmml`**, **`mace-torch`**, and **`MDAnalysis`** wheels, configures shared-library activation hooks (`LD_LIBRARY_PATH` for Torch and OpenMM plugins), and runs a post-install import and platform check.

---

## 3. Prerequisite: Classical Preparation & Equilibration

Hybrid ML/MM starts from the equilibrated classical box generated in the [CDKL5 ATP-Mg tutorial](cdkl5_atpmg.md):
- `data/atpmg/simulation/WT/prep/system.prmtop`
- `data/atpmg/simulation/WT/prep/system.inpcrd`
- `data/atpmg/simulation/WT/eq/npt.state.xml`

> [!NOTE]
> Running classical production MD (`cmda sim md`) is **optional** before running `mlip.py`. Only `prep` and 24-stage classical `eq` (`eq/npt.state.xml`) are required.

Navigate to your project folder:

```bash
cd ~/research/projects/cmda-example
```

---

## 4. Hybrid ML/MM Partition & Protocol

| Component | Region | Representation | Key Details |
| :--- | :--- | :--- | :--- |
| **Cofactor Active Site** | ML | `mace-polar-1-small` (`OpenMM-ML`) | `ATP + MG`, charge `-2` derived from `NonbondedForce`, `multiplicity=1` |
| **Protein & Solvent** | MM | AMBER `ff19SB` + OPC 4-pt water | `CDKL5 (4BGQ, 1–303)` + Na⁺/Cl⁻; OPC `EPW` virtual-site safeguard enabled |
| **ML/MM Coupling** | Hybrid | Mechanical embedding | Barostat stripped (volume pre-equilibrated by classical NPT) |
| **Pre-MD Relaxation** | NVT | 50-step EM + `5.0 ps` NVT (`300 K`) | Smoothly adapts classical ATP/Mg geometry to MACE forces (`dt = 1.0 fs`) |

---

## 5. Run Hybrid ML/MM

### 5.1. Download & Quick Software Test
Download the single zero-flag script into your project folder and run a fast test (`0.2 ps` NVT relaxation + `0.5 ps` production across two `0.25 ps` chunks):

```bash
# 1. Download mlip.py into your project root:
curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/mlip/mlip.py -o mlip.py

# 2. Run scaled software test (~1-2 minutes on GPU):
SOFTWARE_TEST=1 python mlip.py
```

### 5.2. Full 1.0 ns Production Run (Auto-Resuming)
Run production directly with no flags:

```bash
# Runs 5.0 ps ML/MM NVT equilibration -> 1.0 ns chunked MD (50 ps/chunk) -> merge -> CSV & 300 DPI PNGs:
python mlip.py
```

If your session disconnects mid-run, re-running `python mlip.py` automatically skips completed equilibration and committed chunks (`chunks/0001.dcd`, `chunks/0002.dcd`, ...) and resumes from `state.xml`.

To customize the run without CLI subcommands, edit the top settings in `mlip.py` (or pass environment overrides such as `MLIP_TOTAL_NS=2.0 MLIP_RUN=r2 python mlip.py`):

| Variable | Default | Purpose |
| :--- | :--- | :--- |
| `STATE` (`MLIP_STATE`) | `atpmg` | Simulation state folder under `data/` |
| `VARIANT` (`MLIP_VARIANT`) | `WT` | Variant folder (`WT`, `L119R`, etc.) |
| `RUN` (`MLIP_RUN`) | `r1` | Replica folder under `mlip/` |
| `MODEL` (`MLIP_MODEL`) | `mace-polar-1-small` | `OpenMM-ML` potential (`mace-polar-1-small` or `mace-off23-small`) |
| `TOTAL_NS` (`MLIP_TOTAL_NS`) | `1.0` | Total ML/MM production time (ns) |

<details>
<summary><b>View MLIP stage outputs</b></summary>

```text
data/atpmg/
├── simulation/WT/mlip/r1/
│   ├── npt.state.xml          # Starting classical NPT snapshot copied from eq/
│   ├── state.xml              # Latest committed ML/MM state (auto-resume point)
│   ├── eq/
│   │   ├── eq.pdb             # ML/MM relaxed solute coordinates (protein + ATP + Mg)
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
    │   ├── active_site.csv    # Per-frame Mg2+ coordination and catalytic salt-bridge series
    │   ├── rmsd.csv           # Backbone C-alpha RMSD, Rg, and ATP heavy-atom RMSD
    │   ├── summary.csv        # Mean summary metrics
    │   └── summary.txt        # Human-readable summary report
    └── figures/
        ├── thermo_rmsd.png    # Temperature, C-alpha RMSD, and ATP stability (300 DPI)
        ├── mg_coord.png       # Mg2+ to ATP alpha/beta/gamma phosphorus distances (300 DPI)
        └── active_site.png    # Mg2+-ATP O, Mg2+-D153, and K42-E60 catalytic salt bridge (300 DPI)
```

Stage logs live outside `data/` in `logs/atpmg/simulation/WT/mlip/r1/mlip.log` and `logs/atpmg/analysis/WT/mlip/r1/analysis.log`.

</details>

---

## 6. Verified 1.0 ns Benchmarks & Active-Site Diagnostics

Reference results measured across **1.0 ns** NVT production at **300 K** on an NVIDIA RTX 5070 comparing classical AMBER (`ff19SB` / OPC / Hu24 ATP) against **`mace-polar-1-small` / AMBER ML/MM**:

| Metric (1.0 ns Mean) | Classical AMBER/Hu24 | MACE-Polar / AMBER ML/MM | Observation |
| :--- | :---: | :---: | :--- |
| **Temperature (K)** | `300.07 ± 1.14` | `300.20 ± 1.14` | Stable 300 K thermostatting |
| **Backbone Cα RMSD (nm)** | `0.153` | `0.136` | Improved global fold retention |
| **Backbone Cα Rg (nm)** | `2.048` | `2.055` | Preserved kinase domain compactness |
| **ATP Heavy-Atom RMSD (nm)** | `0.089` | `0.113` | Stable pocket pose |
| **Mg²⁺ – ATP O min (nm)** | `0.201` | `0.201` | Tight first-shell coordination (`2.01 Å`) |
| **Mg²⁺ – D153 Oδ min (nm)** | `0.207` | `0.205` | Preserved DFG Mg²⁺ binding (`2.05 Å`) |
| **Catalytic K42 Nζ – E60 Cδ (nm)** | `0.543` | `0.342` | Salt bridge stays intact (`3.42 Å` vs. `5.43 Å`) |
| **Max ATP Covalent Bond (nm)** | `0.170` | `0.184` | Intact cofactor bonds with no dissociation |
| **Throughput (ns/day)** | `64.46` | `2.44` | Practical nanosecond ML/MM sampling on single GPU |

---

## 7. Results & PyMOL Visualization

After the run completes, inspect `data/atpmg/analysis/WT/mlip/r1/tables/summary.txt` and open the three PNG plots under `data/atpmg/analysis/WT/mlip/r1/figures/`. To visualize the merged trajectory locally in PyMOL:

```bash
pymol data/atpmg/simulation/WT/mlip/r1/merge/stripped.pdb data/atpmg/simulation/WT/mlip/r1/merge/stripped.dcd
```

Inside PyMOL:

```pymol
hide everything
show cartoon, polymer.protein
color slate, polymer.protein
show sticks, resn ATP
show spheres, resn MG
color magenta, resn MG
select catalytic, resi 42+60+153
show sticks, catalytic
```

---

## Complete project directory structure

<details>
<summary><b>Click to expand the complete native project tree</b></summary>

```text
cmda-example/
├── mlip.py
├── data/
│   └── atpmg/
│       ├── structure/O76039_4BGQ/
│       │   ├── raw/
│       │   ├── donors/8FP5/
│       │   └── variants/WT/
│       ├── simulation/WT/
│       │   ├── prep/
│       │   │   ├── model.pdb
│       │   │   ├── solvated.pdb
│       │   │   ├── system.prmtop
│       │   │   └── system.inpcrd
│       │   ├── eq/
│       │   │   ├── eq.pdb
│       │   │   ├── npt.state.xml
│       │   │   ├── nvt.state.xml
│       │   │   └── system.xml
│       │   └── mlip/
│       │       └── r1/
│       │           ├── npt.state.xml
│       │           ├── state.xml
│       │           ├── eq/
│       │           │   ├── eq.pdb
│       │           │   ├── nvt.state.xml
│       │           │   └── nvt.log
│       │           ├── chunks/
│       │           │   ├── 0001.dcd
│       │           │   └── 0001.log
│       │           └── merge/
│       │               ├── stripped.dcd
│       │               └── stripped.pdb
│       └── analysis/WT/
│           └── mlip/
│               └── r1/
│                   ├── tables/
│                   │   ├── active_site.csv
│                   │   ├── rmsd.csv
│                   │   ├── summary.csv
│                   │   └── summary.txt
│                   └── figures/
│                       ├── active_site.png
│                       ├── mg_coord.png
│                       └── thermo_rmsd.png
└── logs/
    └── atpmg/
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
  <a href="../../statistics.md"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fdownloads.json&label=Total%20Downloads&style=flat-square" alt="Total Downloads" /></a>
  <a href="https://pypi.org/project/colabmda/"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fpypi_downloads.json&style=flat-square" alt="PyPI Downloads" /></a>
  <a href="https://github.com/paulshamrat/ColabMDA/releases"><img src="https://img.shields.io/github/downloads/paulshamrat/ColabMDA/total?label=GitHub%20Downloads&style=flat-square" alt="GitHub Release Downloads" /></a>
  <img src="https://komarev.com/ghpvc/?username=paulshamrat&repo=ColabMDA&label=Visitors&color=blue&style=flat-square" alt="Visitors" />
  <br />
  <sub>Repository active since April 8, 2023 &middot; PyPI &amp; traffic tracking started December 11, 2026 &middot; <a href="../../statistics.md">Statistics</a></sub>
</p>
