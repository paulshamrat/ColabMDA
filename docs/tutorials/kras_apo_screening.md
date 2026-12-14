# KRAS (4LDJ) Apo State Small-Molecule Screening: Google Colab Walkthrough

> [!NOTE]
> **Updated Flagship Screening Tutorial:** For the unified KRAS **GDP–$\text{Mg}^{2+}$ Holo** screening walkthrough using a real purchasable **ZINC20 in-stock library** (`EEAA.smi`), see [Tutorial 03: KRAS (4LDJ) Small-Molecule GPU Virtual Screening](kras_gdpmg_screening.md). This Apo walkthrough remains available for unliganded receptor screening.

This tutorial provides a streamlined single-GPU virtual screening walkthrough for the **Apo state** of the **KRAS GTPase** (UniProt **P01116**, PDB **4LDJ** Chain A, **WT** and optional **G12D**, Switch-II pocket around residues **12, 61, 68, 95, 96, 99**), using **Uni-Dock** on a Google Colab T4 GPU with optional **GNINA** CNN rescoring.

Run the workflow on a **Google Colab cloud GPU** using either the browser terminal or the `colab` CLI. Libraries, receptor boxes, chunked docking archives, and ranked deliverables are saved to **Google Drive** under **`kras-example`** (continuing [Tutorial 01](kras_apo_colab.md)) so any Colab disconnect resumes seamlessly with one command. The exact same `cmda screen` commands also run at the user level (no `sudo` required) on local Linux/WSL2 GPUs (`bash examples/screen/screen.sh`) and HPC clusters (`sbatch examples/screen/screen.sh`).

---

Outputs are shown after each stage. The complete directory tree is collapsed at the end of this tutorial. Paths are relative to the project root unless stated otherwise.

---

## 1. Connect to Google Colab

### Browser-only option

You can run this tutorial entirely in your browser without installing WSL2 or software on your computer.

1. Open [Google Colab](https://colab.research.google.com/) and create a notebook.
2. Select a GPU (`T4` or better) under **Runtime → Change runtime type** and connect to the runtime.
3. Mount Google Drive from the **Files** panel, approve access, and open the **Terminal** panel.
4. Skip Sections 1.1 and 1.2. Continue with **Section 2: Cloud Environment Setup**, running its commands in the browser's Colab terminal.

Results stay on Google Drive. Local downloading and PyMOL viewing in Section 7 are optional. You do not need `colab sessions` or any local CLI commands for this route.

### 1.1. Local Setup (CLI option)
Run this one-time setup in your local terminal on **Linux (Ubuntu)** or Windows via **[WSL2](https://learn.microsoft.com/en-us/windows/wsl/install)** (skip `sudo apt-get` if `git`, `curl`, and `wget` are already installed—`setup.sh` runs entirely at the user level without `sudo`):

```bash
# 1. Install required system tools if missing (Ubuntu/WSL2 only; skip on HPC/standard Linux):
sudo apt-get update
sudo apt-get install -y git curl wget ca-certificates

# 2. Install cmda and google-colab-cli (user-level in ~/miniforge3):
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh)"

# 3. Activate the environment in this terminal:
source ~/miniforge3/etc/profile.d/conda.sh
conda activate cmda

# 4. Log in to Google Colab (one-time browser authorization):
colab sessions
```

### 1.2. Launch Cloud GPU (CLI option)
Once logged in, provision a Google Colab GPU instance and enter the remote terminal:

```bash
# 1. Launch a Colab T4 GPU instance:
colab new -s screen --gpu T4

# 2. Mount Google Drive (visit the printed link once, then press Enter):
colab drivemount --session screen

# 3. Enter the Colab Terminal:
colab ssh -s screen
```

---

## 2. Cloud Environment Setup

In the **browser terminal** or **CLI terminal**, run the user-level screening installer (`unidock`, `rdkit`, `meeko`, and `colabmda` from PyPI inside an isolated `screen` environment) and navigate to Google Drive:

```bash
# 1. Run the screening installer (no sudo or license keys required):
curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/screen/setup.sh | bash

# 2. Activate environment:
source ~/miniforge3/etc/profile.d/conda.sh
conda activate screen

# 3. Navigate to persistent project folder on Google Drive:
mkdir -p /content/drive/MyDrive/research/projects/kras-example
cd /content/drive/MyDrive/research/projects/kras-example
```

> [!NOTE]
> To also install optional **GNINA** CNN rescoring (`--rescore-gnina`) in user space with CUDA 12 runtime wheels, run:
> `WITH_GNINA=1 bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/screen/setup.sh)"`

---

## 3. Receptor & Binding Pocket (`cmda screen box`)

Prepare the rigid Apo receptor `.pdbqt` and define the **Switch-II** search box (`26 × 26 × 26 Å` centered on residues `12, 61, 68, 95, 96, 99`).

- **Continuing from [Tutorial 01](kras_apo_colab.md)**: `cmda screen box` automatically discovers `data/apo/simulation/WT/eq/eq.pdb` (and `G12D/eq/eq.pdb`).
- **Standalone (no prior MD required)**: download `4LDJ.pdb` directly from RCSB PDB and pass `--receptor 4LDJ.pdb --chain A` (`--state apo` strips crystal water, ions, and buffer HETATMs automatically).

```bash
# Option A: Continuing from Tutorial 01 (auto-discovers data/apo/simulation/WT/eq/eq.pdb):
cmda screen box --state apo --variant WT --site switch2 --residues 12,61,68,95,96,99 --size 26

# Option B: Standalone starting directly from RCSB 4LDJ.pdb (no prior MD needed):
# curl -fsSL https://files.rcsb.org/download/4LDJ.pdb -o 4LDJ.pdb
# cmda screen box --state apo --variant WT --site switch2 --receptor 4LDJ.pdb --chain A --residues 12,61,68,95,96,99 --size 26

# (Optional) Whole-protein blind docking box uses the exact same protocol:
# cmda screen box --state apo --variant WT --site whole --whole --pad 10
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/screening/WT/
├── receptor/
│   ├── receptor.pdb                                 # Cleaned Apo KRAS Chain A coordinates
│   └── receptor.pdbqt                               # Meeko PDBQT (1,673 atoms for 4LDJ)
└── sites/
    └── switch2/
        ├── box.conf                                 # Switch-II search center and box dimensions
        ├── box_report.csv                           # Box volume and coordinate audit
        └── view/
            └── site.pml                             # PyMOL pocket inspection script
```

Stage logs: `logs/apo/screening/WT/receptor/screen_receptor.log`, `logs/apo/screening/WT/sites/switch2/screen_box.log`.

</details>

> **Downstream Handover:** The prepared `receptor.pdbqt` and `sites/switch2/box.conf` are handed over to **Section 5 (`cmda screen dock`)**.

---

## 4. Dataset Preparation & GPU Chunking (CPU)

All dataset ingestion, normalization, tagging, medchem boil-down, pre-GPU QC, and chunking run on **CPU** (zero GPU required). `cmda screen dataset` works with **any** local `.smi`/`.csv`/`.tsv`/`.sdf`/`.mol2` file, direct URL, ZINC20 Tranche Browser `.uri`/`.wget` manifest, or optional built-in catalog preset (`enamine`, `chembridge`, `chemdiv`, `fda`, or offline `smoke`).

### 4.1. Ingest, Tag & Normalize Library

```bash
# Option A: Quick offline smoke test (15 edge-case molecules, zero download):
cmda screen dataset --name smoke_lib --preset smoke

# Option B: Any ZINC20 in-stock tranche or Tranche Browser manifest (.uri / .wget):
# cmda screen dataset --name zinc20_instock --manifest zinc20_instock.uri --purchasability in_stock

# Option C: Direct commercial catalog (Enamine / ChemBridge / ChemDiv) or custom .smi/.csv/.sdf:
# cmda screen dataset --name enamine_lib --preset enamine --limit 10000
# cmda screen dataset --name my_hits --input my_compounds.csv --vendor custom --purchasability in_stock
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/libraries/smoke_lib/
├── raw/
│   ├── source.csv                                   # Source provenance, SHA-256, vendor & purchasability
│   └── smoke.smi                                    # Raw source records
└── normalized/
    ├── ligands.smi                                  # Canonical isomeric SMILES + deterministic compound_id
    ├── id_map.csv                                   # Vendor SKUs, purchasability, tranche & cross-vendor aliases
    ├── rejected.csv                                 # Invalid/excluded records with explicit reason codes
    └── summary.csv                                  # Stage totals and normalization settings
```

Stage log: `logs/libraries/smoke_lib/screen_dataset.log`.

</details>

### 4.2. MedChem Boil-Down, Pre-GPU QC & Calibrated Chunking

Compute RDKit descriptors (`MW`, `cLogP`, `TPSA`, `RotB`, `QED`, `PAINS`, `Brenk`, `CNS MPO`), optionally boil down large libraries (`--profile drug-like`, `--diverse --max-ligands N`), run pre-docking Uni-Dock atom-type QC (quarantining unsupported atoms such as boron before GPU docking), and pack resumable **250-ligand GPU chunks** (isolating flexible macrocycles into small tail chunks automatically):

```bash
# Standard drug-like boil-down and 250-ligand GPU chunks:
cmda screen prep --name smoke_lib --profile drug-like --chunk-size 250

# For unpruned libraries (e.g. FDA repurposing or full HPC screening), pass --profile none:
# cmda screen prep --name fda_lib --profile none --chunk-size 250
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/libraries/smoke_lib/
├── normalized/
│   └── descriptors.csv                              # MW, cLogP, RotB, QED, PAINS, Brenk, CNS MPO
└── chunks/
    ├── 0001.pdbqt.tar.gz                            # QC-verified GPU batch archive
    ├── manifest.csv                                 # Chunk index, tier (standard/flexible), counts & SHA-256
    ├── prep_funnel.csv                              # Normalized -> profile -> diverse -> ready_qc attrition
    └── bad_ligands.csv                              # Quarantined 3D / Meeko / unsupported-atom records
```

Stage log: `logs/libraries/smoke_lib/screen_prep.log`.

</details>

> **Downstream Handover:** Libraries under `data/libraries/<lib>/chunks/` are prepared once and reused across states, variants (`WT`, `G12D`), and pockets (`switch2`, `whole`) in **Section 5 (`cmda screen dock`)**.

---

## 5. Single-GPU Chunked Docking (`cmda screen dock`)

### 5.1. Launch Screening Runs

Each chunk is unpacked onto fast ephemeral local scratch (`/tmp` or `$SLURM_TMPDIR`), docked in parallel on the GPU near 90–100% utilization, and committed atomically to Google Drive as just **3 files per chunk** (`poses.tar.gz`, `scores.csv`, `log`):

```bash
# Run single-GPU chunked screening (default: balance mode):
cmda screen dock --state apo --variant WT --site switch2 --library smoke_lib --search-mode balance

# For broad rapid triage (~3x faster), use --search-mode fast:
# cmda screen dock --state apo --variant WT --site switch2 --library zinc20_instock --search-mode fast

# For optional GNINA CNN rescoring on each chunk's poses (requires WITH_GNINA=1):
# cmda screen dock --state apo --variant WT --site switch2 --library smoke_lib --rescore-gnina
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/screening/WT/dock/switch2/smoke_lib/
└── chunks/
    ├── 0001.poses.tar.gz                            # Committed 3D docked poses for chunk 0001
    ├── 0001.scores.csv                              # Per-ligand Vina (and optional CNN) scores
    └── 0001.log                                     # Chunk execution log and speed summary
```

Stage log: `logs/apo/screening/WT/dock/switch2/smoke_lib/screen_dock.log`.

</details>

> [!IMPORTANT]
> **💡 How to Resume After a Session Disconnection or Timeout:**
> Google Colab GPU sessions have runtime limits (typically 4–12 hours) before the instance is recycled. Your prepared library chunks and committed docking chunks remain safe on Google Drive.
>
> If your session times out or disconnects:
>
> **Browser-only:** Repeat the browser steps in Section 1 to connect to a GPU runtime, mount Drive, and open its terminal. Then follow steps 2 and 3 below.
>
> **CLI option:** Follow all three steps below.
>
> 1. **Launch a new session & mount Drive (Local Terminal):**
>    ```bash
>    colab new -s screen --gpu T4
>    colab drivemount --session screen
>    colab ssh -s screen
>    ```
> 2. **Reinstall environment & navigate to Drive (Colab Terminal):**
>    ```bash
>    curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/screen/setup.sh | bash
>    source ~/miniforge3/etc/profile.d/conda.sh
>    conda activate screen
>    cd /content/drive/MyDrive/research/projects/kras-example
>    ```
> 3. **Re-run the exact same command:**
>    ```bash
>    cmda screen dock --state apo --variant WT --site switch2 --library smoke_lib --search-mode balance
>    ```
> ColabMDA automatically detects committed `chunks/0001.poses.tar.gz` + `chunks/0001.scores.csv` pairs on Google Drive and **resumes at the very next incomplete chunk without losing any progress**.

### 5.2. Verified Colab T4 Benchmarks & Chunk Cadence

Measured on a free Google Colab **Tesla T4** (15,360 MiB VRAM, 2 vCPUs) screening drug-like ligands (`RotB ≤ 10`) against the 26 × 26 × 26 Å **KRAS (`4LDJ`) Apo WT Switch-II** pocket with **Uni-Dock v1.2.0**:

| Search Mode | Chunk Size | Measured Wall Time / Chunk | Throughput | 4-Hour T4 Capacity | Peak / Mean GPU % | Peak VRAM |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`balance`** *(default)* | 250 ligands | **78.3 s** | **11,499 lig/h** | **~46,000 ligands** | **100% / 91.3%** | **2.2 GB** |
| **`fast`** *(broad triage)* | 500 ligands | **47.6 s** | **37,788 lig/h** | **~151,000 ligands** | **100% / 79.9%** | **3.4 GB** |

<details>
<summary><b>Running the exact same protocol on a local GPU workstation or HPC Slurm</b></summary>

ColabMDA ships one portable script (`examples/screen/screen.sh`) containing a standard `#SBATCH` header over the exact same `cmda screen dock` command:

```bash
# Local GPU workstation (Bash ignores #SBATCH comments):
bash examples/screen/screen.sh /path/to/kras-example apo WT switch2 smoke_lib balance

# HPC Slurm (single GPU):
sbatch examples/screen/screen.sh /scratch/$USER/kras-example apo WT switch2 smoke_lib balance

# HPC Slurm (parallel GPU array — each task runs one chunk):
sbatch --array=1-20 examples/screen/screen.sh /scratch/$USER/kras-example apo WT switch2 zinc20_instock balance
```

</details>

> **Downstream Handover:** Committed chunk score tables and pose archives are handed over to **Section 6 (`cmda screen collect`)** to assemble ranked tables, the vendor order sheet, top poses, and QC figures.

---

## 6. Hit Collection, Order Sheet & QC Plot (`cmda screen collect`)

Merge all committed chunk scores, join vendor SKUs, purchasability tiers, cross-vendor aliases, Ligand Efficiency, and descriptors, extract the top-K 3D docked poses, and render a 300-DPI QC plot:

```bash
cmda screen collect \
  --state apo \
  --variant WT \
  --site switch2 \
  --library smoke_lib \
  --top-k 20 \
  --medchem-only \
  --diverse
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/analysis/WT/screening/switch2/smoke_lib/
├── tables/
│   ├── ranked_hits.csv                              # All docked compounds sorted by score + metadata
│   ├── order_sheet.csv                              # Top-K hits with vendor SKUs, purchasability & aliases
│   └── summary.csv                                  # Score quantiles and campaign summary
├── figures/
│   └── scores.png                                   # 300-DPI score distribution and score-vs-MW plot
└── view/
    ├── top_hits.pdbqt                               # Multi-MODEL 3D docked poses of top-K hits
    └── hits.pml                                     # PyMOL session (receptor + box + top hits)
```

Stage log: `logs/apo/analysis/WT/screening/switch2/smoke_lib/screen_analysis.log`.

</details>

> **Downstream Handover:** With `ranked_hits.csv`, `order_sheet.csv`, `top_hits.pdbqt`, and `scores.png` saved on Google Drive, proceed to **Section 7** for local download and PyMOL inspection.

---

## 7. Results & Optional Local Visualization

**Browser-only:** Your results are already on Google Drive under `research/projects/kras-example/data/apo/analysis/WT/screening/switch2/smoke_lib/`. Review `tables/order_sheet.csv`, `tables/ranked_hits.csv`, and `figures/scores.png` directly or download them via Colab's **Files** panel.

### 7.1. Pull Data (CLI option)

Exit the Colab terminal (`exit`) and pull the lightweight tables, PNG figures, and top docked poses to your local workstation:

```bash
mkdir -p ~/research/projects/kras-example
cd ~/research/projects/kras-example

# Pull lightweight screening tables, figures, top_hits.pdbqt, and logs (skips raw chunk archives):
cmda pull -s screen --stage screening
cmda pull -s screen --stage analysis
```

> [!TIP]
> `cmda pull` automatically excludes heavy raw `.poses.tar.gz` and `.pdbqt.tar.gz` chunk archives by default so transfers finish in seconds. Pass `--all` only if you need the full raw pose archives locally.

### 7.2. PyMOL Hit Visualization (optional, local)

Open the generated PyMOL script from your project directory to inspect the top-ranked poses inside the KRAS Switch-II pocket:

```bash
pymol data/apo/analysis/WT/screening/switch2/smoke_lib/view/hits.pml
```

<details>
<summary><b>Manual loading in PyMOL</b></summary>

```pml
load data/apo/screening/WT/receptor/receptor.pdb, receptor
load data/apo/analysis/WT/screening/switch2/smoke_lib/view/top_hits.pdbqt, top_hits
hide everything
show cartoon, receptor
show sticks, top_hits
color tv_orange, top_hits and elem C
zoom top_hits, 8
```

</details>

---

## Complete project directory structure

<details>
<summary><b>View complete screening project tree</b></summary>

```text
kras-example/
├── data/
│   ├── libraries/
│   │   └── smoke_lib/
│   │       ├── raw/
│   │       │   ├── source.csv
│   │       │   └── smoke.smi
│   │       ├── normalized/
│   │       │   ├── ligands.smi
│   │       │   ├── id_map.csv
│   │       │   ├── rejected.csv
│   │       │   ├── descriptors.csv
│   │       │   └── summary.csv
│   │       └── chunks/
│   │           ├── 0001.pdbqt.tar.gz
│   │           ├── manifest.csv
│   │           ├── prep_funnel.csv
│   │           └── bad_ligands.csv
│   └── apo/
│       ├── screening/
│       │   └── WT/
│       │       ├── receptor/
│       │       │   ├── receptor.pdb
│       │       │   └── receptor.pdbqt
│       │       ├── sites/
│       │       │   └── switch2/
│       │       │       ├── box.conf
│       │       │       ├── box_report.csv
│       │       │       └── view/site.pml
│       │       └── dock/
│       │           └── switch2/smoke_lib/chunks/
│       │               ├── 0001.poses.tar.gz
│       │               ├── 0001.scores.csv
│       │               └── 0001.log
│       └── analysis/
│           └── WT/screening/switch2/smoke_lib/
│               ├── tables/
│               │   ├── ranked_hits.csv
│               │   ├── order_sheet.csv
│               │   └── summary.csv
│               ├── figures/
│               │   └── scores.png
│               └── view/
│                   ├── top_hits.pdbqt
│                   └── hits.pml
└── logs/
    ├── libraries/
    │   └── smoke_lib/
    │       ├── screen_dataset.log
    │       └── screen_prep.log
    └── apo/
        ├── screening/
        │   └── WT/
        │       ├── receptor/screen_receptor.log
        │       ├── sites/switch2/screen_box.log
        │       └── dock/switch2/smoke_lib/screen_dock.log
        └── analysis/
            └── WT/screening/switch2/smoke_lib/screen_analysis.log
```

</details>

---

## Acknowledgements
- [Uni-Dock](https://github.com/dptech-corp/Uni-Dock) & [AutoDock Vina](https://vina.scripps.edu/)
- [GNINA](https://github.com/gnina/gnina)
- [RDKit](https://www.rdkit.org/) & [Meeko](https://github.com/forlilab/Meeko)
- [ZINC20](https://zinc20.docking.org/)
- [NumPy](https://numpy.org), [Matplotlib](https://matplotlib.org), [Biopython](https://biopython.org)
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
  <a href="https://pypi.org/project/colabmda/"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fpypi_downloads.json&style=flat-square" alt="PyPI Downloads" /></a>
  <a href="https://github.com/paulshamrat/ColabMDA/releases"><img src="https://img.shields.io/github/downloads/paulshamrat/ColabMDA/total?label=GitHub%20Downloads&style=flat-square" alt="GitHub Release Downloads" /></a>
  <img src="https://komarev.com/ghpvc/?username=paulshamrat&repo=ColabMDA&label=Visitors&color=blue&style=flat-square" alt="Visitors" />
  <br />
  <sub>Repository active since April 8, 2023 &middot; PyPI &amp; traffic tracking started December 11, 2026 &middot; <a href="../statistics.md">Statistics</a></sub>
</p>
