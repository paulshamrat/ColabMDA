# KRAS (4LDJ) Small-Molecule GPU Virtual Screening: Google Colab Walkthrough

This tutorial walks through single-GPU virtual screening of the **GDP–$\text{Mg}^{2+}$ Holo state** (`gdp_1mg`) of human **KRAS** (UniProt **P01116**, PDB **4LDJ** Chain A, **WT** and optional **G12D**, Switch-II allosteric pocket around residues **12, 61, 68, 95, 96, 99**), screening a purchasable **ZINC20 in-stock library** (`EEAA.smi`) with **Uni-Dock** on a GPU and optional **GNINA** CNN rescoring.

Run the workflow on a **Google Colab cloud GPU** (browser terminal or `colab` CLI) inside the same **`kras-example`** project folder on **Google Drive** as [Tutorial 01 (Apo MD)](kras_apo_colab.md) and [Tutorial 02 (Holo GDP–Mg²⁺ MD)](kras_gdpmg_colab.md). Every completed ligand chunk is committed atomically to Drive so any Colab disconnect resumes automatically with one command. The exact same `cmda screen` commands also run at the user level (no `sudo` required) on local Linux/WSL2 GPUs (`bash examples/screen/screen.sh`) and HPC Slurm clusters (`sbatch examples/screen/screen.sh`).

---

Outputs are shown after each stage. The complete directory tree is collapsed at the end of this tutorial. Paths are relative to the project root unless stated otherwise.

---

## 1. Choose Where to Run

- **Local Linux / WSL2 / HPC GPU:** Skip straight to **Section 2** and run everything directly in your terminal (or Slurm GPU allocation).
- **Google Colab (Browser terminal):** Open [Google Colab](https://colab.research.google.com/), select a GPU (`T4` or better) under **Runtime → Change runtime type**, mount Google Drive from the **Files** panel, open the **Terminal** panel, and go to **Section 2**.
- **Google Colab (CLI option from your computer):** Use Sections 1.1 and 1.2 below to launch and connect to a Colab GPU terminal.

### 1.1. One-Time Local CLI Setup (Colab CLI Option Only)
Run once on your local Linux or [WSL2](https://learn.microsoft.com/en-us/windows/wsl/install) terminal *(only on fresh Ubuntu/WSL2 if `git` or `curl` is missing: `sudo apt-get update && sudo apt-get install -y git curl wget ca-certificates`)*:

```bash
# 1. Install cmda and google-colab-cli (user-level in ~/miniforge3):
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh)"

# 2. Activate the environment in this terminal:
source ~/miniforge3/etc/profile.d/conda.sh
conda activate cmda

# 3. Log in to Google Colab (one-time browser authorization):
colab sessions
```

### 1.2. Launch Cloud GPU (Colab CLI Option Only)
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

## 2. Environment Setup & Project Folder

### 2.1. Install & Activate (Same on Colab, Local Linux & HPC)

Run once on the machine where you will prepare libraries or run docking (`unidock`, `rdkit`, `meeko`, and `colabmda` from PyPI inside an isolated `screen` environment — no `sudo` or license keys required):

```bash
# 1. Install the screening environment (skip if already installed on this machine):
curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/screen/setup.sh | bash

# 2. Activate environment:
source "${COLABMDA_CONDA_ROOT:-$HOME/miniforge3}/etc/profile.d/conda.sh"
conda activate screen
```

> [!NOTE]
> - **Optional GNINA CNN Rescoring (`--rescore-gnina`):** Install with CUDA 12 runtime wheels in user space via:
>   `WITH_GNINA=1 bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/src/colabmda/screen/setup.sh)"`
> - **HPC Storage:** Keep Conda in persistent storage (`~/miniforge3` by default; if `$HOME` quota is small, set `export COLABMDA_CONDA_ROOT=/your/persistent/path/miniforge3` before running `setup.sh` — avoid purged scratch for software installs).

### 2.2. Create & Enter Your Project Folder

`cmda screen` writes `data/` and `logs/` inside whichever folder you `cd` into. Copy the block matching your platform:

**On Google Colab (with Drive mounted):**

```bash
mkdir -p /content/drive/MyDrive/research/projects/kras-example
cd /content/drive/MyDrive/research/projects/kras-example
```

**On Local Linux / WSL2 / HPC** *(replace with any path you prefer, e.g. `/project/.../kras-example` or `/scratch/$USER/kras-example`)*:

```bash
mkdir -p ~/research/projects/kras-example
cd ~/research/projects/kras-example
```

---

## 3. Receptor & Binding Pocket (`cmda screen box`)

Prepare the rigid **KRAS `gdp_1mg`** receptor `.pdbqt` (preserving the bound **GDP** nucleotide via the built-in Hu 2024 template and the rigid **`+2.000 Mg`** ion) and define the **Switch-II** search box (`26 × 26 × 26 Å` centered on residues `12, 61, 68, 95, 96, 99`).

- **Continuing from [Tutorial 02](kras_gdpmg_colab.md) (recommended):** `cmda screen box` automatically discovers `data/gdp_1mg/simulation/WT/eq/eq.pdb` (or `prep/solvated.pdb`).
- **Apo option (from [Tutorial 01](kras_apo_colab.md) or standalone RCSB `4LDJ.pdb`):** pass `--state apo` (and optionally `--receptor 4LDJ.pdb --chain A`), which strips all crystal waters, ions, and HETATMs automatically.

```bash
# Holo GDP-Mg2+ receptor (auto-discovers data/gdp_1mg/simulation/WT/eq/eq.pdb):
cmda screen box --state gdp_1mg --variant WT --site switch2 \
  --residues 12,61,68,95,96,99 --size 26

# Optional: screen the G12D mutant Switch-II pocket with the exact same command:
# cmda screen box --state gdp_1mg --variant G12D --site switch2 --residues 12,61,68,95,96,99 --size 26

# Optional: Apo state (from Tutorial 01 eq.pdb or standalone RCSB 4LDJ.pdb):
# cmda screen box --state apo --variant WT --site switch2 --residues 12,61,68,95,96,99 --size 26
# curl -fsSL https://files.rcsb.org/download/4LDJ.pdb -o 4LDJ.pdb
# cmda screen box --state apo --variant WT --site switch2 --receptor 4LDJ.pdb --chain A --residues 12,61,68,95,96,99 --size 26

# Optional: whole-protein blind docking box uses the exact same protocol:
# cmda screen box --state gdp_1mg --variant WT --site whole --whole --pad 10
```

<details open>
<summary><b>Verified Terminal Output: Holo GDP–Mg²⁺ Receptor & Switch-II Box</b></summary>

```text
[OK] Receptor 'gdp_1mg/WT': 1716 PDBQT atoms -> data/gdp_1mg/screening/WT/receptor/receptor.pdbqt
[OK] Site box 'gdp_1mg/WT/switch2': center=(44.902, 38.590, 51.468), size=(26.0, 26.0, 26.0) A -> data/gdp_1mg/screening/WT/sites/switch2
```

Inside `receptor.pdbqt`, all **33 GDP atoms** (28 heavy + 5 polar hydrogens) and **1 rigid `+2.000 Mg` ion** are preserved alongside KRAS Chain A (`1,716` total PDBQT atoms).

</details>

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/gdp_1mg/screening/WT/
├── receptor/
│   ├── receptor.pdb                                 # Cleaned Holo KRAS + GDP + Mg2+ coordinates
│   └── receptor.pdbqt                               # Meeko PDBQT (1,716 atoms: protein + 33 GDP + 1 Mg)
└── sites/
    └── switch2/
        ├── box.conf                                 # Switch-II search center and box dimensions
        ├── box_report.csv                           # Box volume and coordinate audit
        └── view/
            └── site.pml                             # PyMOL pocket inspection script
```

Stage logs: `logs/gdp_1mg/screening/WT/receptor/screen_receptor.log`, `logs/gdp_1mg/screening/WT/sites/switch2/screen_box.log`.

</details>

> **Downstream Handover:** The prepared `receptor.pdbqt` and `sites/switch2/box.conf` are handed over to **Section 5 (`cmda screen dock`)**.

---

## 4. Library Preparation & GPU Chunking (CPU)

All dataset ingestion, salt stripping, normalization, vendor/purchasability tagging, medchem boil-down, pre-GPU atom-type QC, and 3D PDBQT chunking run on **CPU** (zero GPU required). `cmda screen dataset` works with **any** local `.smi`/`.csv`/`.tsv`/`.sdf`/`.mol2` file, direct URL, ZINC20 Tranche Browser `.uri`/`.wget` manifest, or commercial catalog preset (`enamine`, `chembridge`, `chemdiv`, `fda`).

### 4.1. Ingest a Purchasable ZINC20 In-Stock Library (`EEAA.smi`)

Download and normalize **1,000 drug-like in-stock molecules** from ZINC20 tranche **`EEAA`** (`https://files.docking.org/2D/EE/EEAA.smi` — MW 325–350 Da, LogP 2–2.5, in-stock purchasable):

```bash
# Ingest 1,000 purchasable ZINC20 compounds (drop --limit 1000 to ingest the full ~50k tranche):
cmda screen dataset --name zinc20_eeaa \
  --url https://files.docking.org/2D/EE/EEAA.smi \
  --purchasability in_stock \
  --limit 1000
```

> [!TIP]
> **Other Library Sources (Same Command):**
> - **Multi-tranche ZINC20 manifest (`.uri`/`.wget` from ZINC20 Tranche Browser):**
>   `cmda screen dataset --name zinc20_instock --manifest zinc20_instock.uri --purchasability in_stock`
> - **Commercial catalogs or your own CSV/SDF:**
>   `cmda screen dataset --name enamine_lib --preset enamine --limit 10000`
>   `cmda screen dataset --name my_hits --input my_compounds.csv --vendor custom --purchasability in_stock`
> - **10-second offline smoke check (15 synthetic molecules, zero download):**
>   `cmda screen dataset --name smoke_lib --preset smoke`

<details open>
<summary><b>Verified Terminal Output: ZINC20 Dataset Ingestion</b></summary>

```text
[OK] Dataset 'zinc20_eeaa': raw=1000, accepted=1000, duplicates=0, rejected=0 -> data/libraries/zinc20_eeaa
```

</details>

### 4.2. MedChem Boil-Down, 3D Conformer Generation & 250-Ligand Chunking

Apply RDKit medchem filtering (`--profile drug-like`: PAINS/Brenk, Lipinski, Veber), build 3D ETKDGv3 + MMFF94 conformers, convert to Meeko `.pdbqt`, quarantine any molecules that fail 3D embedding or carry unsupported atom types (e.g. boron) into `bad_ligands.csv`, and pack into **250-ligand resumable GPU chunks**:

```bash
# Build 250-ligand PDBQT chunks (~3.5-4 min on Colab's 2 vCPUs; ~30-45 s on an 8-16 core workstation):
cmda screen prep --name zinc20_eeaa --profile drug-like --chunk-size 250
```

> [!TIP]
> **Scaling to Larger Libraries (10k–100k+):**
> - Add `--diverse --tanimoto 0.65 --max-ligands 10000` to select a scaffold-diverse subset before 3D embedding.
> - Every finished chunk (`0001.pdbqt.tar.gz`, `0002.pdbqt.tar.gz`, ...) is committed atomically—re-running `cmda screen prep` automatically resumes from the last completed chunk.

<details open>
<summary><b>Verified Terminal Output & Funnel (`zinc20_eeaa`)</b></summary>

```text
[OK] Prepared 'zinc20_eeaa' (drug-like, pdbqt): input=1000 -> profile=882 -> selected=882 -> ready_qc=877 across 4 chunk(s) (quarantined=5, resumed=0) -> data/libraries/zinc20_eeaa/chunks
```

| Stage (`prep_funnel.csv`) | Count | Notes |
| :--- | :---: | :--- |
| `normalized_input` | `1,000` | In-stock ZINC20 `EEAA` molecules |
| `profile_passed` | `882` | Passed `drug-like` filter (118 filtered by PAINS/Brenk/Veber) |
| `ready_qc` | `877` | Packed into **4 chunks** (`0001`–`0003`: 250/249/248 lig; `0004`: 130 lig) |
| `quarantined_qc` | `5` | Recorded in `bad_ligands.csv` (`embed_3d_failed`); never crashes GPU |

</details>

<details>
<summary><b>View library directory tree</b></summary>

```text
data/libraries/zinc20_eeaa/
├── raw/
│   └── EEAA.smi                                     # Downloaded ZINC20 SMILES file
├── normalized/
│   ├── ligands.csv                                  # Standardized SMILES, vendor, purchasability, SHA-256
│   ├── duplicates.csv                               # Deduplicated cross-vendor SKU alias table
│   └── rejected.csv                                 # Malformed or salt-only records
└── chunks/
    ├── 0001.pdbqt.tar.gz                            # Chunk 1 (250 ligands, 131 KB)
    ├── 0002.pdbqt.tar.gz                            # Chunk 2 (249 ligands, 130 KB)
    ├── 0003.pdbqt.tar.gz                            # Chunk 3 (248 ligands, 130 KB)
    ├── 0004.pdbqt.tar.gz                            # Chunk 4 (130 ligands, 69 KB)
    ├── manifest.csv                                 # Chunk sizes, tiers, and checksums
    ├── prep_funnel.csv                              # Filter and QC counts
    └── bad_ligands.csv                              # Quarantined pre-GPU failures (5 ligands)
```

Stage logs: `logs/libraries/zinc20_eeaa/screen_dataset.log`, `logs/libraries/zinc20_eeaa/screen_prep.log`.

</details>

#### Diversity Selection & Chemical Space Filtering

When `--diverse` is enabled (in `prep` or `collect`), ColabMDA computes 2048-bit Morgan fingerprints (radius 2) and clusters redundant analogs using the **Tanimoto similarity** coefficient:

$$T(A, B) = \frac{\lvert A \cap B \rvert}{\lvert A \cup B \rvert} \in [0, 1]$$

Compounds with $T(A, B) \ge 0.65$ to a higher-ranked scaffold are deferred so your final top-$k$ list covers distinct chemical series instead of near-identical analogs.

![ZINC20 EEAA Preparation and QC Funnel](../images/kras_screening/prep_funnel.png)

> **Downstream Handover:** The verified `chunks/manifest.csv` and `0001..0004.pdbqt.tar.gz` archives are shared across any receptor state (`gdp_1mg`, `apo`), variant (`WT`, `G12D`), or binding site without re-preparing ligands.

---

## 5. Single-GPU Chunked Docking (Disconnect-Resumable)

`cmda screen dock` stages each 250-ligand chunk on fast local scratch (`/tmp` or `$SLURM_TMPDIR`), launches GPU-parallel **Uni-Dock** saturating **~94% mean / 100% peak T4 GPU utilization** (`~3.1 GB` VRAM), isolates any single bad ligand via recursive backoff (`0002_failed.csv`) without aborting the chunk, and commits three atomic files (`0001.poses.tar.gz`, `0001.scores.csv`, `0001.log`) directly to Google Drive.

```bash
# Dock all 4 chunks of zinc20_eeaa into the KRAS gdp_1mg Switch-II pocket:
cmda screen dock --state gdp_1mg --variant WT --site switch2 \
  --library zinc20_eeaa --search-mode balance

# Optional: test just Chunk 1 first before docking the rest (auto-resume skips Chunk 1 later):
# cmda screen dock --state gdp_1mg --variant WT --site switch2 --library zinc20_eeaa --search-mode balance --chunk 1

# Optional: fast primary screen (~38,000 lig/h on T4):
# cmda screen dock --state gdp_1mg --variant WT --site switch2 --library zinc20_eeaa --search-mode fast

# Optional: add GNINA CNN rescoring on docked poses (requires WITH_GNINA=1):
# cmda screen dock --state gdp_1mg --variant WT --site switch2 --library zinc20_eeaa --search-mode balance --rescore-gnina
```

<details open>
<summary><b>Verified Colab T4 Output: Chunked Docking & Disconnect Auto-Resume</b></summary>

```text
# First run (Chunk 1 only):
[CHUNK 0001] docked=250/250 failed=0 wall=93.0s (2.7 lig/s)
[OK] Screening 'gdp_1mg/WT/switch2/zinc20_eeaa': chunks_done=1 resumed=0 docked=250 failed=0

# Second run (same command without --chunk; Chunk 1 auto-skipped, Chunks 2–4 docked):
[CHUNK 0002] docked=248/249 failed=1 wall=79.4s (3.1 lig/s)
[CHUNK 0003] docked=247/248 failed=1 wall=94.4s (2.6 lig/s)
[CHUNK 0004] docked=130/130 failed=0 wall=48.1s (2.7 lig/s)
[OK] Screening 'gdp_1mg/WT/switch2/zinc20_eeaa': chunks_done=3 resumed=1 docked=875 failed=2
```

</details>

> [!TIP]
> **How Disconnect Auto-Resume Works:**
> If Google Colab disconnects after Chunk 2, simply reconnect, mount Drive, activate `screen`, `cd` into `kras-example`, and re-run the **exact same `cmda screen dock` command**. Every committed chunk with all 3 files (`poses.tar.gz`, `scores.csv`, `log`) is skipped automatically.

#### Docking Scoring Physics (Uni-Dock / Vina Empirical Free Energy)

For each candidate pose, Uni-Dock evaluates the AutoDock Vina empirical scoring function as a weighted sum of pairwise steric (Gauss 1, Gauss 2, repulsion), hydrophobic, and hydrogen-bond interactions $f_i(d)$ over intermolecular atom pairs, normalized by a conformational-entropy penalty for flexible ligands with $N_{\text{rot}}$ active rotatable bonds:

$$\Delta G_{\text{bind}} = \frac{\sum_{a \in \text{rec}}\sum_{b \in \text{lig}} \sum_k w_k\, f_k(d_{ab})}{1 + w_{\text{rot}}\, N_{\text{rot}}}$$

More negative $\Delta G_{\text{bind}}$ (in $\text{kcal/mol}$) indicates stronger predicted binding; the denominator prevents overly flexible molecules from winning solely through extra contacts.

### Verified Colab T4 Throughput (`KRAS 4LDJ gdp_1mg`, `26 Å` Switch-II Box)

| Metric | Measured on Colab T4 (`15.4 GB` VRAM) | Notes |
| :--- | :---: | :--- |
| **Chunk 1 (`balance`, N = 250)** | **`93.0 s`** (`2.7 lig/s`) | **94.1% mean / 100.0% peak GPU util**, `3.1 GB` VRAM |
| **Full 4-Chunk Run (`balance`, N = 875)** | **`314.9 s` (`5.2 min`)** | **~10,000 lig/h** (`resumed=1`, 2 failing ligands safely quarantined) |
| **Fast Mode (`fast`, N = 500)** | **`47.6 s`** (`10.5 lig/s`) | **~37,800 lig/h**, 100% peak GPU util, `3.4 GB` VRAM |
| **Scale-Out Capacity** | **100k ligands in ~2.6 h (`fast`)** | Same single-GPU chunk protocol runs across Colab, local, and HPC |

---

## 6. Collect Ranked Hits, Vendor Order Sheet & QC Figure (`cmda screen collect`)

Merge all chunk scores, join normalized SMILES, vendor/purchasability metadata, and RDKit descriptors, select a scaffold-diverse top-20 set (`--medchem-only --diverse`), extract 3D docked poses, and render a 300-DPI score distribution plot:

```bash
cmda screen collect --state gdp_1mg --variant WT --site switch2 \
  --library zinc20_eeaa --top-k 20 --medchem-only --diverse
```

<details open>
<summary><b>Verified Terminal Output & Top 5 Purchasable ZINC20 Hits</b></summary>

```text
[OK] Collected 'gdp_1mg/WT/switch2/zinc20_eeaa': docked=875, best=-8.029 kcal/mol, top_k=20 -> data/gdp_1mg/analysis/WT/screening/switch2/zinc20_eeaa
```

Summary statistics (`tables/summary.csv`): **`875`** docked unique ligands across `4` chunks · Best **`−8.029 kcal/mol`** · Top 1% **`−7.495 kcal/mol`** · Top 5% **`−7.084 kcal/mol`** · Median **`−6.194 kcal/mol`**.

| Rank | ZINC20 ID (`source_id`) | Status | Uni-Dock (kcal/mol) | LE | MW (Da) | cLogP | RotB | QED |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | `2383336160` | `in_stock` | `-8.029` | `0.321` | `336.4` | `2.21` | `1` | `0.74` |
| 2 | `2384416179` | `in_stock` | `-7.932` | `0.305` | `347.4` | `2.21` | `3` | `0.68` |
| 3 | `2325772089` | `in_stock` | `-7.631` | `0.305` | `338.4` | `2.16` | `5` | `0.74` |
| 4 | `1704300796` | `in_stock` | `-7.581` | `0.303` | `339.4` | `2.22` | `3` | `0.93` |
| 5 | `67447049` | `in_stock` | `-7.554` | `0.302` | `338.4` | `2.03` | `4` | `0.79` |

</details>

<details>
<summary><b>View analysis directory tree</b></summary>

```text
data/gdp_1mg/analysis/WT/screening/switch2/zinc20_eeaa/
├── tables/
│   ├── ranked_hits.csv                              # All 875 docked compounds ranked by score
│   ├── order_sheet.csv                              # Top 20 diverse, medchem-clean ZINC20 SKUs
│   └── summary.csv                                  # Score distribution (best, p01, p05, median)
├── figures/
│   └── scores.png                                   # 300-DPI docking score histogram and QED plot
└── view/
    ├── top_hits.pdbqt                               # Multi-model 3D poses of top 20 hits
    └── hits.pml                                     # PyMOL session loading KRAS + GDP + Mg + top hits
```

Stage log: `logs/gdp_1mg/analysis/WT/screening/switch2/zinc20_eeaa/screen_analysis.log`.

</details>

#### Hit Prioritization & Ligand Efficiency

Raw docking scores correlate with molecular weight (larger molecules form more contacts). To identify compact, high-quality starting points, `order_sheet.csv` also reports **Ligand Efficiency (LE)**:

$$\text{LE} = -\frac{\Delta G_{\text{bind}}}{N_{\text{heavy}}}$$

where $N_{\text{heavy}}$ is the heavy-atom count. Strong small-molecule hits typically combine a top-percentile docking score ($\le -7.5\text{ kcal/mol}$), **$\text{LE} \ge 0.30\text{ kcal/mol/heavy atom}$**, and high drug-likeness (**$\text{QED} \ge 0.65$**).

*What to check in `scores.png`:* Expect an approximately bell-shaped distribution centered near $-6.0\text{ to }-6.5\text{ kcal/mol}$ with a clean high-affinity left tail extending past $-7.5\text{ kcal/mol}$ (and zero extreme artifacts like $-50\text{ kcal/mol}$ from bad atom typing).

![ZINC20 EEAA Docking Score Distribution on KRAS GDP-Mg2+ Switch-II](../images/kras_screening/scores.png)

---

## 7. Pull Results & Inspect Locally (Optional)

Pull ranked tables, QC plots, and top docked poses back to your local machine (raw chunk archives `.poses.tar.gz` are skipped by default to save bandwidth):

```bash
# 1. Pull ranked tables, figures, and PyMOL sessions:
cmda pull -s screen

# 2. Inspect top hits inside the KRAS GDP-Mg2+ Switch-II pocket in PyMOL:
pymol data/gdp_1mg/analysis/WT/screening/switch2/zinc20_eeaa/view/hits.pml
```

When finished on Colab, terminate the session:

```bash
colab stop -s screen
```

---

## 8. Running the Exact Same Protocol Locally or on HPC (Slurm)

One portable script—[`examples/screen/screen.sh`](../../examples/screen/screen.sh)—runs the exact same `cmda screen` protocol with zero root privileges everywhere:

```bash
# Local Linux / WSL2 GPU (bash ignores the #SBATCH header):
bash examples/screen/screen.sh ~/research/projects/kras-example gdp_1mg WT switch2 zinc20_eeaa balance

# Single-GPU HPC Slurm job:
sbatch examples/screen/screen.sh ~/research/projects/kras-example gdp_1mg WT switch2 zinc20_eeaa balance

# Multi-GPU HPC Slurm job array (one chunk per GPU automatically via SLURM_ARRAY_TASK_ID):
sbatch --array=1-4 examples/screen/screen.sh ~/research/projects/kras-example gdp_1mg WT switch2 zinc20_eeaa balance
```

---

## Complete project directory structure

<details>
<summary><b>View the complete screening directory tree</b></summary>

```text
/content/drive/MyDrive/research/projects/kras-example/
├── data/
│   ├── libraries/
│   │   └── zinc20_eeaa/
│   │       ├── raw/EEAA.smi
│   │       ├── normalized/{ligands.csv, duplicates.csv, rejected.csv}
│   │       └── chunks/{0001..0004.pdbqt.tar.gz, manifest.csv, prep_funnel.csv, bad_ligands.csv}
│   └── gdp_1mg/
│       ├── screening/WT/
│       │   ├── receptor/{receptor.pdb, receptor.pdbqt}
│       │   ├── sites/switch2/{box.conf, box_report.csv, view/site.pml}
│       │   └── dock/switch2/zinc20_eeaa/chunks/
│       │       ├── 0001.{poses.tar.gz, scores.csv, log}
│       │       ├── 0002.{poses.tar.gz, scores.csv, log}
│       │       ├── 0002_failed.csv
│       │       ├── 0003.{poses.tar.gz, scores.csv, log}
│       │       ├── 0003_failed.csv
│       │       └── 0004.{poses.tar.gz, scores.csv, log}
│       └── analysis/WT/screening/switch2/zinc20_eeaa/
│           ├── tables/{ranked_hits.csv, order_sheet.csv, summary.csv}
│           ├── figures/scores.png
│           └── view/{top_hits.pdbqt, hits.pml}
└── logs/
    ├── libraries/zinc20_eeaa/{screen_dataset.log, screen_prep.log}
    └── gdp_1mg/
        ├── screening/WT/{receptor/screen_receptor.log, sites/switch2/screen_box.log, dock/switch2/zinc20_eeaa/screen_dock.log}
        └── analysis/WT/screening/switch2/zinc20_eeaa/screen_analysis.log
```

</details>

---

## Acknowledgements
- [Uni-Dock](https://github.com/dptech-corp/Uni-Dock) & [GNINA](https://github.com/gnina/gnina)
- [RDKit](https://www.rdkit.org) & [Meeko](https://github.com/forlilab/Meeko)
- [ZINC20](https://zinc20.docking.org)
- [PyMOL](https://pymol.org), [NumPy](https://numpy.org), [Matplotlib](https://matplotlib.org)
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
