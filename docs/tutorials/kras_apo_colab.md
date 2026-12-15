# KRAS (4LDJ) Apo State: Google Colab Walkthrough

This tutorial provides a streamlined simulation walkthrough for the **Apo state** of the **KRAS GTPase** (UniProt **P01116**, PDB **4LDJ** Chain A, residues **1–169**), comparing the Wild-Type (WT) protein against the oncogenic point mutant **G12D**.

Run the exact same workflow on a **Google Colab GPU** (browser terminal or `colab` CLI), a **local Linux/WSL2 GPU workstation**, or an **HPC cluster**. All installation is user-level (no `sudo` required), and `cmda` writes outputs inside whichever project folder you choose.

---

Outputs are shown after each stage. The complete directory tree is collapsed at
the end of this tutorial. Paths are relative to the project root unless stated otherwise.

---

## 1. Choose Where to Run

- **Local Linux / WSL2 / HPC GPU:** Skip straight to **Section 2** and run everything directly in your terminal (or Slurm GPU allocation).
- **Google Colab (Browser terminal):** Open [Google Colab](https://colab.research.google.com/), select a GPU under **Runtime → Change runtime type**, mount Google Drive from the **Files** panel, open the **Terminal** panel, and go to **Section 2**.
- **Google Colab (CLI option from your computer):** Use Sections 1.1 and 1.2 below to launch and connect to a Colab GPU terminal.

### 1.1. One-Time Local CLI Setup (Colab CLI Option Only)
Run once on your local Linux or [WSL2](https://learn.microsoft.com/en-us/windows/wsl/install) terminal *(only on fresh Ubuntu/WSL2 if `git` or `curl` is missing: `sudo apt-get update && sudo apt-get install -y git curl wget ca-certificates`)*:

```bash
# 1. Install cmda, OpenMM, AmberTools, PyMOL, and google-colab-cli (user-level in ~/miniforge3):
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh)"

# 2. Activate the environment in this terminal:
source ~/miniforge3/etc/profile.d/conda.sh
conda activate cmda

# 3. Log in to Google Colab (one-time browser authorization):
colab sessions
```

Run the activation commands in every new terminal or SSH session. The installer
runs in a child shell, so it cannot activate the environment in your current terminal.

When `colab sessions` prints an authorization URL:

1. Keep that terminal open and open the printed URL in a browser. Over SSH, use
   a browser on your own computer.
2. Sign in with the Google account you use for Colab and approve access.
3. Copy the authorization code Google displays.
4. Paste the code into the same terminal at `Enter the authorization code:` and
   press Enter. Keep the code private.

### 1.2. Launch Cloud GPU (Colab CLI Option Only)
Once logged in, provision a Google Colab GPU instance and enter the remote terminal:

```bash
# 1. Launch a Colab GPU instance:
colab new -s cmda --gpu T4

# 2. Mount Google Drive (visit the printed link once, then press Enter):
colab drivemount --session cmda

# 3. Enter the Colab Terminal:
colab ssh -s cmda
```

---

## 2. Environment Setup & Project Folder

### 2.1. Install & Activate (Same on Colab, Local Linux & HPC)

Run once on the machine where you will execute simulations *(skip Step 1 if you already installed `cmda` on this machine)*:

```bash
# 1. Export Modeller key & run user-level installer (no sudo required):
export KEY_MODELLER="YOUR_MODELLER_KEY"
curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh | bash

# 2. Activate environment:
source "${COLABMDA_CONDA_ROOT:-$HOME/miniforge3}/etc/profile.d/conda.sh"
conda activate cmda
```

> [!NOTE]
> - **Modeller Key:** Setting `KEY_MODELLER` tells `setup.sh` to install Modeller from the official `salilab` channel and inject your license. Academic keys are free at [salilab.org/modeller/registration.html](https://salilab.org/modeller/registration.html).
> - **HPC Storage:** Keep Conda in persistent storage (`~/miniforge3` by default; if `$HOME` quota is small, set `export COLABMDA_CONDA_ROOT=/your/persistent/path/miniforge3` before running `setup.sh` — avoid purged scratch for software installs).

### 2.2. Create & Enter Your Project Folder

`cmda` creates `data/` and `logs/` inside whichever folder you `cd` into. Copy the block matching your platform:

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

## 3. Modeling & Mutations

Fetch experimental coordinates from the PDB archive, align to canonical UniProt indexing, and model the full WT domain and G12D point mutation:

```bash
# 1. Download 4LDJ (Chain A, residues 1–169) & verify canonical mapping:
cmda fetch --state apo --pdb-id 4LDJ --uniprot-id P01116 --chain A --range 1 169
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/structure/P01116_4LDJ/
└── raw/
    ├── 4ldj.cif                                     # Experimental archive; PDB fallback is possible
    ├── template.pdb                                 # Cleaned template coordinates
    └── uniprot.fasta                                # Sequence used for modeling
```

Stage log: `logs/apo/structure/P01116_4LDJ/structure.log`.

</details>

```bash
# 2. Model canonical Wild-Type coordinates (closes missing crystallographic loops):
cmda model --state apo --variant WT

# 3. Build Point Mutant (G12D) on the verified WT backbone:
cmda model --state apo --variant G12D
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/structure/P01116_4LDJ/variants/
├── WT/
│   └── WT.pdb                                       # Coordinates passed to preparation
└── G12D/
    └── G12D.pdb                                     # Coordinates passed to preparation
```

Stage logs: `logs/apo/structure/P01116_4LDJ/variants/WT/model.log`, `logs/apo/structure/P01116_4LDJ/variants/G12D/model.log`.

</details>

> **Downstream Handover:** These validated coordinate models (`WT.pdb`, `G12D.pdb`) are handed over to **Section 4 (`cmda prep`)** for PROPKA protonation and Amber OPC water box solvation.

---

## 4. Structure Preparation & Solvation

ColabMDA runs **PROPKA 3** to calculate 3D electrostatic microenvironments, assign explicit AMBER titratable protonation states, solvate with OPC 4-point water, and neutralize net charge:

```bash
cmda prep --state apo --variant WT
cmda prep --state apo --variant G12D
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/simulation/
├── WT/
│   └── prep/
│       ├── model.pdb                                # Prepared solute coordinates
│       ├── solvated.pdb                             # Protein, water and ions
│       ├── system.prmtop                            # Amber topology passed to equilibration
│       └── system.inpcrd                            # Amber coordinates passed to equilibration
└── G12D/
    └── prep/
        ├── model.pdb                                # Prepared solute coordinates
        ├── solvated.pdb                             # Protein, water and ions
        ├── system.prmtop                            # Amber topology passed to equilibration
        └── system.inpcrd                            # Amber coordinates passed to equilibration
```

Stage logs: `logs/apo/simulation/WT/prep/prep.log`, `logs/apo/simulation/G12D/prep/prep.log`.

</details>

| Residue | State | Physical Criteria |
| :--- | :--- | :--- |
| **Histidine** | `HID` / `HIE` / `HIP` | Neutral $\text{N}_\delta$, neutral $\text{N}_\epsilon$ (default), or positively charged doubly protonated ($pK_a > 7.4$). |
| **Acidic** | `ASP` / `GLU` | Standard carboxylate anions (`ASH`/`GLH` assigned if buried with $pK_a > 7.4$). |
| **Basic** | `LYS` / `ARG` | Positively charged physiological cations (`LYN` if neutral). |
| **Cysteine** | `CYS` / `CYX` | Free neutral thiol (`CYS`) or disulfide bridge (`CYX`). |

#### Force-Field Potential Energy

During `cmda prep`, Amber `tleap` assigns all bonded and nonbonded parameters defining the classical AMBER potential energy surface (`ff19SB` + 4-point `OPC` water + Li–Merz 12–6 ions):

$$U_{\text{MM}}(\mathbf{r}) = \sum_{\text{bonds}} k_b (b - b_0)^2 + \sum_{\text{angles}} k_\theta (\theta - \theta_0)^2 + \sum_{\text{dihedrals}} \frac{V_n}{2}\bigl[1 + \cos(n\phi - \gamma)\bigr] + \sum_{i<j}\left[\frac{A_{ij}}{r_{ij}^{12}} - \frac{B_{ij}}{r_{ij}^{6}} + \frac{q_i q_j}{4\pi\varepsilon_0 r_{ij}}\right]$$

Long-range electrostatics are evaluated with Particle Mesh Ewald (PME) under periodic boundary conditions, which requires an exact **net charge of `0.000 e`** (`addIonsRand` neutralizes the protein and adds 150 mM NaCl).

> **Downstream Handover:** These solvated parameters are loaded by OpenMM for GPU equilibration in **Section 5 (`cmda sim eq`)**.

---

## 5. Equilibration & QC

Initialize simulation directories and run the progressive 24-stage equilibration relaxation ladder. This heats the system from 50 K to 300 K and gradually releases positional restraints:

```bash
# 1. Initialize simulation directories:
cmda stage --state apo --variant WT
cmda stage --state apo --variant G12D

# 2. Execute 24-stage progressive equilibration (EM -> NVT -> NPT -> QC):
cmda sim eq --state apo --variant WT
cmda sim eq --state apo --variant G12D
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/
├── simulation/
│   ├── WT/
│   │   └── eq/
│   │       ├── solvated.pdb                         # Topology coordinates used by OpenMM
│   │       ├── system.xml                           # Serialized OpenMM system
│   │       ├── em.state.xml                         # Minimized state
│   │       ├── nvt.state.xml                        # State after NVT equilibration
│   │       ├── npt.state.xml                        # Equilibrated state passed to production
│   │       ├── eq.pdb                               # Final equilibrated coordinates
│   │       └── stages/
│   │           ├── 0001.xml                         # First staged restart (%04d)
│   │           └── 0024.xml                         # Last of 24 staged restart states
│   └── G12D/
│       └── eq/
│           ├── solvated.pdb                         # Topology coordinates used by OpenMM
│           ├── system.xml                           # Serialized OpenMM system
│           ├── em.state.xml                         # Minimized state
│           ├── nvt.state.xml                        # State after NVT equilibration
│           ├── npt.state.xml                        # Equilibrated state passed to production
│           ├── eq.pdb                               # Final equilibrated coordinates
│           └── stages/
│               ├── 0001.xml                         # First staged restart (%04d)
│               └── 0024.xml                         # Last of 24 staged restart states
└── analysis/
    ├── WT/
    │   └── eq/
    │       ├── figures/
    │       │   └── qc.png                           # Thermodynamic and structural QC figure
    │       └── tables/
    │           ├── qc.txt                           # Equilibration diagnostics
    │           └── qc.csv                           # Numerical QC metrics table
    └── G12D/
        └── eq/
            ├── figures/
            │   └── qc.png                           # Thermodynamic and structural QC figure
            └── tables/
                ├── qc.txt                           # Equilibration diagnostics
                └── qc.csv                           # Numerical QC metrics table
```

</details>

### Stage Schedule (~1.96 ns Total)

| Stages | Operation | Duration | Timestep & Restraints |
| :--- | :--- | :--- | :--- |
| **01–03** | Restrained Minimization | 5,000 steps each | $k = 100, 50, 25\text{ kcal/mol/\AA}^2$ |
| **04–09** | NVT Progressive Heating ($50\text{ K} \to 300\text{ K}$) | **$6 \times 10\text{ ps}$ ($60\text{ ps}$)** | $1\text{ fs timestep}$, $k = 25$ |
| **10–14** | Post-Heating Minimization | 5,000 / 1,000 steps | $k = 25 \to 1\text{ kcal/mol/\AA}^2$ |
| **15–18** | NVT Restraint Release at $300\text{ K}$ | **$4 \times 100\text{ ps}$ ($400\text{ ps}$)** | $2\text{ fs timestep}$, $k = 10, 5, 2, 1$ |
| **19–22** | NPT Density Relaxation ($300\text{ K}, 1\text{ bar}$) | **$4 \times 100\text{ ps}$ ($400\text{ ps}$)** | $2\text{ fs timestep}$, $k = 10, 5, 2, 1$ |
| **23** | Unrestrained NPT Relaxation | **$100\text{ ps}$** | $2\text{ fs timestep}$, unrestrained ($k = 0$) |
| **24** | Final Unrestrained NPT Stabilization | **$1,000\text{ ps}$ ($1.0\text{ ns}$)** | $2\text{ fs timestep}$, unrestrained ($k = 0$) |

> [!TIP]
> **Fast Smoke Test Alternative:** For a 2-minute quick check rather than full 24-stage production relaxation, append `--protocol quick` (runs 100 ps NVT + 100 ps NPT).

### Equilibration Physics & QC Verification

Heavy solute atoms are held near their starting coordinates by harmonic position restraints while the solvent box relaxes and heats to 300 K:

$$U_{\text{pos}}(\mathbf{r}) = \frac{1}{2} k \sum_{i \in \text{heavy}} \lVert \mathbf{r}_i - \mathbf{r}_{i,0} \rVert^2, \qquad T(t) = \frac{2 K(t)}{N_{\text{dof}}\, k_B}$$

Here $k$ steps down progressively from $100 \to 0\text{ kcal/mol/\AA}^2$, $K(t)$ is the total kinetic energy, and $N_{\text{dof}}$ is the constrained degrees of freedom.

```bash
cat data/apo/analysis/WT/eq/tables/qc.txt
cat data/apo/analysis/G12D/eq/tables/qc.txt
```
*What to check in `qc.png`:* Temperature should fluctuate tightly around **$300 \pm 2\text{ K}$** and bulk OPC water density should plateau near **$1.00\text{–}1.02\text{ g/mL}$** during unrestrained NPT (Stages 23–24), with backbone $\text{C}\alpha$ RMSD staying below $\sim 1.5\text{ \AA}$.

![KRAS Apo Equilibration QC](../images/kras_apo/eq_qc.png)

> **Downstream Handover:** The final thermodynamic state (`eq/npt.state.xml`) and topology serve as the physical starting point for independent production replicas in **Section 6 (`cmda sim md`)**, forking with distinct Maxwell-Boltzmann velocity seeds.

---

## 6. Production MD (100 ns)

### Why Triplicates?
Molecular dynamics is inherently stochastic. A single trajectory can easily become trapped in a metastable conformational sub-state. Running **triplicates** ($N=3$ independent trajectories: `r1`, `r2`, `r3`) ensures conformational sampling convergence, allowing you to compute true **Mean ± SD** statistical error bands for RMSD, Radius of Gyration, and residue fluctuations.

> 💡 **Why Shared `eq/`?**
> Equilibration only needs to be run **once** per system. Replicas (`r1`, `r2`, `r3`) fork directly from the final relaxed coordinates in `eq/npt.state.xml` using distinct Maxwell-Boltzmann random velocity seeds. This eliminates redundant equilibration, saving hours of GPU time on Google Colab while guaranteeing strict statistical independence.

### 6.1. Launch Production Runs (`r1`)
Launch production dynamics for the primary replica (`r1`) of Wild-Type and G12D:

```bash
# 1. Run Wild-Type replica 1 (100 ns):
cmda sim md --state apo --variant WT --replica r1 --total-ns 100

# 2. Run G12D mutant replica 1 (100 ns):
cmda sim md --state apo --variant G12D --replica r1 --total-ns 100
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/simulation/
├── WT/
│   └── md/
│       └── r1/
│           ├── system.xml                           # Copied OpenMM system
│           ├── solvated.pdb                         # Copied topology coordinates
│           ├── npt.state.xml                        # Starting state copied from equilibration
│           ├── prod.chk                             # Checkpoint used to resume production
│           └── chunks/
│               ├── 0001.dcd                         # First committed trajectory chunk
│               └── 0001.log                         # Matching committed thermodynamic log
└── G12D/
    └── md/
        └── r1/
            ├── system.xml                           # Copied OpenMM system
            ├── solvated.pdb                         # Copied topology coordinates
            ├── npt.state.xml                        # Starting state copied from equilibration
            ├── prod.chk                             # Checkpoint used to resume production
            └── chunks/
                ├── 0001.dcd                         # First committed trajectory chunk
                └── 0001.log                         # Matching committed thermodynamic log
```

</details>

Each replica has its own folder. Committed chunks are numbered `0001`, `0002`,
and so on; `.tmp` files belong to the chunk currently being written. Replicas
`r2` and `r3` use the same layout when run.

> [!IMPORTANT]
> **💡 How to Resume After a Session Disconnection or Timeout:**
> Google Colab GPU sessions have runtime limits (typically 4–12 hours) before the instance is recycled. Because a recycled Colab instance starts with a fresh filesystem, **you must reinstall the environment on the new instance**. Your simulation progress and checkpoints remain safe on Google Drive.
>
> If your session times out or disconnects:
>
> **Browser-only:** Repeat the browser steps in Section 1 to connect to a GPU
> runtime, mount Drive and open its terminal. Then follow steps 2 and 3 below.
>
> **CLI option:** Follow all three steps below.
>
> 1. **Launch a new session & mount Drive (Local Terminal):**
>    ```bash
>    colab new -s cmda --gpu T4
>    colab drivemount --session cmda
>    colab ssh -s cmda
>    ```
> 2. **Reinstall environment & navigate to Drive (Colab Terminal; installation can take several minutes):**
>    ```bash
>    curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh | bash
>    source ~/miniforge3/etc/profile.d/conda.sh
>    conda activate cmda
>    cd /content/drive/MyDrive/research/projects/kras-example
>    ```
> 3. **Re-run the exact same command:**
>    ```bash
>    # Re-run whichever variant was running:
>    cmda sim md --state apo --variant WT --replica r1 --total-ns 100
>    # or for mutant:
>    cmda sim md --state apo --variant G12D --replica r1 --total-ns 100
>    ```
> ColabMDA automatically detects `prod.chk` and existing completed 1-ns trajectory chunks on Google Drive, and **resumes dynamics from the exact last saved timestep without losing any progress**.

### 6.2. Simulation Parameters & Frame Saving Cadence

Production dynamics uses standard biophysical integration parameters optimized for cloud stability and storage efficiency:

| Parameter | Value | Biophysical Rationale & Details |
| :--- | :--- | :--- |
| **Timestep ($\Delta t$)** | **$2\text{ fs}$ ($0.002\text{ ps}$)** | Standard Langevin middle integrator with SHAKE/SETTLE constraints on all bonds involving hydrogen. |
| **Frame Saving Interval** | **Every $10\text{ ps}$ ($5,000\text{ steps}$)** | Writes coordinates to `.dcd` trajectory every 10 ps (`--traj-interval 10`), yielding high temporal resolution. |
| **Thermodynamic Log Interval** | **Every $10\text{ ps}$ ($5,000\text{ steps}$)** | Records instantaneous temperature, potential energy, kinetic energy, volume, and density to `.log`. |
| **Chunk Partitioning** | **$1\text{ ns}$ ($500,000\text{ steps}$)** | Simulations are partitioned into $1\text{ ns}$ self-contained chunks ($100\text{ frames}$ per chunk file). |
| **Checkpoint Cadence** | **Every $1\text{ ns}$** | Serializes binary state checkpoint `prod.chk` to Google Drive at the end of each chunk. |
| **Total Frames Generated** | **$10,000\text{ frames}$** | $\frac{100,000\text{ ps}}{10\text{ ps}} = 10,000\text{ frames}$ per $100\text{ ns}$ replica. |
| **Storage Footprint** | **~3.6 GB $\to$ <200 MB** | Raw solvated chunks total ~3.6 GB; stripped trajectories (`cmda merge`) reduce this by >90% to <200 MB. |

> [!NOTE]
> **Customizing Frame & Checkpoint Frequency**
> By default, `cmda sim md` saves a trajectory frame (`.dcd`) and matching thermodynamic log row (`.log`) every **10 ps** (`--traj-interval 10`, i.e., every 5,000 steps at 2 fs) and writes a committed chunk + restart checkpoint (`prod.chk`) every **1,000 ps / 1 ns** (`--checkpoint-ps 1000`).
>
> To change how often frames or chunks are saved, pass `--traj-interval` and/or `--checkpoint-ps` (both in picoseconds):
> ```bash
> # Example: save frames/logs every 50 ps (2,000 frames over 100 ns) with 1 ns chunks
> cmda sim md --state apo --variant WT --replica r1 --total-ns 100 --traj-interval 50 --checkpoint-ps 1000
>
> # Example: save higher-resolution frames every 2 ps with 500 ps chunks
> cmda sim md --state apo --variant WT --replica r1 --total-ns 100 --traj-interval 2 --checkpoint-ps 500
> ```
> Keep `--checkpoint-ps` a clean multiple of `--traj-interval`, and reuse the same `--traj-interval` and `--checkpoint-ps` values if you resume an interrupted run.

### 6.3. Downstream Handover

> **Downstream Handover:** These 100 raw 1-ns chunk files are handed over to **Section 7 (`cmda merge`)**, which joins them, eliminates periodic boundary condition (PBC) box jumps, and strips solvent to produce `merge/stripped.dcd` for statistical analysis.

<details>
<summary><b>💡 (Optional) How to Launch Additional Replicas (<code>r2</code>, <code>r3</code>) Later</b></summary>

You do **not** need to run these now—proceed directly to **Section 7 (Merge & Analysis)** using `r1`.

When you are ready to produce final publication error bands (Mean ± SD), you can launch the remaining independent replicas:

```bash
# Additional Wild-Type replicas (run when ready):
# cmda sim md --state apo --variant WT --replica r2 --total-ns 100
# cmda sim md --state apo --variant WT --replica r3 --total-ns 100

# Additional G12D mutant replicas (run when ready):
# cmda sim md --state apo --variant G12D --replica r2 --total-ns 100
# cmda sim md --state apo --variant G12D --replica r3 --total-ns 100
```

</details>

---

## 7. Merge & Analysis

Concatenate raw 1-ns chunks, apply periodic boundary condition (PBC) autoimaging, strip bulk water, audit frame continuity, and generate comparative figures:

```bash
# 1. Merge chunks & autoimage PBC (produces autoimaged, stripped trajectories):
cmda merge --state apo --variant WT
cmda merge --state apo --variant G12D
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/simulation/
├── WT/
│   └── md/
│       └── r1/
│           ├── chunks/
│           │   ├── 0001.dcd                         # First raw chunk
│           │   └── 0001.log
│           └── merge/
│               ├── stripped.dcd                     # Autoimaged trajectory without bulk solvent
│               └── stripped.prmtop                  # Matching stripped topology (~2,710 atoms)
└── G12D/
    └── md/
        └── r1/
            ├── chunks/
            │   ├── 0001.dcd                         # First raw chunk
            │   └── 0001.log
            └── merge/
                ├── stripped.dcd                     # Autoimaged trajectory without bulk solvent
                └── stripped.prmtop                  # Matching stripped topology (~2,715 atoms)
```

Stage logs: `logs/apo/simulation/WT/md/r1/merge.log`, `logs/apo/simulation/G12D/md/r1/merge.log`.
Pass `--ca` to `cmda merge` only if you also want optional `calpha.dcd` and `calpha.prmtop`.

</details>

```bash
# 2. Audit frame counts & chunk continuity:
cmda status --state apo --variant WT --replica r1
cmda status --state apo --variant G12D --replica r1
```

```bash
# 3. Calculate single-variant biophysical metrics (RMSD, Rg, RMSF):
cmda analyze --state apo --variant WT
cmda analyze --state apo --variant G12D
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/analysis/
├── WT/
│   └── md/
│       ├── r1/
│       │   ├── figures/
│       │   │   ├── rmsd.png                         # Backbone stability plot
│       │   │   ├── rg.png                           # Compactness plot
│       │   │   └── rmsf.png                         # Flexibility plot
│       │   ├── tables/
│       │   │   ├── rmsd.csv                         # Numerical tables
│       │   │   ├── rg.csv
│       │   │   └── rmsf.csv
│       │   └── view/
│       │       ├── view.pdb                         # Aligned reference frame
│       │       └── visualize.pml                    # One-click PyMOL animation script
│       └── avg/                                     # Triplicate Mean ± SD
│           ├── figures/
│           │   ├── rmsd.png                         # 3-run shaded error band
│           │   ├── rg.png
│           │   └── rmsf.png
│           └── tables/
│               ├── rmsd.csv
│               ├── rg.csv
│               └── rmsf.csv
└── G12D/
    └── md/
        ├── r1/ (figures/, tables/, view/)
        └── avg/ (figures/, tables/)
```

Stage logs: `logs/apo/analysis/WT/md/r1/analysis.log`, `logs/apo/analysis/G12D/md/r1/analysis.log`.

</details>

```bash
# 4. Generate direct comparative overlay figures (WT vs G12D with Mean ± SD bands):
cmda compare --state apo --variants WT,G12D
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/apo/analysis/compare/
├── figures/
│   ├── rmsd.png                                     # Variant RMSD comparison
│   ├── rg.png                                       # Variant compactness comparison
│   └── rmsf.png                                     # Variant fluctuation comparison
└── tables/
    ├── summary.txt                                  # Comparison statistics
    └── summary.csv                                  # Tabular comparison series
```

</details>

### Interpreting the Structural Metrics & Expected Plots

After aligning every trajectory frame onto the equilibrated reference backbone, `cmda analyze` and `cmda compare` evaluate three core structural observables across all $N$ $\text{C}\alpha$ atoms:

$$\text{RMSD}(t) = \sqrt{\frac{1}{N}\sum_{i=1}^{N} \lVert \mathbf{r}_i(t) - \mathbf{r}_i^{\text{ref}} \rVert^2}, \qquad R_g(t) = \sqrt{\frac{\sum_i m_i \lVert \mathbf{r}_i(t) - \mathbf{r}_{\text{cm}}(t) \rVert^2}{\sum_i m_i}}$$

$$\text{RMSF}_i = \sqrt{\frac{1}{T}\sum_{t=1}^{T} \lVert \mathbf{r}_i(t) - \langle \mathbf{r}_i \rangle \rVert^2}$$

- **Backbone RMSD (`rmsd.png`):** Should rise during initial relaxation and level off into a steady plateau ($\sim 1.0\text{–}2.5\text{ \AA}$ for folded globular KRAS) without continuous upward drift.
- **Radius of Gyration (`rg.png`):** Measures overall fold compactness; KRAS (residues 1–169) should remain steady near **$\sim 15.0\text{–}15.5\text{ \AA}$**.
- **Per-Residue RMSF (`rmsf.png`):** Stable $\beta$-sheet core residues stay below $\sim 1.0\text{ \AA}$, while prominent peaks localize cleanly to the catalytic **Switch-I** (residues 30–38) and **Switch-II** (residues 60–76) loops and the C-terminus.

![KRAS Apo WT vs G12D Backbone RMSD](../images/kras_apo/rmsd.png)
![KRAS Apo WT vs G12D Radius of Gyration](../images/kras_apo/rg.png)
![KRAS Apo WT vs G12D Per-Residue RMSF](../images/kras_apo/rmsf.png)

> **Downstream Handover:** Review the figures and tables on Google Drive, or use
> **Section 8** to download them and inspect trajectories locally.

---

## 8. Results & Optional Local Visualization

**Browser-only:** Your results are already on Google Drive under
`research/projects/kras-example/data/apo/analysis/`. Review the PNG figures and
CSV tables there. You can also browse these files through Colab's **Files** panel
under `/content/drive/MyDrive/` and use **Download** for individual files. The local
steps below are optional.

### 8.1. Pull Data (CLI option)

If you use the local CLI, exit the Colab terminal (`exit`) and return to your local
terminal. Download analyzed figures, summary tables, and trajectories:

```bash
mkdir -p ~/research/projects/kras-example
cd ~/research/projects/kras-example

# Pull lightweight figures, logs, and summary tables (~2 MB):
cmda pull -s cmda

# To also pull merged trajectories for local PyMOL inspection:
cmda pull -s cmda --traj
```

<details>
<summary><b>View transferred directory tree</b></summary>

```text
data/apo/
├── simulation/                                      # Retrieved simulation deliverables
└── analysis/                                        # Retrieved QC, numerical tables and figures
```

</details>

> [!TIP]
> **What `cmda pull` Does:**
> 1. Packages analysis CSVs, logs, summary manifests, and PNG plots from Google Drive.
> 2. Excludes heavy raw simulation checkpoints (`chunks/*.dcd`, `.chk`) by default so the download completes quickly. Passing `--traj` pulls lightweight solvent-stripped trajectories (`merge/stripped.dcd`), while `--all` downloads full raw chunks.
> 3. Extracts files non-destructively into your local `data/` folder.

> **Downstream Handover:** With deliverables pulled to your local machine, proceed to **Section 8.2** for PyMOL trajectory inspection and structural verification.

---

### 8.2. PyMOL Trajectory Visualization (optional, local)

Run these commands in the project directory on a computer with desktop PyMOL.
For a Colab run, first download the processed trajectories using `cmda pull --traj`.
Open one variant at a time; close its PyMOL window before running the next command.

```bash
cmda view --state apo --variant WT --replica r1 --frame all
cmda view --state apo --variant G12D --replica r1 --frame all --resi 12
```

PyMOL opens and starts playing all saved trajectory frames. Use its playback
controls to pause, play or step through frames. `--frame all` displays the movie;
`--frame 1` displays only the first frame.

The command reads the matching `md/r1/merge/stripped.prmtop` and `md/r1/merge/stripped.dcd` for the
selected state and variant. It generates `view/view.pdb` and `view/visualize.pml` in the replica's analysis folder.
Display provenance and verified completion are recorded in the matching
`logs/` folder as `visualize.log`. The PDB has the same atoms as
the processed trajectory, so loading is handled for you.

<details>
<summary><b>Manual loading in PyMOL</b></summary>

After the command has generated the viewing files, these commands can also be
entered in PyMOL from the project directory:

```pml
load data/apo/analysis/WT/md/r1/view/view.pdb, protein
load_traj data/apo/simulation/WT/md/r1/merge/stripped.dcd, protein, state=1
hide everything
show cartoon, protein
mplay
```

For another variant or replica, change both paths together. Use `solvated.pdb`
only with the original full-system chunks, whose atom count includes water and
salt. The processed `merge/stripped.dcd` matches `merge/stripped.prmtop` and the generated `view/view.pdb`.

</details>

#### Optional snapshot image

To save a comparison of the first and last frames instead of playing a movie:

```bash
cmda snapshots --state apo --variant WT,G12D --replica r1 --frames 1,last --resi 12
```

This writes a PNG image in the analysis figures folder and its provenance log
in the matching folder under `logs/`. Each variant forms one row; the first and last frames form two columns.

<details>
<summary><b>Existing runs with older filenames</b></summary>

After production has finished, rename existing processed files without rerunning
or rewriting the trajectories:

```bash
cmda merge --state apo --variant WT --replica r1 --rename-files
```

Then move legacy completion records and visual provenance into `logs/`:

```bash
cmda logs --migrate
```

Repeat the rename command for each completed variant and replica. It validates matching
atom and frame counts before renaming, rejects conflicting files, and leaves raw
chunks, equilibration states and restart checkpoints in place. Stage completion
and metadata live in verified logs; no separate completion flags are created. Older names remain
readable when working with historical runs.

</details>

## Complete project directory structure

<details>
<summary><b>View the complete workflow directory tree</b></summary>

The tree covers the workflow outputs; MODELLER and preparation tools may also
leave auxiliary files in their owning folders. Raw archives may use `.pdb`
instead of `.cif` when the archive fallback is used. The `r2`, `r3` and
`aggregate` entries apply after all three replicas have been run and analyzed.

```text
/content/drive/MyDrive/research/projects/kras-example/
├── data/
│   └── apo/
│       ├── structure/
│       │   └── P01116_4LDJ/
│       │       ├── raw/
│       │       │   ├── 4ldj.cif                     # Experimental archive; PDB fallback is possible
│       │       │   ├── template.pdb                 # Cleaned template coordinates
│       │       │   └── uniprot.fasta                # Sequence used for modeling
│       │       └── variants/
│       │           ├── WT/
│       │           │   └── WT.pdb                   # Coordinates passed to preparation
│       │           └── G12D/
│       │               └── G12D.pdb                 # Coordinates passed to preparation
│       ├── simulation/
│       │   ├── WT/
│       │   │   ├── prep/
│       │   │   │   ├── model.pdb                    # Prepared solute coordinates
│       │   │   │   ├── solvated.pdb                 # Protein, water and ions
│       │   │   │   ├── system.prmtop                # Amber topology passed to equilibration
│       │   │   │   └── system.inpcrd                # Amber coordinates passed to equilibration
│       │   │   ├── eq/
│       │   │   │   ├── solvated.pdb                 # Topology coordinates used by OpenMM
│       │   │   │   ├── system.xml                   # Serialized OpenMM system
│       │   │   │   ├── em.state.xml                 # Minimized state
│       │   │   │   ├── nvt.state.xml                # State after NVT equilibration
│       │   │   │   ├── npt.state.xml                # Equilibrated state passed to production
│       │   │   │   ├── eq.pdb                       # Final equilibrated coordinates
│       │   │   │   └── stages/
│       │   │   │       ├── 0001.xml                 # First staged restart (%04d)
│       │   │   │       └── 0024.xml                 # Last of 24 staged restart states
│       │   │   └── md/
│       │   │       ├── r1/
│       │   │       │   ├── system.xml               # Copied OpenMM system
│       │   │       │   ├── solvated.pdb             # Copied topology coordinates
│       │   │       │   ├── npt.state.xml            # Starting state copied from equilibration
│       │   │       │   ├── prod.chk                 # Checkpoint used to resume production
│       │   │       │   ├── chunks/
│       │   │       │   │   ├── 0001.dcd             # First committed trajectory chunk
│       │   │       │   │   └── 0001.log             # Matching committed thermodynamic log
│       │   │       │   └── merge/
│       │   │       │       ├── stripped.dcd         # Autoimaged trajectory without bulk solvent
│       │   │       │       └── stripped.prmtop      # Matching stripped topology (~2,600 atoms)
│       │   │       ├── r2/ (chunks/, merge/)
│       │   │       └── r3/ (chunks/, merge/)
│       │   └── G12D/
│       │       ├── prep/
│       │       │   ├── model.pdb                    # Prepared solute coordinates
│       │       │   ├── solvated.pdb                 # Protein, water and ions
│       │       │   ├── system.prmtop                # Amber topology passed to equilibration
│       │       │   └── system.inpcrd                # Amber coordinates passed to equilibration
│       │       ├── eq/
│       │       │   ├── solvated.pdb                 # Topology coordinates used by OpenMM
│       │       │   ├── system.xml                   # Serialized OpenMM system
│       │       │   ├── em.state.xml                 # Minimized state
│       │       │   ├── nvt.state.xml                # State after NVT equilibration
│       │       │   ├── npt.state.xml                # Equilibrated state passed to production
│       │       │   ├── eq.pdb                       # Final equilibrated coordinates
│       │       │   └── stages/
│       │       │       ├── 0001.xml                 # First staged restart (%04d)
│       │       │       └── 0024.xml                 # Last of 24 staged restart states
│       │       └── md/
│       │           ├── r1/ (chunks/, merge/)
│       │           ├── r2/ (chunks/, merge/)
│       │           └── r3/ (chunks/, merge/)
│       └── analysis/
│           ├── WT/
│           │   ├── eq/
│           │   │   ├── figures/
│           │   │   │   └── qc.png                   # QC plot
│           │   │   └── tables/
│           │   │       └── qc.csv                   # QC table
│           │   └── md/
│           │       ├── r1/
│           │       │   ├── figures/
│           │       │   │   ├── rmsd.png             # Backbone stability
│           │       │   │   ├── rg.png               # Compactness
│           │       │   │   └── rmsf.png             # Flexibility
│           │       │   ├── tables/
│           │       │   │   ├── rmsd.csv
│           │       │   │   ├── rg.csv
│           │       │   │   └── rmsf.csv
│           │       │   └── view/
│           │       │       ├── view.pdb
│           │       │       └── visualize.pml
│           │       ├── r2/ (figures/, tables/, view/)
│           │       ├── r3/ (figures/, tables/, view/)
│           │       └── avg/
│           │           ├── figures/ (rmsd.png, rg.png, rmsf.png)
│           │           └── tables/ (rmsd.csv, rg.csv, rmsf.csv)
│           ├── G12D/
│           │   ├── eq/ (figures/, tables/)
│           │   └── md/ (r1–r3/, avg/)
│           └── compare/
│               ├── figures/
│               │   ├── rmsd.png                     # Variant RMSD comparison
│               │   ├── rg.png                       # Variant compactness comparison
│               │   └── rmsf.png                     # Variant fluctuation comparison
│               └── tables/
│                   ├── summary.csv                  # Variant comparison table
│                   └── summary.txt                  # Comparison statistics
└── logs/                                            # Execution logs mirror the data folders
    └── apo/
        ├── structure/
        │   └── P01116_4LDJ/
        │       ├── structure.log                    # Stage metadata and verified completion
        │       └── variants/
        │           ├── WT/
        │           │   └── model.log                # Stage metadata and verified completion
        │           └── G12D/
        │               └── model.log                # Stage metadata and verified completion
        ├── simulation/
        │   ├── WT/
        │   │   ├── prep/
        │   │   │   └── prep.log                     # Stage metadata and verified completion
        │   │   └── md/
        │   │       ├── r1/
        │   │       │   └── merge.log                # Stage metadata and verified completion
        │   │       ├── r2/
        │   │       │   └── merge.log                # Stage metadata and verified completion
        │   │       └── r3/
        │   │           └── merge.log                # Stage metadata and verified completion
        │   └── G12D/
        │       ├── prep/
        │       │   └── prep.log                     # Stage metadata and verified completion
        │       └── md/
        │           ├── r1/
        │           │   └── merge.log                # Stage metadata and verified completion
        │           ├── r2/
        │           │   └── merge.log                # Stage metadata and verified completion
        │           └── r3/
        │               └── merge.log                # Stage metadata and verified completion
        └── analysis/
            ├── WT/
            │   ├── eq/qc.log                        # Stage metadata and verified completion
            │   └── md/
            │       ├── r1/
            │       │   ├── analysis.log             # Stage metadata and verified completion
            │       │   └── visualize.log            # Movie inputs and display provenance
            │       ├── r2/
            │       │   ├── analysis.log             # Stage metadata and verified completion
            │       │   └── visualize.log            # Movie inputs and display provenance
            │       ├── r3/
            │       │   ├── analysis.log             # Stage metadata and verified completion
            │       │   └── visualize.log            # Movie inputs and display provenance
            │       └── avg/
            │           └── aggregate.log            # Stage metadata and verified completion
            ├── G12D/
            │   ├── eq/qc.log                        # Stage metadata and verified completion
            │   └── md/
            │       ├── r1/
            │       │   ├── analysis.log             # Stage metadata and verified completion
            │       │   └── visualize.log            # Movie inputs and display provenance
            │       ├── r2/
            │       │   ├── analysis.log             # Stage metadata and verified completion
            │       │   └── visualize.log            # Movie inputs and display provenance
            │       ├── r3/
            │       │   ├── analysis.log             # Stage metadata and verified completion
            │       │   └── visualize.log            # Movie inputs and display provenance
            │       └── avg/
            │           └── aggregate.log            # Stage metadata and verified completion
            └── compare/compare.log                  # Stage metadata and verified completion
```

</details>

---

## Acknowledgements
- [OpenMM](https://openmm.org) & [PDBFixer](https://github.com/openmm/pdbfixer)
- [Modeller](https://salilab.org/modeller/)
- [MDAnalysis](https://www.mdanalysis.org) & [MDTraj](https://www.mdtraj.org)
- [PDB2PQR & PROPKA](https://server.poissonboltzmann.org/)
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
