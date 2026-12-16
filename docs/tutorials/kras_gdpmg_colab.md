# KRAS (4LDJ) Holo State (GDP + 1 Mg²⁺): Google Colab Walkthrough

This tutorial walks through simulating the **GDP–$\text{Mg}^{2+}$ bound Holo state** (`gdp_1mg`) of human **KRAS** (UniProt **P01116**, PDB **4LDJ** Chain A, residues **1–169**, **Wild-Type** vs **G12D** oncogenic mutant).

Run the entire workflow inside a **Google Colab cloud GPU** session (browser terminal or `colab` CLI) in the same **`kras-example`** project directory on **Google Drive** as [Tutorial 01 (Apo MD)](kras_apo_colab.md). ColabMDA transfers the experimental **GDP** and **$\text{Mg}^{2+}$** coordinates from crystal structure **4LDJ** onto your canonical WT and G12D models, parameterizes the nucleotide center with **Hu et al. (2024) B3LYP quantum RESP charges + CMAP**, and runs disconnect-resumable GPU equilibration and production MD.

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
# 1. Install cmda, OpenMM, AmberTools, PyMOL, and google-colab-cli (user-level in ~/miniforge3):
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
colab new -s cmda --gpu T4

# 2. Mount Google Drive (visit the printed link once, then press Enter):
colab drivemount --session cmda

# 3. Enter the Colab Terminal:
colab ssh -s cmda
```

---

## 2. Environment Setup & Project Folder

### 2.1. Install & Activate (Same on Colab, Local Linux & HPC)

Run once on the machine where you will execute simulations *(skip Step 1 if `cmda` is already installed on this machine)*:

```bash
# 1. Install the simulation environment (user-level, no sudo; pass KEY_MODELLER only if building models here):
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh)"

# 2. Activate environment:
source "${COLABMDA_CONDA_ROOT:-$HOME/miniforge3}/etc/profile.d/conda.sh"
conda activate cmda
```

> [!TIP]
> - **Modeller Key:** If you already built canonical `WT.pdb` and `G12D.pdb` under `data/apo/structure/P01116_4LDJ/variants/` in [Tutorial 01](kras_apo_colab.md), **no Modeller license key is needed**—jump straight to **Section 3.2 (`cmda assemble`)**. Otherwise, register for a free academic key ([here](https://salilab.org/modeller/registration.html)) and run Section 3.1.
> - **HPC Storage:** Keep Conda in persistent storage (`~/miniforge3` by default; if `$HOME` quota is small, set `export COLABMDA_CONDA_ROOT=/your/persistent/path/miniforge3` before running `setup.sh` — avoid purged scratch for software installs).

### 2.2. Create & Enter Your Project Folder

`cmda` writes `data/` and `logs/` inside whichever folder you `cd` into. Copy the block matching your platform:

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

## 3. Holo Complex Assembly (`GDP + 1 Mg²⁺`)

### 3.1. Prerequisite: Canonical Apo Models (Skip if Already Built in Tutorial 01)

If you are starting fresh in a clean `kras-example` folder, first fetch **4LDJ** (1.15 Å X-ray structure) and build canonical **WT** and **G12D** protein coordinates (reverting the 7 engineered crystal mutations in 4LDJ back to canonical UniProt **P01116**):

```bash
cmda fetch --state apo --pdb-id 4LDJ --uniprot-id P01116 --chain A --range 1 169 --mutations G12D
cmda model --state apo --variant WT
cmda model --state apo --variant G12D
```

### 3.2. Transfer Experimental `GDP + Mg²⁺` Coordinates (`cmda assemble`)

`cmda assemble --state gdp_1mg` superposes conserved catalytic core Cα atoms from donor **4LDJ** onto each canonical model (`WT` and `G12D`), transfers the experimental **GDP** (28 heavy atoms) and coordinating **$\text{Mg}^{2+}$** ion, strips conflicting mmCIF hydrogens so Amber assigns canonical quantum parameter hydrogens, and performs fixed-backbone pocket sidechain relaxation to eliminate steric clashes:

```bash
# 1. Assemble Holo Wild-Type (GDP + 1 Mg2+) from 4LDJ with pocket sidechain relaxation:
cmda assemble --state gdp_1mg --variant WT --template 4LDJ --relax-sidechains

# 2. Assemble Holo Mutant (G12D) onto the exact same cofactor pose:
cmda assemble --state gdp_1mg --variant G12D --template 4LDJ --relax-sidechains
```

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/gdp_1mg/structure/P01116_4LDJ/
├── raw/
│   ├── 4ldj.cif                                     # Experimental archive; PDB fallback is possible
│   ├── template.pdb                                 # Cleaned template coordinates
│   └── uniprot.fasta                                # Canonical UniProt P01116 sequence
├── donors/
│   └── 4LDJ/
│       └── 4ldj.cif                                 # Cofactor donor archive
└── variants/
    ├── WT/
    │   ├── WT.pdb                                   # Assembled WT protein + GDP + Mg2+
    │   └── complex.pdb                              # Copy of assembled complex
    └── G12D/
        ├── G12D.pdb                                 # Assembled G12D protein + GDP + Mg2+
        └── complex.pdb                              # Copy of assembled complex
```

Stage logs: `logs/gdp_1mg/structure/P01116_4LDJ/variants/WT/assembly.log`, `logs/gdp_1mg/structure/P01116_4LDJ/variants/G12D/assembly.log`.

</details>

<details open>
<summary><b>Verified Terminal Output: GDP–Mg²⁺ Assembly</b></summary>

```text
Verified WT: 169 residues, 1–169
Assembled public 4LDJ donor (GDP/Mg): 140 core pairs, RMSD 0.170 A, minimum protein/GDP distance 2.664 A
Verified G12D: 169 residues, 1–169
Assembled public 4LDJ donor (GDP/Mg): 140 core pairs, RMSD 0.170 A, minimum protein/GDP distance 2.672 A
```

</details>

> **Downstream Handover:** These verified `GDP + Mg²⁺` complexes (`WT.pdb`, `G12D.pdb`) are handed over to **Section 4 (`cmda prep`)** for quantum nucleotide parameterization and Amber OPC solvation.

---

## 4. Force Field Parameterization & Solvation (`cmda prep`)

Nucleotide–$\text{Mg}^{2+}$ active sites require specialized polyphosphate and divalent-ion parameters. ColabMDA automatically applies:

| Component | Force Field Model | Parameters / Reference | Role |
| :--- | :--- | :--- | :--- |
| **Protein** | Amber `ff19SB` | Tian et al. (*JCTC* 2020) | Backbone and sidechain parameters for KRAS (1–169) |
| **Solvent** | `OPC` (4-point water) | Izadi et al. (*JPCB* 2014) | Accurate bulk dielectric and water structure |
| **Nucleotide (`GDP³⁻`)** | Quantum RESP (`GDP-B3`) + CMAP | Hu et al. (*JCIM* 2024) | B3LYP quantum charges + ParmEd polyphosphate CMAP correction |
| **Ions ($\text{Mg}^{2+}, \text{Na}^+, \text{Cl}^-$)** | Li–Merz 12–6 (`OPC` set) | Li & Merz (*JCTC* 2013; *Chem. Rev.* 2014) | Water-matched octahedral $\text{Mg}^{2+}$ and 150 mM NaCl |

#### Active-Site Parameterization Physics (CMAP & Li–Merz 12–6)

Standard organic force fields (e.g., GAFF) under-represent the coupled $\text{O3B–PB–O3A–PA–O5}'$ polyphosphate torsions and the high charge density of divalent $\text{Mg}^{2+}$. ColabMDA augments the classical potential $U_{\text{MM}}$ (introduced in [Tutorial 01](kras_apo_colab.md)) with two quantum-calibrated active-site terms:

$$U_{\text{holo}} = U_{\text{MM}} + U_{\text{CMAP}}(\phi_{\text{P}\alpha}, \psi_{\text{P}\beta}) + \sum_{j} 4\varepsilon_{\text{Mg},j}\!\left[\left(\frac{\sigma_{\text{Mg},j}}{r_{\text{Mg},j}}\right)^{12} - \left(\frac{\sigma_{\text{Mg},j}}{r_{\text{Mg},j}}\right)^{6}\right]$$

- **$U_{\text{CMAP}}(\phi_{\text{P}\alpha}, \psi_{\text{P}\beta})$** (Hu et al., 2024): 2D B3LYP dihedral correction grid that preserves native diphosphate/triphosphate geometry.
- **Li–Merz 12–6 (`OPC` set):** Water-matched $\sigma_{\text{Mg}}, \varepsilon_{\text{Mg}}$ parameters that reproduce experimental $\text{Mg}^{2+}$ hydration free energy and octahedral coordination distance ($\sim 2.0\text{ \AA}$) without artificial over-chelation.

#### Electrostatic Charge Breakdown
- **KRAS WT (1–169):** protein `−5` + `GDP³⁻` (`−3`) + `Mg²⁺` (`+2`) = **`−6`** net solute charge → neutralized with **`31 Na⁺` and `25 Cl⁻`** at 150 mM NaCl (`31 − 25 = +6`).
- **KRAS G12D (1–169):** Gly12→Asp adds `−1` → **`−7`** net solute charge → neutralized with **`32 Na⁺` and `25 Cl⁻`** (`32 − 25 = +7`).

Build both solvated Amber topologies at 150 mM physiological NaCl:

```bash
cmda prep --state gdp_1mg --variant WT --salt 0.15
cmda prep --state gdp_1mg --variant G12D --salt 0.15
```

<details open>
<summary><b>Example Verified Output: Amber Parameterization & Hu 2024 CMAP</b></summary>

```text
[OK] Assembled model coordinates: data/gdp_1mg/simulation/WT/prep/model.pdb
[OK] Applied Hu 2024 B3LYP CMAP topology correction: data/gdp_1mg/simulation/WT/prep/system.prmtop
[OK] Built Amber topology: data/gdp_1mg/simulation/WT/prep/system.prmtop
[OK] Built Amber coordinates: data/gdp_1mg/simulation/WT/prep/system.inpcrd
[OK] Built solvated model: data/gdp_1mg/simulation/WT/prep/solvated.pdb
[OK] System charge verified: 0.0001 e [PASS - NEUTRAL]
[OK] Solvation & ions: 11,351 OPC waters | Counter-ions: 25 Cl-, 1 MG, 31 Na+ | Total atoms: 48,211
[OK] Assembled model coordinates: data/gdp_1mg/simulation/G12D/prep/model.pdb
[OK] Applied Hu 2024 B3LYP CMAP topology correction: data/gdp_1mg/simulation/G12D/prep/system.prmtop
[OK] Built Amber topology: data/gdp_1mg/simulation/G12D/prep/system.prmtop
[OK] Built Amber coordinates: data/gdp_1mg/simulation/G12D/prep/system.inpcrd
[OK] Built solvated model: data/gdp_1mg/simulation/G12D/prep/solvated.pdb
[OK] System charge verified: 0.0001 e [PASS - NEUTRAL]
[OK] Solvation & ions: 11,347 OPC waters | Counter-ions: 25 Cl-, 1 MG, 32 Na+ | Total atoms: 48,201
```

*What to check:* Neutrality (`0.0001 e [PASS - NEUTRAL]`), Hu 2024 CMAP applied, and exact counter-ion counts (`25 Cl-, 1 MG, 31 Na+` for WT; `32 Na+` for G12D). Exact OPC water count (`~11,300–11,550`) and total atoms (`~48,200–48,900`) can vary by ~1–2% across AmberTools/Modeller builds or machines.

</details>

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/gdp_1mg/simulation/
├── WT/
│   └── prep/
│       ├── model.pdb                                # Assembled WT + GDP + Mg2+ coordinates
│       ├── solvated.pdb                             # Solvated OPC box (~48k atoms)
│       ├── system.prmtop                            # Amber topology with Hu 2024 GDP CMAP
│       └── system.inpcrd                            # Amber coordinates
└── G12D/
    └── prep/
        ├── model.pdb                                # Assembled G12D + GDP + Mg2+ coordinates
        ├── solvated.pdb                             # Solvated OPC box (~48k atoms)
        ├── system.prmtop                            # Amber topology with Hu 2024 GDP CMAP
        └── system.inpcrd                            # Amber coordinates
```

Stage logs: `logs/gdp_1mg/simulation/WT/prep/prep.log`, `logs/gdp_1mg/simulation/G12D/prep/prep.log`.

</details>

---

## 5. GPU Equilibration (24-Stage Protocol)

Stage each system and execute the 24-stage minimization, heating (`50 → 300 K`), restrained NVT/NPT relaxation (`100 → 1 kcal/mol/Å²` across all 1,391 solute heavy atoms including GDP and $\text{Mg}^{2+}$), and unrestrained NPT equilibration (`1.1 ns`) on the Colab T4 GPU:

```bash
# 1. Stage workspace directories:
cmda stage --state gdp_1mg --variant WT
cmda stage --state gdp_1mg --variant G12D

# 2. Run 24-stage GPU equilibration (auto-resumes if interrupted):
cmda sim eq --state gdp_1mg --variant WT
cmda sim eq --state gdp_1mg --variant G12D
```

> [!TIP]
> **Quick 2-Minute Verification Run:** To verify your full pipeline end-to-end before committing to full equilibration, scale the 24 stages with:
> `COLABMDA_TEST_1_24=1 cmda sim eq --state gdp_1mg --variant WT --software-test`

<details>
<summary><b>View stage directory tree</b></summary>

```text
data/gdp_1mg/simulation/WT/eq/
├── system.xml                                       # Serialized OpenMM system
├── solvated.pdb                                     # Solvated topology reference
├── em.state.xml                                     # Energy-minimized state
├── nvt.state.xml                                    # NVT equilibrated state
├── npt.state.xml                                    # Final NPT state (used by MD & Tutorial 04 ML/MM)
├── eq.pdb                                           # Final equilibrated PDB (used by Tutorial 03 Screening)
└── stages/
    ├── 0001.xml                                     # Stage 1 checkpoint
    └── ...                                          # Stages 0002.xml through 0024.xml
```

Equilibration QC deliverables: `data/gdp_1mg/analysis/WT/eq/figures/qc.png` and `data/gdp_1mg/analysis/WT/eq/tables/qc.csv`.

</details>

*What to check in `qc.png`:* Just like Tutorial 01, verify temperature converges to **$300\text{ K}$** and density settles near **$1.01\text{ g/mL}$**, while the holo backbone $\text{C}\alpha$ RMSD stays tight ($\lesssim 1.0\text{ \AA}$) with `GDP` and $\text{Mg}^{2+}$ remaining seated in the P-loop pocket.

![KRAS Holo GDP-Mg2+ Equilibration QC](../images/kras_gdpmg/eq_qc.png)

> **Downstream Handover:**
> - `data/gdp_1mg/simulation/WT/eq/npt.state.xml` feeds both classical production MD (**Section 6**) and **Hybrid ML/MM** ([Tutorial 04](kras_gdpmg_mlmm.md)).
> - `data/gdp_1mg/simulation/WT/eq/eq.pdb` is automatically discovered as the holo Switch-II receptor in **Small-Molecule GPU Virtual Screening** ([Tutorial 03](kras_gdpmg_screening.md)).

---

## 6. Production Molecular Dynamics (`100 ns`, Disconnect-Resumable)

Run chunked `100 ns` production MD at `300 K / 1 bar` saving `1 ns` (`1,000 ps`) atomic checkpoints directly to Google Drive. If Colab disconnects at any point, re-run the exact same command—completed chunks are verified and skipped automatically:

```bash
# Replica r1 (100 ns production in 1-ns resume-safe chunks):
cmda sim md --state gdp_1mg --variant WT --replica r1 --total-ns 100
cmda sim md --state gdp_1mg --variant G12D --replica r1 --total-ns 100

# Optional triplicates (r2, r3) for statistical sampling:
# cmda sim md --state gdp_1mg --variant WT --replica r2 --total-ns 100
# cmda sim md --state gdp_1mg --variant WT --replica r3 --total-ns 100
# cmda sim md --state gdp_1mg --variant G12D --replica r2 --total-ns 100
# cmda sim md --state gdp_1mg --variant G12D --replica r3 --total-ns 100
```

> [!TIP]
> **Quick Smoke Run:** Verify production MD in ~5 seconds with `--total-ns 0.01 --traj-interval 1 --checkpoint-ps 10 --software-test`.

---

## 7. Merge, Analyze & Compare (`WT` vs `G12D`)

Merge the chunked trajectories (re-imaging PBC jumps and stripping bulk water/salt while retaining all **171 solute residues**: 169 protein + `GDP` + `MG`), verify status, and generate comparative tables and 300-DPI figures:

```bash
# 1. Merge chunks and strip solvent (retaining KRAS + GDP + Mg2+):
cmda merge --state gdp_1mg --variant WT
cmda merge --state gdp_1mg --variant G12D

# 2. Verify frame count and residue composition (169 protein + GDP + MG = 171):
cmda status --state gdp_1mg --variant WT --replica r1
cmda status --state gdp_1mg --variant G12D --replica r1

# 3. Compute per-variant metrics and WT vs G12D comparison plots:
cmda analyze --state gdp_1mg --variant WT
cmda analyze --state gdp_1mg --variant G12D
cmda compare --state gdp_1mg --variants WT,G12D
```

<details>
<summary><b>View analysis directory tree</b></summary>

```text
data/gdp_1mg/analysis/
├── WT/
│   ├── eq/{figures/qc.png, tables/qc.csv, tables/qc.txt}
│   └── md/r1/{figures/, tables/}
├── G12D/
│   ├── eq/{figures/qc.png, tables/qc.csv, tables/qc.txt}
│   └── md/r1/{figures/, tables/}
└── compare/
    ├── figures/
    │   ├── rmsd.png                                 # WT vs G12D backbone RMSD (300 DPI)
    │   ├── rmsf.png                                 # Per-residue flexibility (Switch-I / Switch-II)
    │   └── rg.png                                   # Radius of gyration comparison
    └── tables/
        ├── summary.csv                              # Comparative statistical summary
        └── summary.txt                              # Human-readable summary report
```

</details>

### Expected Holo Dynamics Plots (`WT` vs `G12D`)

Compare the holo RMSD and RMSF overlays against the Apo curves from [Tutorial 01](kras_apo_colab.md): bound **GDP + $\text{Mg}^{2+}$** anchors the P-loop (residues 10–17) and reduces backbone fluctuations relative to the nucleotide-free Apo state, while **G12D** selectively perturbs the Switch-I/Switch-II loop dynamics.

![KRAS Holo GDP-Mg2+ WT vs G12D Backbone RMSD](../images/kras_gdpmg/rmsd.png)
![KRAS Holo GDP-Mg2+ WT vs G12D Per-Residue RMSF](../images/kras_gdpmg/rmsf.png)

---

## 8. Pull Results & Inspect Locally (Optional)

From your local terminal (outside Colab):

```bash
# Download figures, tables, and stripped trajectories:
cmda pull -s cmda --traj

# Inspect WT vs G12D holo trajectories with GDP and Mg2+ in PyMOL:
cmda view --state gdp_1mg --variant WT --replica r1 --frame all
cmda view --state gdp_1mg --variant G12D --replica r1 --frame all --resi 12
```

When finished on Colab, stop your session to save compute units:

```bash
colab stop -s cmda
```

---

## Next Tutorials in This Project (`kras-example`)

- **[Tutorial 03: Small-Molecule GPU Virtual Screening](kras_gdpmg_screening.md)** — Screen purchasable ZINC20 compounds against the equilibrated `gdp_1mg` Switch-II pocket (`eq/eq.pdb`) built in Section 5.
- **[Tutorial 04: Protein–Ligand Hybrid ML/MM](kras_gdpmg_mlmm.md)** — Upgrade the `GDP³⁻ + Mg²⁺` active site (`eq/npt.state.xml`) to the polarizable `mace-polar-1-small` neural potential.

---

## Complete project directory structure

<details>
<summary><b>View the complete workflow directory tree</b></summary>

```text
/content/drive/MyDrive/research/projects/kras-example/
├── data/
│   └── gdp_1mg/
│       ├── structure/P01116_4LDJ/
│       │   ├── raw/{4ldj.cif, template.pdb, uniprot.fasta}
│       │   ├── donors/4LDJ/4ldj.cif
│       │   └── variants/
│       │       ├── WT/{WT.pdb, complex.pdb}
│       │       └── G12D/{G12D.pdb, complex.pdb}
│       ├── simulation/
│       │   ├── WT/
│       │   │   ├── prep/{model.pdb, solvated.pdb, system.prmtop, system.inpcrd}
│       │   │   ├── eq/{system.xml, em.state.xml, nvt.state.xml, npt.state.xml, eq.pdb, stages/}
│       │   │   └── md/r1/{chunks/, merge/{stripped.dcd, stripped.prmtop}}
│       │   └── G12D/
│       │       ├── prep/{model.pdb, solvated.pdb, system.prmtop, system.inpcrd}
│       │       ├── eq/{system.xml, em.state.xml, nvt.state.xml, npt.state.xml, eq.pdb, stages/}
│       │       └── md/r1/{chunks/, merge/{stripped.dcd, stripped.prmtop}}
│       └── analysis/
│           ├── WT/{eq/, md/r1/}
│           ├── G12D/{eq/, md/r1/}
│           └── compare/{figures/{rmsd.png, rmsf.png, rg.png}, tables/{summary.csv, summary.txt}}
└── logs/
    └── gdp_1mg/
        ├── structure/P01116_4LDJ/
        ├── simulation/{WT/, G12D/}
        └── analysis/{WT/, G12D/, compare/}
```

</details>

---

## Acknowledgements
- [OpenMM](https://openmm.org) & [AmberTools](https://ambermd.org/AmberTools.php)
- [Modeller](https://salilab.org/modeller/)
- [MDAnalysis](https://www.mdanalysis.org) & [MDTraj](https://www.mdtraj.org)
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
  <a href="https://pypi.org/project/colabmda/"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fpypi_downloads.json&label=PyPI%20Downloads&style=flat-square" alt="PyPI Downloads" /></a>
  <a href="https://github.com/paulshamrat/ColabMDA/releases"><img src="https://img.shields.io/github/downloads/paulshamrat/ColabMDA/total?label=GitHub%20Downloads&style=flat-square" alt="GitHub Release Downloads" /></a>
  <img src="https://komarev.com/ghpvc/?username=paulshamrat&repo=ColabMDA&label=Visitors&color=blue&style=flat-square" alt="Visitors" />
  <br />
  <sub>Repository active since April 8, 2023 &middot; PyPI &amp; traffic tracking started December 11, 2026 &middot; <a href="../statistics.md">Statistics</a></sub>
</p>
