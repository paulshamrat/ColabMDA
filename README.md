# ColabMDA

[![Release](https://img.shields.io/github/v/tag/paulshamrat/ColabMDA)](https://github.com/paulshamrat/ColabMDA/tags) [![PyPI](https://img.shields.io/pypi/v/colabmda)](https://pypi.org/project/colabmda/) [![Conda-Forge](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fconda_version.json)](docs/statistics.md) [![Downloads](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fdownloads.json)](docs/statistics.md) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24401155.svg)](https://doi.org/10.5281/zenodo.24401155) [![Python CI](https://github.com/paulshamrat/ColabMDA/actions/workflows/python-test.yml/badge.svg?branch=main)](https://github.com/paulshamrat/ColabMDA/actions/workflows/python-test.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![GitHub](https://img.shields.io/badge/GitHub-Repository-blue?logo=github)](https://github.com/paulshamrat/ColabMDA) [![Issues](https://img.shields.io/github/issues/paulshamrat/ColabMDA)](https://github.com/paulshamrat/ColabMDA/issues) [![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black) [![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff) [![GitHub Stars](https://img.shields.io/github/stars/paulshamrat/ColabMDA)](https://github.com/paulshamrat/ColabMDA/stargazers)

**ColabMDA** is a specialized framework for running high-quality Molecular Dynamics simulations and GPU-accelerated small-molecule virtual screening on Google Colab without the fear of losing your progress. The biggest challenge with Google Colab is session timeouts and disconnections, which frequently destroy hours of work. **ColabMDA fixes this** with a "resume-safe" chunked architecture that continuously saves checkpoints directly to Google Drive. If your session expires, you can resume exactly where you left off with one simple command. From homology modeling and point mutations to 24-stage equilibration, hybrid ML/MM neural potentials (`MACE-Polar`), single-GPU virtual screening (`Uni-Dock` + optional `GNINA`), and publication-ready comparative figures, ColabMDA runs at the user level (no `sudo` required) across Google Colab, local workstations, and HPC GPUs.

---

## 1. Getting started

Install the complete simulation environment (**OpenMM**, **AmberTools**, **PyMOL**, and **ColabMDA** from PyPI) on Linux, [WSL2](https://learn.microsoft.com/en-us/windows/wsl/install), or Google Colab:

```bash
bash -c "$(curl -fsSL https://raw.githubusercontent.com/paulshamrat/ColabMDA/main/scripts/setup.sh)"
```

To install or upgrade the Python CLI package inside an existing environment:

```bash
pip install -U colabmda
```

These tutorials guide you from protein structure preparation to molecular dynamics
simulation and analysis. Each tutorial includes installation and Google login
instructions. Developer setup and support are in [CONTRIBUTING.md](CONTRIBUTING.md);
AI and coding-agent references are in [llms.txt](llms.txt) and
[skills/colabmda/SKILL.md](skills/colabmda/SKILL.md).

| # | Tutorial | Workflow | Platform |
| :---: | :--- | :--- | :--- |
| 01 | [Protein in Water](docs/tutorials/kras_apo_colab.md) | KRAS (`4LDJ`, WT vs G12D) Apo structure fetching, modeling, 24-stage equilibration, chunked MD, and comparative trajectory analysis | Google Colab / Local / HPC |
| 02 | [Protein–Cofactor in Water](docs/tutorials/kras_gdpmg_colab.md) | KRAS (`4LDJ`, WT vs G12D) Holo `GDP–Mg²⁺` assembly, Hu 2024 quantum nucleotide parameterization + CMAP, equilibration, MD, and analysis | Google Colab / Local / HPC |
| 03 | [Small-Molecule GPU Virtual Screening](docs/tutorials/kras_gdpmg_screening.md) | User-level CPU dataset prep (real ZINC20 `in-stock` / commercial / custom), chunked single-GPU Uni-Dock screening on KRAS `GDP–Mg²⁺` Switch-II with disconnect auto-resume, optional GNINA rescoring, and vendor order sheets | Google Colab / Local / HPC |
| 04 | [Protein–Ligand Hybrid ML/MM](docs/tutorials/kras_gdpmg_mlmm.md) | Hybrid ML/MM simulation in explicit water using `MACE-Polar` for the KRAS `GDP³⁻` cofactor (40 ML atoms, charge `-3`) and classical AMBER MM for KRAS, $\text{Mg}^{2+}$, and OPC water | Google Colab / Local / HPC |

## 2. Workflow overview

Fetch experimental coordinates and the target sequence, build the required models,
prepare the solvated system, equilibrate, run checkpointed production, then merge
and analyze the trajectories. Each tutorial shows the files produced after each
stage and ends with a collapsed directory tree.

Local preparation can be transferred to Colab for GPU simulation. Results and
checkpoints stay on Google Drive; analyzed deliverables can be pulled back for
local inspection. The simulation engine also supports workstation and HPC use.

## 3. Project directory structure

<details>
<summary><b>📁 View Standard Project Directory Layout</b></summary>

```text
<PROJECT_DIR>/                           # Any folder you choose (e.g. ~/research/projects/kras-example on Linux/HPC, or /content/drive/MyDrive/research/projects/kras-example on Colab)
├── data/
│   ├── libraries/                      # Shared CPU-prepared screening libraries (ZINC20, commercial, custom)
│   │   └── zinc20_eeaa/                # raw/, normalized/, chunks/ (250-ligand PDBQT archives)
│   ├── apo/                            # Tutorial 01: KRAS in water
│   │   ├── structure/P01116_4LDJ/      # Experimental inputs and WT/G12D models
│   │   ├── simulation/{WT,G12D}/       # prep/, eq/, md/r1/ (chunks/, merge/)
│   │   └── analysis/{WT,G12D,compare}/ # QC, replica metrics, summaries and figures
│   └── gdp_1mg/                        # Tutorials 02–04: KRAS + GDP + Mg2+
│       ├── structure/P01116_4LDJ/      # Experimental inputs, 4LDJ donor, WT/G12D complexes
│       ├── simulation/{WT,G12D}/       # prep/, eq/, md/r1/, mlip/r1/ (Tutorial 04)
│       ├── screening/{WT,G12D}/        # receptor/, sites/switch2/, dock/ (Tutorial 03)
│       └── analysis/{WT,G12D,compare}/ # MD, screening (tables/, figures/, view/), and mlip/ deliverables
└── logs/                               # Execution logs and verified completion records mirroring data/
    ├── libraries/                      # Dataset ingestion and prep verification logs
    ├── apo/                            # Apo structure, simulation, and analysis logs
    └── gdp_1mg/                        # Holo MD, screening, and ML/MM logs
```
</details>

Stage logs preserve metadata and verify the current output files before a stage
is reused. Numerical simulation measurements remain beside their trajectory
chunks. Existing projects can move legacy completion records into this layout
with `cmda logs --migrate` after their runs have finished.

See [CHANGELOG.md](CHANGELOG.md) for the full release history.

---

## Acknowledgements
- [OpenMM](https://openmm.org) & [PDBFixer](https://github.com/openmm/pdbfixer)
- [Modeller](https://salilab.org/modeller/)
- [AmberTools](https://ambermd.org/AmberTools.php)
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
  <a href="docs/statistics.md"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fdownloads.json&label=Total%20Downloads&style=flat-square" alt="Total Downloads" /></a>
  <a href="https://pypi.org/project/colabmda/"><img src="https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpaulshamrat%2FColabMDA%2Fstats%2Fpypi_downloads.json&style=flat-square" alt="PyPI Downloads" /></a>
  <a href="https://github.com/paulshamrat/ColabMDA/releases"><img src="https://img.shields.io/github/downloads/paulshamrat/ColabMDA/total?label=GitHub%20Downloads&style=flat-square" alt="GitHub Release Downloads" /></a>
  <img src="https://komarev.com/ghpvc/?username=paulshamrat&repo=ColabMDA&label=Visitors&color=blue&style=flat-square" alt="Visitors" />
  <br />
  <sub>Repository active since April 8, 2023 &middot; PyPI &amp; traffic tracking started December 11, 2026 &middot; <a href="docs/statistics.md">Statistics</a></sub>
</p>
