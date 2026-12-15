# Changelog

All notable changes to **ColabMDA** will be documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [v0.5.4] - 2026-12-14 (Progressive Tutorial Equations & Real Plots, Screening QC Axis Framing & GDP ML/MM Mg²⁺ Retention)

### Added
- **Progressive Biophysical Equations & Real Verified Plots (`docs/images/`, `docs/tutorials/kras_*.md`)**: Added progressive, non-repeating LaTeX equations and 12 real verified plots generated directly on `KRAS 4LDJ` (`WT` & `G12D`) across all four flagship tutorials (`kras_apo`, `kras_gdpmg`, `kras_screening`, `kras_mlmm`).

### Fixed
- **Screening QC Plot Axis Framing (`src/colabmda/screen/figures.py`)**: Filtered `scores.png` histogram and MW-scatter axes to favorable docking scores (`<= 0 kcal/mol`, annotating clashed `>0` outlier counts) so a few steric clashes never squash the binding-score distribution.
- **Hybrid ML/MM `GDP`/`ADP` Active-Site Partition & `Mg²⁺` Monitoring (`src/colabmda/mlip/mlip.py`)**: Defaulted solvent-exposed diphosphates (`GDP`, `ADP`) to ligand-only ML (`ml_atoms=40`, `q=-3`, preserving water-matched Li–Merz 12–6 `Mg²⁺` hydration and locking `Mg²⁺–GDP O` at `2.01 Å` under mechanical embedding, while keeping `MLIP_RESNAMES=GDP,MG` override) and ensured `site["mg"]` is always tracked even when `Mg²⁺` resides in MM.

---

## [v0.5.3] - 2026-12-14 (Fix Holo Research Equilibration & MD Topology Verification)

### Fixed
- **Holo Research `cmda sim eq` / `cmda sim md` Verification (`src/colabmda/cli.py`, `src/colabmda/core/workflow.py`)**: Fixed `_dispatch_sim` omitting `spec` when calling `verify_prepared(paths.prep_dir(spec), spec)`, which caused non-`--software-test` research runs on holo states (`gdp_1mg`, `atpmg`, `adp_1mg`, `gtp_1mg`) to fail with `ValueError: Wrong prepared nucleotide/ion composition`. Added automatic state inference fallback in `verify_prepared` and regression test coverage.
- **Cross-Platform Tutorial Setup**: Separated Google Colab vs. Local Linux / WSL2 / HPC project folder blocks across all four flagship KRAS tutorials and removed `sudo apt-get` from default copy-paste setup commands.

---

## [v0.5.2] - 2026-12-14 (Unified KRAS 4LDJ Tutorials: Apo MD, GDP–Mg²⁺ Holo MD, Real ZINC20 Screening & Hybrid ML/MM)

### Added
- **Generalized Nucleotide–Mg²⁺ Holo Assembly (`cmda assemble`)**: Extended `assemble_public` to support `gdp_1mg`, `adp_1mg`, and `gtp_1mg` alongside `atpmg`, stripping donor mmCIF hydrogens automatically so Amber `tleap` assigns canonical Hu 2024 `*-B3.prepi` hydrogens and CMAP corrections.
- **Holo Nucleotide Screening Support (`cmda screen box`)**: Added built-in Hu 2024 Meeko templates for `GDP`, `GTP`, and `ADP` (alongside `ATP`), automatic PDB element-column completion for `tleap` PDBs, and `prep/solvated.pdb` auto-discovery fallback so holo `gdp_1mg` receptors preserve all 33 GDP atoms and `+2.000 Mg`.
- **Nucleotide-Aware Hybrid ML/MM (`colabmda.mlip.mlip`)**: Added auto-detection of `GDP`/`GTP`/`ADP`/`ATP` + `MG` (plus optional `MLIP_RESNAMES` override), added `O3B` beta-phosphate oxygen tracking, generalized MDAnalysis ligand selection and 300-DPI diagnostic plots, and verified `GDP³⁻ + Mg²⁺` (`ml_atoms=41`, `ml_charge=-1`) on Google Colab T4.
- **Unified KRAS (`4LDJ`, WT vs G12D) 4-Tutorial Curriculum (`kras-example`)**:
  - **01**: Apo MD (`docs/tutorials/kras_apo_colab.md`)
  - **02**: Holo `GDP–Mg²⁺` MD (`docs/tutorials/kras_gdpmg_colab.md`)
  - **03**: Small-Molecule GPU Virtual Screening on Holo `GDP–Mg²⁺` Switch-II with a real purchasable ZINC20 in-stock library (`EEAA.smi`, 875 ligands docked across 4 chunks at 94.1% mean / 100% peak Colab T4 GPU utilization, `docs/tutorials/kras_gdpmg_screening.md`)
  - **04**: Protein–Ligand Hybrid ML/MM on KRAS `GDP³⁻ + Mg²⁺` (`mace-polar-1-small`, `docs/tutorials/kras_gdpmg_mlmm.md`)

### Changed
- **README Tutorials Table**: Unified all 4 main tutorials around `KRAS 4LDJ` in one project directory (`kras-example`), moved Hybrid ML/MM to Tutorial #04, and removed the redundant Local + Colab entry from the main table (preserving existing tutorial URLs on disk).

---

## [v0.5.1] - 2026-12-14 (KRAS 4LDJ Apo Screening Walkthrough & Apo Receptor Prep)

### Changed
- **KRAS 4LDJ Apo Screening Tutorial (`docs/tutorials/kras_apo_screening.md`)**: Replaced the CDKL5 screening tutorial with a KRAS (`4LDJ`, Apo WT/G12D, Switch-II pocket) walkthrough under `kras-example` continuing Tutorial #01, including verified Google Colab T4 benchmarks (`balance`: 11,499 lig/h at 91.3% mean GPU; `fast`: 37,788 lig/h at 79.9% mean GPU).
- **Standalone Apo Receptor Cleaning (`cmda screen box`)**: Automatically strips non-protein HETATMs (e.g., crystal buffer/nucleotide molecules) when `--state apo`, filters `--chain`, keeps primary `altLoc A` occupancy, and passes `--allow_bad_res` to Meeko so raw RCSB structures like `4LDJ.pdb` convert cleanly alongside equilibrated `eq.pdb`.
- **Plain-Language User-Level Installer Wording**: Standardized user-level (no-`sudo`) setup wording across docs and installers.

---

## [v0.5.0] - 2026-12-14 (Single-GPU Small-Molecule Virtual Screening)

### Added
- **Single-GPU Virtual Screening (`cmda screen`)**: Added `cmda screen {dataset,prep,box,dock,collect}` powered by **Uni-Dock** (90–100% single-GPU utilization on Colab T4, local GPUs, and HPC) with optional **GNINA** (`--rescore-gnina`) CNN rescoring.
- **Library-Agnostic & ZINC20 CPU Dataset Pipeline**: Supports local `.smi`/`.csv`/`.tsv`/`.sdf`/`.mol2`/archives, direct URLs, ZINC20 Tranche Browser `.uri`/`.wget`/`.curl` manifests, and optional presets (`smoke`, `chembridge`, `chemdiv`, `enamine`, `fda`) with vendor/purchasability tagging, salt uncharging with metal flags, cross-vendor SKU preservation, medchem boil-down profiles (`none`, `drug-like`, `lead-like`, `cns`), pre-GPU Uni-Dock atom-type QC, and flexible-ligand tail-chunk isolation.
- **Disconnect-Safe Chunked GPU Docking**: Stages calibrated 250-ligand chunks on local scratch (`$SLURM_TMPDIR`/`/tmp`), commits three atomic files per chunk (`poses.tar.gz`, `scores.csv`, `log`), supports VRAM OOM recursive backoff with poison-ligand quarantine, and resumes seamlessly on restart.
- **Hit Collection, Vendor Order Sheet & QC Plot**: Merges chunk scores into `ranked_hits.csv`, builds `order_sheet.csv` with vendor SKUs and cross-vendor aliases, extracts `top_hits.pdbqt` + `view/hits.pml`, and renders 300-DPI `figures/scores.png`.
- **User-Level Screening Installer & Portable Script**: Added `src/colabmda/screen/setup.sh` (no `sudo`, isolated `screen` env) and portable `examples/screen/screen.sh` (runs locally via `bash` or on HPC via `sbatch`).
- **Tutorial #04**: Added virtual screening Google Colab walkthrough with verified T4 benchmarks.

### Changed
- **User-Level HPC Installer Hardening**: Hardened `scripts/setup.sh` and `src/colabmda/mlip/setup.sh` against read-only HPC system Conda bases, replaced shared `/tmp/miniforge*.sh` paths with `mktemp`, added headless HPC detection, honored `COLABMDA_CONDA_ROOT`, and replaced hardcoded `/root/miniforge3` paths across existing tutorials.
- **Colab Push/Pull Extensions**: Extended `cmda pull` for `.pdbqt`, `.sdf`, `.sdf.gz`, `.smi`, `.conf`, `.pml`, `screening`, and `libraries` while excluding heavy raw chunk archives by default.

---

## [v0.4.2] - 2026-11-26 (Canonical Stripped Merge & Analysis Structure)

### Changed
- **Canonical Stripped Merge Deliverables (`merge/`)**: Default `cmda merge` emits only `merge/stripped.dcd` and `merge/stripped.prmtop` (with optional `--ca` for `merge/calpha.{dcd,prmtop}`) while retaining read-only fallback support for legacy filenames.
- **Duplicate-Free Analysis Outputs**: Consolidated `analysis/` outputs under `figures/`, `tables/`, and `view/` with zero root duplicates or symlinks, fixed short-peptide alignment in `cmda view`, and fixed canonical `tables/qc.txt` Cα RMSD appending.
- **MD Save-Frequency Documentation**: Added frame/checkpoint interval guidance (`--traj-interval`, `--checkpoint-ps`) across tutorials and CLI help.

---

## [v0.4.1] - 2026-11-14 (Pure Canonical Stage Outputs & Tree Clutter Elimination)

### Changed
- **Pure 4-Digit Stage States (`stages/0001.xml` … `0024.xml`)**: Eliminated creation of redundant legacy `state_*.xml` hard links in `save_stage_artifacts`, ensuring equilibration stage checkpoints remain strictly un-duplicated and cleanly zero-padded.
- **Tutorial & Test Alignment**: Updated integration tests and tutorial tree documentation across `kras_apo`, `kras_apo_colab`, and `cdkl5_atpmg` to strictly reference canonical 4-digit stage states.

---

## [v0.4.0] - 2026-11-14 (Canonical Biophysical Layout & Directory Standardization)

### Added
- **Sibling Trajectory Deliverables (`merge/`)**: Trajectory post-processing (`cmda merge`) routes stripped trajectories (`protein.dcd`, `calpha.dcd`) and topologies (`protein.prmtop`, `calpha.prmtop`) into dedicated `simulation/<variant>/md/<replica>/merge/` subdirectories, eliminating clutter alongside production `chunks/`.
- **Uniform 4-Digit Stage Zero-Padding**: Equilibration stages and production chunks standardized to uniform 4-digit formatting (`stages/0001.xml` … `0024.xml`, `chunks/0001.dcd` … `%04d.dcd`).
- **Symmetrical 3-Partition Analysis Layout**: Analysis outputs across `eq/`, `md/r1-r3/`, and `compare/` strictly segregated into `figures/`, `tables/`, and `view/` subdirectories with zero loose root files.
- **Canonical Ensemble Statistics Routing (`md/avg/`)**: Triplicate aggregate statistics routed directly to `analysis/<variant>/md/avg/` with relative symlinks `avg` and `aggregate` pointing to `md/avg` for full backward compatibility.

### Changed
- Standardized tutorial documentation trees across all Colab tutorials (`kras_apo`, `kras_apo_colab`, `cdkl5_apo`, `cdkl5_atpmg`) to reflect the twin-tree architecture (`data/` vs `logs/`) and canonical subfolder organization.

---

## [v0.3.0] - 2026-11-02 (Native Biophysical Architecture & Core Workflows)

### Added
- **100% Native Biophysical Architecture**: Enforces Zero-JSON and Zero-TSV in scientific data trees (`data/`); all ground truth is natively derived from domain files (`.pdb`, `.prmtop`, `.inpcrd`, `.xml`, `.log`, `.dcd`, `.chk`, `.csv`, `.png`) with human-readable text completion markers (`*_DONE`).
- **Unified Scientific CLI (`cmda`)**: Single-keyword verbs (`fetch`, `model`, `prep`, `stage`, `sim`, `status`, `merge`, `analyze`, `compare`, `push`, `pull`, `view`, `snapshots`).
- **24-Stage Staged Equilibration Ladder**: Progressive NVT heating ($50\text{ K} \to 300\text{ K}$) and NPT restraint release ladder with automated headless QC figure generation (`qc.png`).
- **Amber & Solvation Engine**: Automated Amber `ff19SB` parameters, OPC 4-point water box, counterion neutralization, and PROPKA 3 pKa titration at physiological pH 7.4.
- **Core Scientific Workflows**: 5-minute Trp-cage cloud quickstart and KRAS Apo (Wild-Type vs. G12D) workflows for Google Colab and local workstations.
- **Trajectory Processing**: Automated cpptraj PBC autoimaging and solvent stripping (`cmda merge`) reducing storage footprints by >90%.

---

## [v0.2.0] - 2026-10-14 (Modular Architecture & Resilience)

### 📊 Release Summary (v0.1.0 vs. v0.2.0)

| Capability | v0.1.0 (Initial Beta) | v0.2.0 (Current Release) | Impact / Rationale |
| :--- | :--- | :--- | :--- |
| **Simulation Pipeline** | Monolithic single command | **5 Modular Stages** (`em`, `nvt`, `npt`, `qc`, `md`) | Eliminates wasted GPU hours if a run interrupts |
| **Replica Acceleration** | Re-equilibrates every replica | **Shared Directory (`eq/`)** forks `r1, r2, r3` with random seeds | **3× faster** multi-replica campaign setup |
| **Protonation Assignment** | Basic PDBFixer defaults | **PROPKA 3D pKa Titration (pH 7.4)** | Accurate AMBER Histidine states (`HIE`/`HID`/`HIP`) |
| **Solvent & Force Field** | TIP3P + ff14SB only | **OPC (4-point water) + AMBER `ff19SB`** + GAFF-2 | State-of-the-art kinase & protein accuracy |
| **Stability Validation** | Manual log inspection | **Automated Headless QC (`openmm qc`)** | Headless Matplotlib validation of density & temp |
| **Mutagenesis Engine** | Numbering reset to 1 | **Clinical / Biological Numbering (`--uniprot-numbering`)** | Preserves patient mutation indexing (e.g. L119R) |
| **Data Directory Tiers** | Flat `simulations/`, `structures/` | **Standardized Tiers**: `data/{structure,simulation,analysis}` | Clean project scaling and backward compatibility |
| **Automated Testing** | 0 tests | **Pytest Suite (`12/12 passing`)** | CI/CD regression protection |

---

### Added
- **Single-Keyword Modular Execution**: Direct CLI commands for `em`, `nvt`, `npt`, `qc`, and `md`.
- **Automated Equilibration QC**: Headless Matplotlib generation of temperature, density, and box volume convergence plots.
- **PROPKA & PDB2PQR Support**: Biological pKa titration at physiological pH 7.4 with audit logging (`protonation_summary.json`).
- **Template Re-alignment**: Modeller automatically aligns generated models back onto crystal template coordinates.
- **Comparative Multi-Series Tool**: `colabmda openmm compare` generates triplicate-averaged figures with $\text{mean} \pm \text{SD}$ bands.
- **PyMOL Live Visualization**: `colabmda openmm view` opens PyMOL centered directly on the mutation site.
- **Publication Grid Rendering**: `colabmda openmm snapshots` generates multi-panel comparative structural grids.

### Changed
- Renamed internal package `openmm_pw` to `openmm` to support protein, ligand, and multi-component systems.
- Upgraded default water model to `OPC` with automated virtual site placement (`addExtraParticles`).
- Refactored directory priority to look for `data/simulation/` first with smart fallbacks to legacy names.
- Expanded Sphinx documentation with 7 comprehensive standalone guides.

### Fixed
- Fixed AttributeError in `colabmda openmm stage` by safely resolving optional root and drive arguments.
- Fixed non-headless matplotlib crashes in Google Colab and remote SSH environments by enforcing `matplotlib.use('Agg')`.
- Fixed Modeller output filenames to cleanly match target mutation names.

---

## [v0.1.0] - 2026-06-18 (Initial Beta)

### Added
- **Modular Pipeline**: Initial CLI for EM, NVT, NPT, and Production MD.
- **Resume-Safe Engine**: Integrated checkpointing logic for fail-safe simulations on Google Colab.
- **Modeling**: Automated Wild-Type building and mutation support via Modeller.
- **Analysis**: Basic trajectory merging and comparative RMSD/Rg/RMSF analysis tools.
- **CI/CD Standards**: Added GitHub Actions workflows, Black formatting, and Ruff linting.
