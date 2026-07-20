# virtul-screening

用于进行虚拟筛选 workflow 的仓库。

## Virtual Screening Workflow Skills

This repository currently contains three reusable Codex skills for small-molecule virtual-screening workflows.

## Skills

- `chemical-library-cleaning`: build and audit cleaned 2D screening libraries from vendor files.
- `ligand-protonation-handoff`: prepare cleaned 2D records for downstream 3D ligand generation by handling protonation-state handoff and explicit-hydrogen eligibility.
- `ligand-3d-pdbqt-preparation`: convert quality-gated, selected protonated ligands from `eligible_for_3d.csv` into an auditable docking-input package. It rebuilds explicit hydrogens, generates a reproducible ETKDGv3 conformer ensemble, optimizes with MMFF94s and UFF fallback, retains the lowest-energy converged conformer, and performs geometry, stereochemistry, and SDF round-trip QC. It writes `source_3d_qc.sdf` as the complete pre-docking chemical-topology template, then uses Meeko to create per-ligand PDBQT files, AutoDock atom types, Gasteiger charges, rotatable-bond torsion trees, and a PDBQT manifest for Vina, Uni-Dock, or AutoDock-GPU.

## Recommended Order

1. Run `chemical-library-cleaning` to preserve provenance, validate structures, deduplicate, and create a cleaned 2D library.
2. Run `ligand-protonation-handoff` to make an auditable pH/protomer decision before 3D generation.
3. Run `ligand-3d-pdbqt-preparation` to generate QC-checked 3D structures, `source_3d_qc.sdf`, and Meeko PDBQT docking inputs.
4. Dock the PDBQT inputs with Uni-Dock. For GNINA `--score_only`, reconstruct a docked-pose SDF by mapping each Uni-Dock pose PDBQT's heavy-atom coordinates back onto the matching `source_3d_qc.sdf` topology, then regenerate explicit hydrogens and run pose QC. Do not treat the pre-docking `source_3d_qc.sdf` itself as a docked pose.

Each skill has its own `SKILL.md`, references, scripts, and self-test entry point.
