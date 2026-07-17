# virtul-screening

用于进行虚拟筛选 workflow 的仓库。

## Virtual Screening Workflow Skills

This repository currently contains three reusable Codex skills for small-molecule virtual-screening workflows.

## Skills

- `chemical-library-cleaning`: build and audit cleaned 2D screening libraries from vendor files.
- `ligand-protonation-handoff`: prepare cleaned 2D records for downstream 3D ligand generation by handling protonation-state handoff and explicit-hydrogen eligibility.
- `ligand-3d-pdbqt-preparation`: generate audited 3D ligand structures and PDBQT files for docking engines such as Vina, Uni-Dock, and AutoDock-GPU.

## Recommended Order

1. Run `chemical-library-cleaning` to preserve provenance, validate structures, deduplicate, and create a cleaned 2D library.
2. Run `ligand-protonation-handoff` to make an auditable pH/protomer decision before 3D generation.
3. Run `ligand-3d-pdbqt-preparation` to generate reproducible 3D SDF and PDBQT docking inputs.

Each skill has its own `SKILL.md`, references, scripts, and self-test entry point.
