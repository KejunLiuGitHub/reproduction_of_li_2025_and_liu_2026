# Simulation files and trajectories

Use this index to locate the exact coordinate trajectory, CP2K input, starting coordinates and energy file for each released case. Download a study archive, extract it from the repository root, then open the XYZ path shown below in VMD or OVITO as a multi-frame trajectory. CP2K XYZ frame headers record the MD step and time. For numerical reanalysis, use the replay commands in [Li instructions](REPRODUCE.md) or [Liu instructions](LIU2026_REPRODUCE.md).

The time range is the first through last saved frame on the simulation clock. A continuation can begin after zero. Archived segments, smoke tests and temporary snapshots have distinct coverage. An unbiased segment may start from a biased or controlled preparation. See the case manifests for preparation histories and the [additional collection catalogue](ADDITIONAL_RESULTS.md) for files outside these archives.

## Download simulation files

The [8 December 2026 Release](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/tag/raw-data-2026.12.08) adds files from our replication runs, including the complete original-coordinate Li controls and the Liu interface metadynamics coordinate segments. The 19 November releases remain available as the original snapshots.

- [Li 2025 — two completed original-coordinate controls](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/li2025-complete-controls.tar.gz) · 103.4 MB, 22 files, 2 XYZ trajectory files.
- [Li 2025 — original bulk/interface chains and early releases](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/li2025-raw-original-chains.tar.gz) · 907.4 MB, 133 files, 13 XYZ trajectory files.
- [Li 2025 — water orientation, selected-state releases and control smoke runs](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/li2025-raw-controls.tar.gz) · 312.3 MB, 142 files, 14 XYZ trajectory files.
- [Li 2025 — reactant-start chain, author snapshots and restrained preparation](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/li2025-raw-preparation-and-releases.tar.gz) · 498.0 MB, 174 files, 17 XYZ trajectory files.
- [Liu 2026 — direct download of the eight interface metadynamics XYZ segments](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/liu2026-interface-coordinate-trajectories.tar.gz) · 94.4 MB, 8 files, 8 XYZ trajectory files.
- [Liu 2026 — interface metadynamics records and full stdout](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/liu2026-raw-interface-metadynamics.tar.gz) · 1,240.4 MB, 103 files, 8 XYZ trajectory files.
- [Liu 2026 — adjacent metadynamics preparation and seed inputs](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/liu2026-interface-metadynamics-inputs.tar.gz) · 0.1 MB, 51 files, 0 XYZ trajectory files.
- [Liu 2026 — source orientation/preparation history](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/liu2026-raw-orientation-preparation.tar.gz) · 132.0 MB, 28 files, 1 XYZ trajectory file.
- [Liu 2026 — five frame-start runs and saved continuation fragments](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/liu2026-raw-frame-starts.tar.gz) · 200.6 MB, 119 files, 8 XYZ trajectory files.
- [Liu 2026 — four proton-location protocols with raw A, B1 and B2 stages](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/liu2026-raw-proton-location.tar.gz) · 364.8 MB, 236 files, 20 XYZ trajectory files.
- [Liu 2026 — original-seed unbiased and weak/strong guided runs](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/liu2026-raw-guided-and-unbiased.tar.gz) · 127.5 MB, 78 files, 6 XYZ trajectory files.

Browse the [machine-readable archive index](../metadata/RAW_SIMULATION_ARCHIVES.json) for member paths and hashes before downloading a bundle. Check archive downloads against [SHA256SUMS](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/SHA256SUMS). Each scientific archive includes a `MANIFEST.json` with file sizes, SHA-256 values and saved XYZ coverage. Where a text file contains server identity or infrastructure paths, the export normalizes those fields and records both the published and source hashes. Coordinates, energies and bias records retain their saved numerical contents. For a CP2K rerun, resolve the installation paths for the basis sets, potentials and dispersion data and follow the run's recorded restart dependencies. These archives support inspection of saved trajectories and full numerical output. Rolling checkpoints, working copies and wavefunction caches are outside this export. The release scope is the dynamics used in the public comparison and their preparation records. The [additional collection catalogue](ADDITIONAL_RESULTS.md) tracks the separate bulk, static, exploratory and unpublished collections.

The cluster copies of `BASIS_MOLOPT`, `GTH_POTENTIALS` and `dftd3.dat` match the official [CP2K 9.1.0 data files](https://github.com/cp2k/cp2k/tree/v9.1.0/data) byte for byte. Their expected SHA-256 values are in the archive index.

The supplementary [collaborator ORCA archive](../data/collaborator-orca-2026-12-08/README.md) provides static DFT inputs, outputs and starting Hessians.

## Play the trajectories

1. Download and extract the [offline XYZ viewer](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/cp2k-xyz-viewer.zip).
2. Open `index.html` from the extracted viewer folder in a browser with WebGL. Load a decompressed `.xyz` file.
3. Drag the model to rotate and use the slider or Play to inspect saved frames. The display reports the frame, MD step and time from the file.

![Offline XYZ viewer displaying Li job 8572577 at saved frame 501 and time 5.000 ps](li-original-trajectory-preview.png)

### Li original-coordinate controls

| Case | Job | Saved time (ps) | Frames | Direct XYZ download |
|---|---:|---:|---:|---|
| `r1150_original` | 8572577 | 0–5.000 | 501 | [XYZ.gz](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/r1150_original-pos-1.xyz.gz) |
| `r2200_original` | 8572578 | 0–5.000 | 501 | [XYZ.gz](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/raw-data-2026.12.08/r2200_original-pos-1.xyz.gz) |

These are unbiased observation runs with a recorded preparation history. The case archive contains the input, starting coordinates, complete CP2K stdout, energy history, final restart, and validation records. Extract it into the repository root and replay either case using the [complete-control manifest](../data/LI2025_COMPLETE_CONTROLS.json):

```bash
python tools/reproduce_case.py --case r1150_original \
  --datasets data/LI2025_COMPLETE_CONTROLS.json --out results/r1150_full
python tools/reproduce_case.py --case r2200_original \
  --datasets data/LI2025_COMPLETE_CONTROLS.json --out results/r2200_full
```

Both replays reproduce the saved 501-frame coverage and reported distance statistics. The technical checks concern data completeness. Human review for structural claims remains pending.

### Liu stopped interface metadynamics chains

The six main-chain segments and two seed-branch files retain every complete XYZ frame saved in their respective files. The final COLVAR/HILLS histories may extend beyond the last saved coordinate and may repeat boundary steps. The three chains stopped before the 100 ps sampling target, so the coordinate release adds coverage for inspection while the barrier comparison remains incomplete.

| Chain or segment | Slurm jobs | Raw XYZ path within the archive | Saved time (ps) | Frames |
|---|---|---|---:|---:|
| `hms_iface` | 8554459 | `repl_liu2026/iface/hms_iface/hms_iface-pos-1.xyz` | 0.000–4.530 | 454 |
| `hms_iface_resume_seg1` | 8554928 | `repl_liu2026/iface/hms_iface_resume_seg1/hms_iface-pos-1.xyz` | 4.510–16.800 | 1230 |
| `hms_iface_resume_seg2` | 8554929 | `repl_liu2026/iface/hms_iface_resume_seg2/hms_iface-pos-1.xyz` | 16.810–28.210 | 1141 |
| `hms_iface_resume_seg3` | 8554930 | `repl_liu2026/iface/hms_iface_resume_seg3/hms_iface-pos-1.xyz` | 28.210–40.500 | 1230 |
| `hms_iface_resume_seg4` | 8554931 | `repl_liu2026/iface/hms_iface_resume_seg4/hms_iface-pos-1.xyz` | 40.510–52.800 | 1230 |
| `hms_iface_resume_seg5` | 8554932 | `repl_liu2026/iface/hms_iface_resume_seg5/hms_iface-pos-1.xyz` | 52.810–60.650 | 785 |
| `metad_seed_step340/hms_iface` | 8562429, 8562431 | `repl_liu2026/iface/metad_seed_step340/hms_iface/hms_iface-pos-1.xyz` | 0.000–19.290 | 1930 |
| `metad_seed_step890/hms_iface` | 8562418, 8562419 | `repl_liu2026/iface/metad_seed_step890/hms_iface/hms_iface-pos-1.xyz` | 0.000–13.610 | 1364 |

The orientation/preparation source has 1,001 saved frames from 0 to 10 ps. Its `iface_equil-pos-1.xyz` is supplied in the preparation archive alongside its CP2K and PLUMED inputs and logs.

## Li 2025 — selected 19 November snapshot

[Download the archive](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/v2026.11.19/li2025-selected-data-2026-11-19.tar.gz) · [Case manifest](../data/DATASETS.json)

These include archived production/continuation segments, smoke runs and two historical prefixes.

| Case | Job | Saved time (ps) | Frames | Dynamics | Coverage |
|---|---|---:|---:|---|---|
| [`p_iface_v2`](#li2025-p-iface-v2) | 8569494 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`p_iface_v2_smoke`](#li2025-p-iface-v2-smoke) | 8569494 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r_eq_metad`](#li2025-r-eq-metad) | 8569493 | 0.000–10.000 | 1001 | Biased | Archived segment |
| [`r_eq_metad_smoke`](#li2025-r-eq-metad-smoke) | 8569493 | 0.000–0.020 | 3 | Biased | Smoke test |
| [`relax_v2`](#li2025-relax-v2) | 8569495 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`relax_v2_smoke`](#li2025-relax-v2-smoke) | 8569495 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`bulk_r1_fix1`](#li2025-bulk-r1-fix1) | — | 0.000–10.000 | 1001 | Biased | Archived segment |
| [`bulk_r1_seg2`](#li2025-bulk-r1-seg2) | — | 10.010–20.000 | 1000 | Biased | Archived segment |
| [`event_unbiased_s1`](#li2025-event-unbiased-s1) | — | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`event_unbiased_s2`](#li2025-event-unbiased-s2) | — | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`event_unbiased_s3`](#li2025-event-unbiased-s3) | — | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`interface_event_unbiased_s1`](#li2025-interface-event-unbiased-s1) | 8566899 | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`interface_event_unbiased_s2`](#li2025-interface-event-unbiased-s2) | 8568085 | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`interface_event_unbiased_s3`](#li2025-interface-event-unbiased-s3) | 8568086 | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`interface_r1_fix1`](#li2025-interface-r1-fix1) | — | 0.000–10.000 | 1001 | Biased | Archived segment |
| [`interface_r1_seg2`](#li2025-interface-r1-seg2) | — | 10.010–20.000 | 1000 | Biased | Archived segment |
| [`interface_r1_seg3`](#li2025-interface-r1-seg3) | 8568711 | 20.010–30.000 | 1000 | Biased | Archived segment |
| [`interface_r1_seg4`](#li2025-interface-r1-seg4) | 8571154 | 30.010–40.000 | 1000 | Biased | Archived segment |
| [`interface_r1_seg5`](#li2025-interface-r1-seg5) | 8572387 | 40.010–50.000 | 1000 | Biased | Archived segment |
| [`r1150_original`](#li2025-r1150-original) | 8572577 | 0.000–2.930 | 294 | Unbiased | Historical prefix |
| [`r1150_original_smoke`](#li2025-r1150-original-smoke) | 8572577 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r2200_original`](#li2025-r2200-original) | 8572578 | 0.000–3.100 | 311 | Unbiased | Historical prefix |
| [`r2200_original_smoke`](#li2025-r2200-original-smoke) | 8572578 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r1150_oc_donor`](#li2025-r1150-oc-donor) | 8572523 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`r1150_oc_donor_smoke`](#li2025-r1150-oc-donor-smoke) | 8572523 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r1150_reverse`](#li2025-r1150-reverse) | 8572524 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`r1150_reverse_smoke`](#li2025-r1150-reverse-smoke) | 8572524 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r2200_oc_donor`](#li2025-r2200-oc-donor) | 8572525 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`r2200_oc_donor_smoke`](#li2025-r2200-oc-donor-smoke) | 8572525 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r2200_reverse`](#li2025-r2200-reverse) | 8572526 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`r2200_reverse_smoke`](#li2025-r2200-reverse-smoke) | 8572526 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`natural_original40`](#li2025-natural-original40) | 8572454 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`natural_original40_smoke`](#li2025-natural-original40-smoke) | 8572454 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`natural_r19830`](#li2025-natural-r19830) | 8572455 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`natural_r19830_smoke`](#li2025-natural-r19830-smoke) | 8572455 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r_eq_metad_seg2`](#li2025-r-eq-metad-seg2) | 8571156 | 10.010–20.000 | 1000 | Biased | Archived segment |
| [`p_bulk`](#li2025-p-bulk) | 8568511 | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`p_bulk_smoke`](#li2025-p-bulk-smoke) | 8568511 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`p_interface`](#li2025-p-interface) | 8568510 | 0.000–3.000 | 301 | Unbiased | Archived segment |
| [`p_interface_smoke`](#li2025-p-interface-smoke) | 8568510 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`r_interface_eq`](#li2025-r-interface-eq) | 8568513 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`r_interface_eq_smoke`](#li2025-r-interface-eq-smoke) | 8568513 | 0.000–0.020 | 3 | Unbiased | Smoke test |
| [`relax`](#li2025-relax) | 8568949 | 0.000–2.000 | 201 | Biased | Archived segment |
| [`release`](#li2025-release) | 8568949 | 2.010–7.000 | 500 | Unbiased | Archived segment |
| [`release_smoke`](#li2025-release-smoke) | 8568949 | 0.030–0.040 | 2 | Unbiased | Smoke test |
| [`smoke`](#li2025-smoke) | — | 0.000–0.020 | 3 | Biased | Smoke test |

<details>
<summary>Li 2025 file paths for each case</summary>

#### li2025-p-iface-v2

- Trajectory `data/server/li2025_branches_20261112/p_iface_v2/p_iface_v2-pos-1.xyz`
- Input `data/server/li2025_branches_20261112/p_iface_v2/p_iface_v2.inp`
- Starting coordinates `data/server/li2025_branches_20261112/p_iface_v2/p_iface_v2.xyz`
- Energy `data/server/li2025_branches_20261112/p_iface_v2/p_iface_v2-1.ener`

#### li2025-p-iface-v2-smoke

- Trajectory `data/server/li2025_branches_20261112/p_iface_v2_smoke/p_iface_v2_smoke-pos-1.xyz`
- Input `data/server/li2025_branches_20261112/p_iface_v2_smoke/p_iface_v2_smoke.inp`
- Starting coordinates `data/server/li2025_branches_20261112/p_iface_v2_smoke/p_iface_v2.xyz`
- Energy `data/server/li2025_branches_20261112/p_iface_v2_smoke/p_iface_v2_smoke-1.ener`

#### li2025-r-eq-metad

- Trajectory `data/server/li2025_branches_20261112/r_eq_metad/r_eq_metad-pos-1.xyz`
- Input `data/server/li2025_branches_20261112/r_eq_metad/r_eq_metad.inp`
- Starting coordinates `data/server/li2025_branches_20261112/r_eq_metad/r_eq_metad.xyz`
- Energy `data/server/li2025_branches_20261112/r_eq_metad/r_eq_metad-1.ener`

#### li2025-r-eq-metad-smoke

- Trajectory `data/server/li2025_branches_20261112/r_eq_metad_smoke/r_eq_metad_smoke-pos-1.xyz`
- Input `data/server/li2025_branches_20261112/r_eq_metad_smoke/r_eq_metad_smoke.inp`
- Starting coordinates `data/server/li2025_branches_20261112/r_eq_metad_smoke/r_eq_metad.xyz`
- Energy `data/server/li2025_branches_20261112/r_eq_metad_smoke/r_eq_metad_smoke-1.ener`

#### li2025-relax-v2

- Trajectory `data/server/li2025_branches_20261112/relax_v2/relax_v2-pos-1.xyz`
- Input `data/server/li2025_branches_20261112/relax_v2/relax_v2.inp`
- Starting coordinates `data/server/li2025_branches_20261112/relax_v2/relax_v2.xyz`
- Energy `data/server/li2025_branches_20261112/relax_v2/relax_v2-1.ener`

#### li2025-relax-v2-smoke

- Trajectory `data/server/li2025_branches_20261112/relax_v2_smoke/relax_v2_smoke-pos-1.xyz`
- Input `data/server/li2025_branches_20261112/relax_v2_smoke/relax_v2_smoke.inp`
- Starting coordinates `data/server/li2025_branches_20261112/relax_v2_smoke/relax_v2.xyz`
- Energy `data/server/li2025_branches_20261112/relax_v2_smoke/relax_v2_smoke-1.ener`

#### li2025-bulk-r1-fix1

- Trajectory `data/server/li2025_direct/bulk_r1_fix1/bulk_r1-pos-1.xyz`
- Input `data/server/li2025_direct/bulk_r1_fix1/bulk_r1.inp`
- Starting coordinates `data/server/li2025_direct/bulk_r1_fix1/bulk_r1.xyz`
- Energy `data/server/li2025_direct/bulk_r1_fix1/bulk_r1-1.ener`

#### li2025-bulk-r1-seg2

- Trajectory `data/server/li2025_direct/bulk_r1_seg2/bulk_r1-pos-1.xyz`
- Input `data/server/li2025_direct/bulk_r1_seg2/bulk_r1_seg2.inp`
- Starting coordinates `data/server/li2025_direct/bulk_r1_seg2/bulk_r1.xyz`
- Energy `data/server/li2025_direct/bulk_r1_seg2/bulk_r1-1.ener`

#### li2025-event-unbiased-s1

- Trajectory `data/server/li2025_direct/event_unbiased_s1/bulk_r1_unbiased-pos-1.xyz`
- Input `data/server/li2025_direct/event_unbiased_s1/event_unbiased_s1.inp`
- Starting coordinates `data/server/li2025_direct/event_unbiased_s1/bulk_r1_event12270.xyz`
- Energy `data/server/li2025_direct/event_unbiased_s1/bulk_r1_unbiased-1.ener`

#### li2025-event-unbiased-s2

- Trajectory `data/server/li2025_direct/event_unbiased_s2/bulk_r1_unbiased-pos-1.xyz`
- Input `data/server/li2025_direct/event_unbiased_s2/event_unbiased_s2.inp`
- Starting coordinates `data/server/li2025_direct/event_unbiased_s2/bulk_r1_event12270.xyz`
- Energy `data/server/li2025_direct/event_unbiased_s2/bulk_r1_unbiased-1.ener`

#### li2025-event-unbiased-s3

- Trajectory `data/server/li2025_direct/event_unbiased_s3/bulk_r1_unbiased-pos-1.xyz`
- Input `data/server/li2025_direct/event_unbiased_s3/event_unbiased_s3.inp`
- Starting coordinates `data/server/li2025_direct/event_unbiased_s3/bulk_r1_event12270.xyz`
- Energy `data/server/li2025_direct/event_unbiased_s3/bulk_r1_unbiased-1.ener`

#### li2025-interface-event-unbiased-s1

- Trajectory `data/server/li2025_direct/interface_event_unbiased_s1/interface_r1_unbiased-pos-1.xyz`
- Input `data/server/li2025_direct/interface_event_unbiased_s1/interface_event_unbiased_s1.inp`
- Starting coordinates `data/server/li2025_direct/interface_event_unbiased_s1/interface_r1_event10410.xyz`
- Energy `data/server/li2025_direct/interface_event_unbiased_s1/interface_r1_unbiased-1.ener`

#### li2025-interface-event-unbiased-s2

- Trajectory `data/server/li2025_direct/interface_event_unbiased_s2/interface_r1_unbiased-pos-1.xyz`
- Input `data/server/li2025_direct/interface_event_unbiased_s2/interface_event_unbiased_s2.inp`
- Starting coordinates `data/server/li2025_direct/interface_event_unbiased_s2/interface_r1_event10410.xyz`
- Energy `data/server/li2025_direct/interface_event_unbiased_s2/interface_r1_unbiased-1.ener`

#### li2025-interface-event-unbiased-s3

- Trajectory `data/server/li2025_direct/interface_event_unbiased_s3/interface_r1_unbiased-pos-1.xyz`
- Input `data/server/li2025_direct/interface_event_unbiased_s3/interface_event_unbiased_s3.inp`
- Starting coordinates `data/server/li2025_direct/interface_event_unbiased_s3/interface_r1_event10410.xyz`
- Energy `data/server/li2025_direct/interface_event_unbiased_s3/interface_r1_unbiased-1.ener`

#### li2025-interface-r1-fix1

- Trajectory `data/server/li2025_direct/interface_r1_fix1/interface_r1-pos-1.xyz`
- Input `data/server/li2025_direct/interface_r1_fix1/interface_r1.inp`
- Starting coordinates `data/server/li2025_direct/interface_r1_fix1/interface_r1.xyz`
- Energy `data/server/li2025_direct/interface_r1_fix1/interface_r1-1.ener`

#### li2025-interface-r1-seg2

- Trajectory `data/server/li2025_direct/interface_r1_seg2/interface_r1-pos-1.xyz`
- Input `data/server/li2025_direct/interface_r1_seg2/interface_r1_seg2.inp`
- Starting coordinates `data/server/li2025_direct/interface_r1_seg2/interface_r1.xyz`
- Energy `data/server/li2025_direct/interface_r1_seg2/interface_r1-1.ener`

#### li2025-interface-r1-seg3

- Trajectory `data/server/li2025_extend_20261111/interface_r1_seg3/interface_r1-pos-1.xyz`
- Input `data/server/li2025_extend_20261111/interface_r1_seg3/interface_r1_seg3.inp`
- Starting coordinates `data/server/li2025_extend_20261111/interface_r1_seg3/interface_r1.xyz`
- Energy `data/server/li2025_extend_20261111/interface_r1_seg3/interface_r1-1.ener`

#### li2025-interface-r1-seg4

- Trajectory `data/server/li2025_extend_20261113/interface_r1_seg4/interface_r1-pos-1.xyz`
- Input `data/server/li2025_extend_20261113/interface_r1_seg4/interface_r1_seg4.inp`
- Starting coordinates `data/server/li2025_extend_20261113/interface_r1_seg4/interface_r1.xyz`
- Energy `data/server/li2025_extend_20261113/interface_r1_seg4/interface_r1-1.ener`

#### li2025-interface-r1-seg5

- Trajectory `data/server/li2025_extend_20261115/interface_r1_seg5/interface_r1-pos-1.xyz`
- Input `data/server/li2025_extend_20261115/interface_r1_seg5/interface_r1_seg5.inp`
- Starting coordinates `data/server/li2025_extend_20261115/interface_r1_seg5/interface_r1.xyz`
- Energy `data/server/li2025_extend_20261115/interface_r1_seg5/interface_r1-1.ener`

#### li2025-r1150-original

- Trajectory `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original/r1150_original-pos-1.xyz`
- Input `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original/r1150_original.inp`
- Starting coordinates `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original/r1150_original.xyz`
- Energy `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original/r1150_original-1.ener`

#### li2025-r1150-original-smoke

- Trajectory `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original_smoke/r1150_original_smoke-pos-1.xyz`
- Input `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original_smoke/r1150_original_smoke.inp`
- Starting coordinates `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original_smoke/r1150_original.xyz`
- Energy `data/server/li2025_hbcontrol_20261118/production_v1/runs/r1150_original_smoke/r1150_original_smoke-1.ener`

#### li2025-r2200-original

- Trajectory `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original/r2200_original-pos-1.xyz`
- Input `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original/r2200_original.inp`
- Starting coordinates `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original/r2200_original.xyz`
- Energy `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original/r2200_original-1.ener`

#### li2025-r2200-original-smoke

- Trajectory `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original_smoke/r2200_original_smoke-pos-1.xyz`
- Input `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original_smoke/r2200_original_smoke.inp`
- Starting coordinates `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original_smoke/r2200_original.xyz`
- Energy `data/server/li2025_hbcontrol_20261118/production_v1/runs/r2200_original_smoke/r2200_original_smoke-1.ener`

#### li2025-r1150-oc-donor

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor/r1150_oc_donor-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor/r1150_oc_donor.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor/r1150_oc_donor.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor/r1150_oc_donor-1.ener`

#### li2025-r1150-oc-donor-smoke

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor_smoke/r1150_oc_donor_smoke-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor_smoke/r1150_oc_donor_smoke.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor_smoke/r1150_oc_donor.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_oc_donor_smoke/r1150_oc_donor_smoke-1.ener`

#### li2025-r1150-reverse

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse/r1150_reverse-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse/r1150_reverse.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse/r1150_reverse.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse/r1150_reverse-1.ener`

#### li2025-r1150-reverse-smoke

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse_smoke/r1150_reverse_smoke-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse_smoke/r1150_reverse_smoke.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse_smoke/r1150_reverse.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r1150_reverse_smoke/r1150_reverse_smoke-1.ener`

#### li2025-r2200-oc-donor

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor/r2200_oc_donor-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor/r2200_oc_donor.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor/r2200_oc_donor.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor/r2200_oc_donor-1.ener`

#### li2025-r2200-oc-donor-smoke

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor_smoke/r2200_oc_donor_smoke-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor_smoke/r2200_oc_donor_smoke.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor_smoke/r2200_oc_donor.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_oc_donor_smoke/r2200_oc_donor_smoke-1.ener`

#### li2025-r2200-reverse

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse/r2200_reverse-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse/r2200_reverse.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse/r2200_reverse.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse/r2200_reverse-1.ener`

#### li2025-r2200-reverse-smoke

- Trajectory `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse_smoke/r2200_reverse_smoke-pos-1.xyz`
- Input `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse_smoke/r2200_reverse_smoke.inp`
- Starting coordinates `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse_smoke/r2200_reverse.xyz`
- Energy `data/server/li2025_hbintervention_20261116/production_v1/runs/r2200_reverse_smoke/r2200_reverse_smoke-1.ener`

#### li2025-natural-original40

- Trajectory `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40/natural_original40-pos-1.xyz`
- Input `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40/natural_original40.inp`
- Starting coordinates `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40/natural_original40.xyz`
- Energy `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40/natural_original40-1.ener`

#### li2025-natural-original40-smoke

- Trajectory `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40_smoke/natural_original40_smoke-pos-1.xyz`
- Input `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40_smoke/natural_original40_smoke.inp`
- Starting coordinates `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40_smoke/natural_original40.xyz`
- Energy `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_original40_smoke/natural_original40_smoke-1.ener`

#### li2025-natural-r19830

- Trajectory `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830/natural_r19830-pos-1.xyz`
- Input `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830/natural_r19830.inp`
- Starting coordinates `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830/natural_r19830.xyz`
- Energy `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830/natural_r19830-1.ener`

#### li2025-natural-r19830-smoke

- Trajectory `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830_smoke/natural_r19830_smoke-pos-1.xyz`
- Input `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830_smoke/natural_r19830_smoke.inp`
- Starting coordinates `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830_smoke/natural_r19830.xyz`
- Energy `data/server/li2025_hbnetwork_20261116/production_v1/runs/natural_r19830_smoke/natural_r19830_smoke-1.ener`

#### li2025-r-eq-metad-seg2

- Trajectory `data/server/li2025_r_extend_20261113/r_eq_metad_seg2/r_eq_metad-pos-1.xyz`
- Input `data/server/li2025_r_extend_20261113/r_eq_metad_seg2/r_eq_metad_seg2.inp`
- Starting coordinates `data/server/li2025_r_extend_20261113/r_eq_metad_seg2/r_eq_metad.xyz`
- Energy `data/server/li2025_r_extend_20261113/r_eq_metad_seg2/r_eq_metad-1.ener`

#### li2025-p-bulk

- Trajectory `data/server/li2025_recovery_20261111/p_bulk/p_bulk-pos-1.xyz`
- Input `data/server/li2025_recovery_20261111/p_bulk/p_bulk.inp`
- Starting coordinates `data/server/li2025_recovery_20261111/p_bulk/p_bulk.xyz`
- Energy `data/server/li2025_recovery_20261111/p_bulk/p_bulk-1.ener`

#### li2025-p-bulk-smoke

- Trajectory `data/server/li2025_recovery_20261111/p_bulk_smoke/p_bulk_smoke-pos-1.xyz`
- Input `data/server/li2025_recovery_20261111/p_bulk_smoke/p_bulk_smoke.inp`
- Starting coordinates `data/server/li2025_recovery_20261111/p_bulk_smoke/p_bulk.xyz`
- Energy `data/server/li2025_recovery_20261111/p_bulk_smoke/p_bulk_smoke-1.ener`

#### li2025-p-interface

- Trajectory `data/server/li2025_recovery_20261111/p_interface/p_interface-pos-1.xyz`
- Input `data/server/li2025_recovery_20261111/p_interface/p_interface.inp`
- Starting coordinates `data/server/li2025_recovery_20261111/p_interface/p_interface.xyz`
- Energy `data/server/li2025_recovery_20261111/p_interface/p_interface-1.ener`

#### li2025-p-interface-smoke

- Trajectory `data/server/li2025_recovery_20261111/p_interface_smoke/p_interface_smoke-pos-1.xyz`
- Input `data/server/li2025_recovery_20261111/p_interface_smoke/p_interface_smoke.inp`
- Starting coordinates `data/server/li2025_recovery_20261111/p_interface_smoke/p_interface.xyz`
- Energy `data/server/li2025_recovery_20261111/p_interface_smoke/p_interface_smoke-1.ener`

#### li2025-r-interface-eq

- Trajectory `data/server/li2025_recovery_20261111/r_interface_eq/r_interface_eq-pos-1.xyz`
- Input `data/server/li2025_recovery_20261111/r_interface_eq/r_interface_eq.inp`
- Starting coordinates `data/server/li2025_recovery_20261111/r_interface_eq/r_interface_eq.xyz`
- Energy `data/server/li2025_recovery_20261111/r_interface_eq/r_interface_eq-1.ener`

#### li2025-r-interface-eq-smoke

- Trajectory `data/server/li2025_recovery_20261111/r_interface_eq_smoke/r_interface_eq_smoke-pos-1.xyz`
- Input `data/server/li2025_recovery_20261111/r_interface_eq_smoke/r_interface_eq_smoke.inp`
- Starting coordinates `data/server/li2025_recovery_20261111/r_interface_eq_smoke/r_interface_eq.xyz`
- Energy `data/server/li2025_recovery_20261111/r_interface_eq_smoke/r_interface_eq_smoke-1.ener`

#### li2025-relax

- Trajectory `data/server/li2025_solvation_20261111/relax/relax-pos-1.xyz`
- Input `data/server/li2025_solvation_20261111/relax/relax.inp`
- Starting coordinates `data/server/li2025_solvation_20261111/relax/event10410.xyz`
- Energy `data/server/li2025_solvation_20261111/relax/relax-1.ener`

#### li2025-release

- Trajectory `data/server/li2025_solvation_20261111/release/release-pos-1.xyz`
- Input `data/server/li2025_solvation_20261111/release/release.inp`
- Starting coordinates `data/server/li2025_solvation_20261111/release/event10410.xyz`
- Energy `data/server/li2025_solvation_20261111/release/release-1.ener`

#### li2025-release-smoke

- Trajectory `data/server/li2025_solvation_20261111/release_smoke/release_smoke-pos-1.xyz`
- Input `data/server/li2025_solvation_20261111/release_smoke/release_smoke.inp`
- Starting coordinates `data/server/li2025_solvation_20261111/release_smoke/event10410.xyz`
- Energy `data/server/li2025_solvation_20261111/release_smoke/release_smoke-1.ener`

#### li2025-smoke

- Trajectory `data/server/li2025_solvation_20261111/smoke/smoke-pos-1.xyz`
- Input `data/server/li2025_solvation_20261111/smoke/smoke.inp`
- Starting coordinates `data/server/li2025_solvation_20261111/smoke/event10410.xyz`
- Energy `data/server/li2025_solvation_20261111/smoke/smoke-1.ener`

</details>

## Liu 2026 — selected 19 November snapshot

[Download the archive](https://github.com/KejunLiuGitHub/reproduction_of_li_2025_and_liu_2026/releases/download/liu2026-v2026.11.19/liu2026-selected-data-2026-11-19.tar.gz) · [Case manifest](../data/LIU2026_DATASETS.json)

Each A+B and B-only pair overlaps. The five `frame_ic_*` entries are the first 3 ps of a planned 5 ps protocol.

| Case | Job | Saved time (ps) | Frames | Dynamics | Coverage |
|---|---|---:|---:|---|---|
| [`proton_r1`](#liu2026-proton-r1) | 8555023 | 1.010–6.000 | 500 | Unbiased | Archived segment |
| [`proton_r1_full_ab`](#liu2026-proton-r1-full-ab) | 8555023 | 0.000–6.000 | 601 | Mixed A+B | Archived segment |
| [`proton_r2`](#liu2026-proton-r2) | 8555025 | 1.010–6.000 | 500 | Unbiased | Archived segment |
| [`proton_r2_full_ab`](#liu2026-proton-r2-full-ab) | 8555025 | 0.000–6.000 | 601 | Mixed A+B | Archived segment |
| [`control_r1`](#liu2026-control-r1) | 8555022 | 1.010–6.000 | 500 | Unbiased | Archived segment |
| [`control_r1_full_ab`](#liu2026-control-r1-full-ab) | 8555022 | 0.000–6.000 | 601 | Mixed A+B | Archived segment |
| [`control_r2`](#liu2026-control-r2) | 8555024 | 1.010–6.000 | 500 | Unbiased | Archived segment |
| [`control_r2_full_ab`](#liu2026-control-r2-full-ab) | 8555024 | 0.000–6.000 | 601 | Mixed A+B | Archived segment |
| [`frame_ic_1`](#liu2026-frame-ic-1) | 8554943 | 0.000–3.000 | 301 | Unbiased | 3 ps B1, 5 ps protocol unfinished |
| [`frame_ic_2`](#liu2026-frame-ic-2) | 8554944 | 0.000–3.000 | 301 | Unbiased | 3 ps B1, 5 ps protocol unfinished |
| [`frame_ic_3`](#liu2026-frame-ic-3) | 8554945 | 0.000–3.000 | 301 | Unbiased | 3 ps B1, 5 ps protocol unfinished |
| [`frame_ic_4`](#liu2026-frame-ic-4) | 8554946 | 0.000–3.000 | 301 | Unbiased | 3 ps B1, 5 ps protocol unfinished |
| [`frame_ic_5`](#liu2026-frame-ic-5) | 8554947 | 0.000–3.000 | 301 | Unbiased | 3 ps B1, 5 ps protocol unfinished |
| [`original_seed_unbiased_5ps`](#liu2026-original-seed-unbiased-5ps) | 8554054, 8554134 | 0.000–5.000 | 501 | Unbiased | Archived segment |
| [`weak_guided_4ps`](#liu2026-weak-guided-4ps) | 8554057, 8554111 | 0.000–4.000 | 401 | Biased | Archived segment |
| [`strong_guided_3ps`](#liu2026-strong-guided-3ps) | 8554102 | 0.000–3.000 | 301 | Biased | Archived segment |

<details>
<summary>Liu 2026 file paths for each case</summary>

#### liu2026-proton-r1

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/stageB_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/stageB1/proton_r1_stageB.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/proton_r1_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/stageB_merged-1.ener`

#### liu2026-proton-r1-full-ab

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/iface_orientation_weighted_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/stageA/proton_r1_stageA.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/proton_r1_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r1/iface_orientation_weighted_merged-1.ener`

#### liu2026-proton-r2

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/stageB_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/stageB1/proton_r2_stageB.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/proton_r2_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/stageB_merged-1.ener`

#### liu2026-proton-r2-full-ab

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/iface_orientation_weighted_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/stageA/proton_r2_stageA.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/proton_r2_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/proton_r2/iface_orientation_weighted_merged-1.ener`

#### liu2026-control-r1

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/stageB_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/stageB1/control_r1_stageB.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/control_r1_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/stageB_merged-1.ener`

#### liu2026-control-r1-full-ab

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/iface_orientation_weighted_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/stageA/control_r1_stageA.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/control_r1_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r1/iface_orientation_weighted_merged-1.ener`

#### liu2026-control-r2

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/stageB_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/stageB1/control_r2_stageB.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/control_r2_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/stageB_merged-1.ener`

#### liu2026-control-r2-full-ab

- Trajectory `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/iface_orientation_weighted_merged-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/stageA/control_r2_stageA.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/control_r2_start.xyz`
- Energy `data/liu2026/results/repl_liu2026/d15_proton_ab/control_r2/iface_orientation_weighted_merged-1.ener`

#### liu2026-frame-ic-1

- Trajectory `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic1/iface_ic_b1-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic1/base.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic1/iface_rc_seed.xyz`
- Energy `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic1/iface_ic_b1-1.ener`

#### liu2026-frame-ic-2

- Trajectory `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic2/iface_ic_b1-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic2/base.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic2/iface_rc_seed.xyz`
- Energy `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic2/iface_ic_b1-1.ener`

#### liu2026-frame-ic-3

- Trajectory `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic3/iface_ic_b1-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic3/base.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic3/iface_rc_seed.xyz`
- Energy `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic3/iface_ic_b1-1.ener`

#### liu2026-frame-ic-4

- Trajectory `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic4/iface_ic_b1-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic4/base.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic4/iface_rc_seed.xyz`
- Energy `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic4/iface_ic_b1-1.ener`

#### liu2026-frame-ic-5

- Trajectory `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic5/iface_ic_b1-pos-1.xyz`
- Input `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic5/base.inp`
- Starting coordinates `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic5/iface_rc_seed.xyz`
- Energy `data/liu2026/results/repl_liu2026/frame_ic_recovery/ic5/iface_ic_b1-1.ener`

#### liu2026-original-seed-unbiased-5ps

- Trajectory `data/liu2026/results/repl_liu2026/m4_5ps_final/iface_unbiased-pos-1.xyz`
- Input `data/liu2026/remote_dependencies/repl_liu2026/iface/unbiased3/iface_unbiased.inp`
- Starting coordinates `data/liu2026/remote_dependencies/repl_liu2026/iface/unbiased3/iface_rc_seed.xyz`
- Energy `data/liu2026/remote_dependencies/repl_liu2026/iface/unbiased3/iface_unbiased-1.ener`

#### liu2026-weak-guided-4ps

- Trajectory `data/liu2026/results/repl_liu2026/steered_ext_final/iface_steered_ext-pos-1.xyz`
- Input `data/liu2026/remote_dependencies/repl_liu2026/iface/steered_ext/iface_steered_ext.inp`
- Starting coordinates `data/liu2026/remote_dependencies/repl_liu2026/iface/steered_ext/iface_rc_seed.xyz`
- Energy `data/liu2026/remote_dependencies/repl_liu2026/iface/steered_ext/iface_steered_ext-1.ener`

#### liu2026-strong-guided-3ps

- Trajectory `data/liu2026/results/repl_liu2026/strong_cs_final/iface_strong_cs-pos-1.xyz`
- Input `data/liu2026/remote_dependencies/repl_liu2026/iface/strong_cs_3ps/iface_strong_cs.inp`
- Starting coordinates `data/liu2026/remote_dependencies/repl_liu2026/iface/strong_cs_3ps/iface_rc_seed.xyz`
- Energy `data/liu2026/results/repl_liu2026/strong_cs_final/iface_strong_cs-1.ener`

</details>
