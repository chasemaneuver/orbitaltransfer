# Optimization of Transfers Between Non-Coplanar Geocentric Orbits Using Bi-Elliptic Bitangent Maneuvers and Lambert's Problem

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg?style=flat-square)](LICENSE)
[![Paper DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25831446.svg)](https://doi.org/10.5281/zenodo.25831446)
[![Supplementary Videos DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25831731.svg)](https://doi.org/10.5281/zenodo.25831731)
[![Zenodo views](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fzenodo.org%2Fapi%2Frecords%2F25831731&query=%24.stats.unique_views&label=Zenodo%20views&color=blue)](https://zenodo.org/records/25831731)
[![Zenodo downloads](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fzenodo.org%2Fapi%2Frecords%2F25831731&query=%24.stats.unique_downloads&label=Zenodo%20downloads&color=green)](https://zenodo.org/records/25831731)

This repository contains the MATLAB code developed for the academic project *Optimization of Transfers Between Non-Coplanar Geocentric Orbits Using Bi-Elliptic Bitangent Maneuvers and Lambert's Problem*, carried out at Politecnico di Milano.

**[Version 2](https://github.com/chasemaneuver/orbitaltransfer/tree/v2/common-final-state)** is an individual revision by Michelle Vrapi. The [revised paper](https://doi.org/10.5281/zenodo.25831446) compares all three strategies using the same initial and final spacecraft states. The [six supplementary animations](https://doi.org/10.5281/zenodo.25831731) show the trajectories calculated for this revision.

### Project scope

The spacecraft starts on one geocentric elliptical orbit and must reach a prescribed position and velocity on another, non-coplanar orbit. The comparison measures the total velocity increment (Δv) and the elapsed time from the common initial epoch to arrival at that state.

The study examines three transfer strategies.

1. **Sequential transfer.** Change the orbital plane, rotate the line of apsides and perform a bitangent transfer.
2. **Bi-elliptic bitangent transfer.** Change the plane at the transfer apocenter, where the spacecraft moves more slowly. The reference design uses a geocentric apocenter radius of 50,000 km.
3. **Lambert transfers.** Use two impulses to rendezvous with a moving target. Four cases differ in the choice of departure time, flight time and meeting point.

The MATLAB routines convert between Cartesian states and orbital elements, propagate the trajectories, compute the impulses and generate the figures and animations. Independent numerical checks verify the velocity changes, the rendezvous conditions and the final state.

## Numerical model

- Earth-centered Keplerian two-body motion with instantaneous impulses
- Gravitational parameter of 398,600 km³/s² and Earth radius of 6,378.14 km
- Atmospheric drag, Earth oblateness, third-body effects and other perturbations neglected
- Common initial target true anomaly of 1.939 rad in all four Lambert cases
- Lambert search limited to the target's first return to the prescribed final state

The sequential and bi-elliptic strategies require arrival at the assigned state. Only the Lambert cases also require a rendezvous. At the second impulse, the spacecraft matches the target's position and velocity. If they meet before the assigned point, they coast together for the remaining time.

### Main results

Both time columns measure elapsed seconds from the same initial epoch. A dash indicates that the strategy has no rendezvous constraint.

| Transfer strategy | Total Δv (km/s) | Rendezvous (s) | Arrival at assigned state (s) |
|---|---:|---:|---:|
| Sequential transfer | 8.491167 | — | 22,814.262 |
| Bi-elliptic transfer | **6.793477** | — | 61,455.378 |
| Lambert Case 1 · One target period in flight | 16.985868 | 14,159.470 | 14,159.470 |
| Lambert Case 2 · One initial-orbit period in flight | 18.686313 | **7,589.973** | 14,159.470 |
| Lambert Case 3 · Optimized departure, fixed meeting point | 7.487825 | 14,159.470 | 14,159.470 |
| Lambert Case 4 · Free meeting point | **7.201546** | 8,839.302 | 14,159.470 |

The bi-elliptic transfer uses the least Δv of the six designs and takes the longest. Lambert Case 4 reaches the same final state 47,295.908 s earlier at an additional cost of 0.408070 km/s. Case 2 meets the target earliest. All four Lambert cases reach the assigned state at the same time.

Case 3 waits 3,038.610 s before departure and meets the target at its first return. Case 4 departs immediately and saves 0.286279 km/s relative to Case 3. The [reference results](https://github.com/chasemaneuver/orbitaltransfer/blob/5d7ccfe2bfe7ed4e18aee6cea632b7ad093a372f/v2/reference/comparison.csv) also retain a local Case 4 solution with a 480.708 s wait, rendezvous at 8,731.108 s and a cost of 7.232816 km/s. These are numerical results within the stated search interval. The search does not establish a global minimum.

## Repository structure

The layout below is for [the Version 2 branch](https://github.com/chasemaneuver/orbitaltransfer/tree/v2/common-final-state). The `main` branch retains the two original MATLAB folders.

```text
.
|-- v2/
|   |-- run_comparison.m       Reproduce the comparison and run the checks
|   |-- classical_transfers.m  Sequential and bi-elliptic strategies
|   |-- optimize_lambert.m     Four Lambert cases and the local alternative
|   |-- assemble_cases.m       Common timeline and impulse accounting
|   |-- render_media.m         Figures and MP4 animations
|   `-- reference/             Summary and event data
|-- general_transfer/          Original first and second strategies
`-- chase_maneuver/            Original Lambert implementation
```

- [`v2`](https://github.com/chasemaneuver/orbitaltransfer/blob/5d7ccfe2bfe7ed4e18aee6cea632b7ad093a372f/v2/README.md) contains the reproduction guide, numerical checks and output definitions for Version 2.
- [`general_transfer`](general_transfer/) contains the original orbital conversions, transfer calculations and plotting tools.
- [`chase_maneuver`](chase_maneuver/) contains the original Lambert solver, Kepler propagation and chase scripts. The original cases use different timing and phasing assumptions.

### Usage

To reproduce the revised results, clone the Version 2 branch. If you already have a clone on `main`, use `git fetch origin` followed by `git switch v2/common-final-state`.

```sh
git clone --branch v2/common-final-state https://github.com/chasemaneuver/orbitaltransfer.git
```

Start MATLAB in the repository root and run the following commands to reproduce the comparison and generate the figures and videos.

```matlab
cd v2
[cases,sweep,sweepDV,L] = run_comparison('results',960);
render_media(cases,sweep,sweepDV,'media')
```

Choose new output directories for each run. Omit the last command to run only the numerical analysis. From `v2`, use `run_comparison()` to compute the results in memory. Keep the original folders off the MATLAB path when running Version 2.

Compare the generated files with the [reference summary](https://github.com/chasemaneuver/orbitaltransfer/blob/5d7ccfe2bfe7ed4e18aee6cea632b7ad093a372f/v2/reference/comparison.csv) and [event states](https://github.com/chasemaneuver/orbitaltransfer/blob/5d7ccfe2bfe7ed4e18aee6cea632b7ad093a372f/v2/reference/events.csv). Distances are in kilometers, velocities in kilometers per second, times in seconds and angles in radians unless otherwise stated.

## Software requirements

- Base MATLAB for the numerical comparison. The reference run used MATLAB R2024b Update 6 on Windows.
- A Java Virtual Machine and MATLAB topography data for the graphics. Video export also requires the MPEG-4 profile in `VideoWriter`.

## Citation

If you use the Version 2 code or results, please cite the [revised paper](https://doi.org/10.5281/zenodo.25831446).

> M. Vrapi, *Optimization of transfers between non-coplanar geocentric orbits*, v2.0, Zenodo, 2026. [10.5281/zenodo.25831446](https://doi.org/10.5281/zenodo.25831446)

The [original paper](https://doi.org/10.5281/zenodo.22928190) by M. Vrapi, A. Perego and A. Riva and the [original code](https://github.com/chasemaneuver/orbitaltransfer/tree/28913e5601f816a1c7333932a4a469f570745a68) document the first version of the project.

### Supplementary animations

The [Version 2 video archive](https://doi.org/10.5281/zenodo.25831731) contains `sequential.mp4`, `bielliptic.mp4` and `lambert-1.mp4` through `lambert-4.mp4`. Playback is scaled separately for each transfer. Use the on-screen clock or the times in the table to compare physical durations.

> M. Vrapi, *Simulation Videos of Transfers Between Non-Coplanar Orbits Using Bi-Elliptic Bitangent Maneuvers and Lambert's Problem*, v2.0, Zenodo, 2026. [10.5281/zenodo.25831731](https://doi.org/10.5281/zenodo.25831731)

The [original supplementary animations](https://doi.org/10.5281/zenodo.22927742) accompany the first version of the paper.

## [License](LICENSE)

The source code is distributed under the [MIT License](LICENSE). The [paper](https://doi.org/10.5281/zenodo.25831446) and [supplementary animations](https://doi.org/10.5281/zenodo.25831731) have separate licensing terms on Zenodo.

## Authors

**Version 2** · Individual revision, numerical validation, code and animations by Michelle Vrapi ([ORCID](https://orcid.org/0009-0007-3304-8042)).

**Original project**

- Michelle Vrapi
- Andrea Perego
- Alessia Riva

Politecnico di Milano, Department of Aerospace Science and Technology (DAER).

## Project context

This academic aerospace engineering project is independent of official Politecnico di Milano publications. The code is shared for documentation, reproducibility and portfolio purposes.
