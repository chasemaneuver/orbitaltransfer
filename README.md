# Transfers between non-coplanar geocentric orbits

**Version 2 · Individual revision by Michelle Vrapi**

This branch compares three strategies for moving a spacecraft between the same two assigned inertial states. The two objectives are the sum of the impulse magnitudes and elapsed time through arrival at the prescribed position **and** velocity.

The [original study](https://doi.org/10.5281/zenodo.22928190) was a joint project by Michelle Vrapi, Andrea Perego and Alessia Riva at Politecnico di Milano. This individual revision adds the common-epoch comparison and numerical checks. The [original code at 28913e5](https://github.com/chasemaneuver/orbitaltransfer/tree/28913e5601f816a1c7333932a4a469f570745a68) and the [original supplementary videos](https://doi.org/10.5281/zenodo.22927742) remain available separately.

## Reproduce the comparison

Use MATLAB from the repository root. The reference run used R2024b Update 6.

```matlab
cd v2
[cases,sweep,sweepDV] = run_comparison('results');
```

Choose a new output directory for each run, or omit the argument for an in-memory run. See the [reproduction guide](v2/README.md) for all outputs, independent propagation checks, grid sizes and video requirements. The [reference summary](v2/reference/comparison.csv) and [event states](v2/reference/events.csv) are included for comparison.

## Results

| Design | Total Δv (km/s) | Rendezvous (s) | Arrival at assigned state (s) |
|---|---:|---:|---:|
| Sequential | 8.491167 | — | 22814.262 |
| Bi-elliptic, 50000 km | 6.793477 | — | 61455.378 |
| Lambert 1 · fixed return | 16.985868 | 14159.470 | 14159.470 |
| Lambert 2 · one initial period in flight | 18.686313 | 7589.973 | 14159.470 |
| Lambert 3 · optimized departure, fixed meeting point | 7.487825 | 14159.470 | 14159.470 |
| Lambert 4 · free meeting point | 7.201546 | 8839.302 | 14159.470 |

The sequential and bi-elliptic designs impose no moving-target constraint. In the Lambert cases the same target starts at 1.939 rad. Rendezvous is the epoch of position and velocity matching after the second impulse. The vehicles can then coast together to the assigned state. The search ends at the target's first return.

The bi-elliptic design has the lowest cost of these six reference rows. Case 2 meets the target earliest. Case 4 has the lowest Lambert cost found and departs immediately. Its additional interior candidate waits 480.708 s, meets at 8731.108 s and costs 7.232816 km/s. The reported minima are numerical results within the specified domain.

## Source layout

- [v2](v2/) contains the standalone comparison, validation routines, media renderer and reference CSV files.
- [general_transfer](general_transfer/) and [chase_maneuver](chase_maneuver/) preserve the original scripts for provenance. Their interactive inputs, phasing and time accounting differ from V2. Use the V2 entry point above to reproduce the revised results.

## Attribution and license

The [MIT license](LICENSE) applies to the source code. The original paper and animations have their own licensing information on Zenodo. The V1 DOIs above identify the historical deposits. This academic project is independent of official Politecnico di Milano publications.
