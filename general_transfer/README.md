# General Transfers

This folder contains the original MATLAB scripts for the first two transfer strategies. Both move the spacecraft between assigned states on non-coplanar geocentric orbits. The sequential strategy changes the orbital plane and rotates the line of apsides before a bitangent transfer. The bi-elliptic strategy changes the plane at the intermediate apocenter.

## Main scripts

- [`strategia_base.m`](strategia_base.m) computes the sequential transfer, including the final coast to the assigned point.
- [`strategia_biellittica_bitangente.m`](strategia_biellittica_bitangente.m) circularizes at the initial pericenter and uses a transfer apocenter radius of 25,000 km.
- [`strategia_biellittica_bitangente_ottimizzata.m`](strategia_biellittica_bitangente_ottimizzata.m) varies that radius from 20,000 to 30,000 km in 100 km steps and plots the changes in Δv and elapsed time.

## Supporting files

- **Transfer maneuvers** · [`changeOrbitalPlane.m`](changeOrbitalPlane.m), [`changePericenterArg.m`](changePericenterArg.m), [`bitangentTransfer.m`](bitangentTransfer.m) and [`bielliptic_bitangentTransfer.m`](bielliptic_bitangentTransfer.m).
- **Orbital parameters and conversions** · [`calcolo_parametri.m`](calcolo_parametri.m), [`car2par.m`](car2par.m) and [`par2car.m`](par2car.m).
- **Time of flight** · [`TOF.m`](TOF.m) and [`TOF_diretto.m`](TOF_diretto.m).
- **Numerical solvers** · [`bisez.m`](bisez.m), [`biseznewton.m`](biseznewton.m) and [`newton.m`](newton.m).
- **Orbit comparison and visualization** · [`confronto_orbite.m`](confronto_orbite.m), [`confronto_orbite_cambiopiano.m`](confronto_orbite_cambiopiano.m), [`plotOrbit.m`](plotOrbit.m), [`plot_manovre_indicazioni.m`](plot_manovre_indicazioni.m), [`earth_sphere.m`](earth_sphere.m) and [`hitcallback.m`](hitcallback.m).

## Usage

**Original scripts.** Save any work in progress. All three scripts clear the MATLAB workspace and close open figures. Set `general_transfer` as the current folder and run one of the main scripts above. Keep `chase_maneuver` off the MATLAB path because the two folders contain functions with the same names.

When the transfer dialog opens, select only **Pericentro - Apocentro** for the supplied configurations. Each script defines its own initial and final states. Distances are in kilometers, velocities in kilometers per second, angles in radians and times in seconds. Inspect `DeltaV_totale` and `Deltat_totale` in the workspace for the total cost and elapsed time.

**Version 2.** To reproduce the [revised paper](https://doi.org/10.5281/zenodo.25831446), set [`v2`](../v2/README.md) as the current folder and run [`run_comparison()`](../v2/run_comparison.m). The [revised implementation](../v2/classical_transfers.m) circularizes at the initial **apocenter**, uses a 50,000 km reference radius and sweeps 30,000 to 100,000 km in 100 km steps. The first two rows of the [reference results](../v2/reference/comparison.csv) give the cost and time to the assigned final state. Neither strategy requires a moving-target rendezvous.

See the [project README](../README.md) for the full comparison and the [supplementary animations](https://doi.org/10.5281/zenodo.25831731) for the Version 2 trajectories.
