# Lambert-Based Chase Maneuver

This folder contains the original MATLAB implementation of the third transfer strategy. It propagates the target over a specified flight time and solves Lambert's problem between the departure position and the predicted meeting point. The first impulse places the spacecraft on the transfer orbit. The second matches the target's velocity.

## Main scripts

- [`main.m`](main.m) uses the orbital elements specified in the script and prompts for the transfer direction and flight time. It covers the first two original cases.
- [`main2.m`](main2.m) uses [`calcolo_parametri.m`](calcolo_parametri.m) and sets the chaser and target true anomalies at departure to 270° and 4.036393 rad, respectively, for original Case 3.
- [`user_inputs.m`](user_inputs.m) is an optional function for interactive entry of orbital elements. Neither main script calls it in the supplied configuration.
- [`strategia_chase.m`](strategia_chase.m) runs the three original cases in sequence and lists the inputs for each. Its timing calculations use hard-coded orbital elements and can count the Lambert flight time twice. In cases 2.2 and 2.3, the angle conversions also conflict with the radian inputs expected by `TOF.m`.

## Supporting files

- **Lambert solver** · [`Lambert.m`](Lambert.m).
- **Kepler propagation and timing** · [`kepler_equation.m`](kepler_equation.m) and [`TOF.m`](TOF.m).
- **Orbital parameters and coordinate conversions** · [`calcolo_parametri.m`](calcolo_parametri.m), [`car2par.m`](car2par.m), [`par2car.m`](par2car.m), [`oe_from_sv.m`](oe_from_sv.m) and [`sv_from_oe.m`](sv_from_oe.m).

## Usage

**Original scripts.** Save your workspace before running the scripts. Set `chase_maneuver` as the current MATLAB folder and keep `general_transfer` off the path to avoid conflicts between functions with the same names. Run `main` or `main2`, select `1` for prograde or `2` for retrograde, then enter a positive flight time in seconds.

For example, the first original case uses `main`, direction `1` and a flight time of `14159.470384` s. Both scripts convert angular elements from degrees to radians, use km and km/s internally and print Δv in m/s. The `period (min)` column contains seconds. The flight time covers only the Lambert arc.

**Version 2.** To reproduce the [revised paper](https://doi.org/10.5281/zenodo.25831446), set [`v2`](../v2/README.md) as the current folder and run [`run_comparison()`](../v2/run_comparison.m). The [revised solver](../v2/optimize_lambert.m) starts the target at 1.939 rad at the common initial epoch. Case 3 optimizes departure for a meeting at the assigned point on the target's first return. Case 4 allows an earlier meeting and a joint coast to the same final state.

In the [reference results](../v2/reference/comparison.csv), `meeting_s` includes the initial wait and the Lambert flight. Adding `final_coast_s` gives `finish_s`, the total time to the assigned state. See the [project README](../README.md) for the comparison and the [supplementary animations](https://doi.org/10.5281/zenodo.25831731) for the four Version 2 cases.
