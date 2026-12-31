# Reproduction guide · Version 2

All routines required for Version 2 are contained in this folder. Use this folder as the MATLAB working directory. The original implementation is maintained on the [Version 1 branch](https://github.com/chasemaneuver/orbitaltransfer/tree/main) and is not required for reproduction. No interactive maneuver choices or hand-transcribed orbital elements are needed.

## One run

```matlab
[cases,sweep,sweepDV,L] = run_comparison('results',960);
render_media(cases,sweep,sweepDV,'media')
```

The computation uses base MATLAB. The renderer needs a JVM and the MATLAB topography data. Videos also require a working MPEG-4 profile in VideoWriter. The reference platform was Windows with MATLAB R2024b Update 6. Use a fresh directory for each set of outputs. To regenerate only the plots or only the videos, supply a fifth argument of `'figures'` or `'videos'` to `render_media`. A previously exported MAT file can supply the three input arrays.

| Output | Contents |
|---|---|
| comparison.csv | Six designs and one local Case 4 alternative. Times in seconds, positions in km and velocities in km/s. NaN denotes an inapplicable constraint. |
| events.csv | Event time, position, velocities before and after the impulse, magnitude, osculating elements before the event and geocentric radius. Angles in radians. |
| sweep.csv | Historical range of 30000 to 100000 km in 100 km increments. Columns give the total cost, time and six impulse magnitudes. |
| results.mat | Complete double-precision arrays, pre- and post-impulse elements, grid diagnostics and verification results. |
| Media directory | The apocenter diagram, four Lambert plots, radius sensitivity figure and six MP4 files. The secondary local solution is recorded numerically only. |

## Physical conventions

At the common epoch the chaser state is `[-1911.9028 -7939.5588 -4061.291]` km and `[5.539 -0.3066 -2.98]` km/s. The assigned final state follows from `[a e i RAAN omega nu] = [12650 0.2211 1.461 1.618 1.93 1.939]`. This state also initializes the target in all Lambert cases. The inertial frame is geocentric equatorial. The two-body model uses μ = 398600 km³/s² and Earth radius 6378.14 km. All burns are instantaneous.

Each event time is absolute. For state transfers the arrival check compares the chaser against the prescribed state irrespective of target phase. For Lambert, flight time equals rendezvous epoch minus wait. A joint coast completes the remaining time to the first target return. The minimum radius field covers the flown transfer in the classical designs and the Lambert leg in the four pursuit designs. The initial and final orbits separately clear Earth.

- **Sequential.** Change the plane at the mutual node nearer apocenter, rotate apsides at the farther intersection, then transfer from pericenter to apocenter.
- **Bi-elliptic.** Circularize at initial apocenter. The circular coast uses the initial apsidal direction as an angular datum. Change the plane at the 50000 km apocenter before changing speed. Events 4 and 5 share one time and position. Their magnitudes are counted separately.
- **Lambert 1 and 2.** Depart immediately on the prograde branch. Flights last one final-orbit period and one initial-orbit period respectively.
- **Lambert 3.** Minimize cost over departure times for a meeting at the target's first return. The comparison at 270 degrees is held in `L.ref`.
- **Lambert 4.** Vary both epochs over the same horizon. `L.libero` contains the selected boundary solution and `L.interno` the local interior candidate. Entries 6 and 7 in the returned array keep these separate.

## Checks and boundaries

`classical_transfers.m` constructs the analytic events and propagates the initial Cartesian state without resetting it at the nodes. An independent vis-viva sweep must reproduce the selected bi-elliptic design. `optimize_lambert.m` solves the dimensionless x, λ time equation by bisection. The formulation follows [Izzo, Revisiting Lambert's Problem](https://arxiv.org/abs/1403.2705). A second solver uses universal variables and fzero on the selected zero-revolution arcs. The two versions agree to within the 1e-8 km/s assertion threshold.

The search covers short and long angles and both one-revolution roots, checking the actual flown radius. Two complete revolutions cannot fit the horizon for an Earth-clearing transfer that reaches the final orbit. Degenerate collinear endpoints are excluded. The code refines feasible boundaries and near-node neighborhoods. The additional interior candidate is classified separately from the free minimum. No global optimum is asserted.

`assemble_cases.m` verifies common start and finish, time accounting and impulse count. The Cartesian check uses ode113 with impulses fixed before integration. The final-state tolerances are 1e-5 km and 1e-8 km/s. The additional meeting tolerances are 1e-6 km and 1e-9 km/s. These are regression thresholds. Residuals from different platforms can vary near machine precision. The code checks costs against independently stored reference scalars after the numerical calculation.

For optional grid checks within the same horizon, run

```matlab
for n = [240 480 960]
    c = run_comparison('',n);
    disp([n c(5).J c(6).J c(7).J])
end
```

See [reference/comparison.csv](reference/comparison.csv) and [reference/events.csv](reference/events.csv). The bi-elliptic radius sweep is generated by the driver. Playback is scaled separately to each maneuver. The clock shown in each video is physical time, while the markers are screen overlays for visibility.
