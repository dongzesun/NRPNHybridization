# Orbits, radiation and numerical checks in eccPN

[Two orbits through three close passages](capture-phases.ipynb) follows a binary with mass ratio 3:1 that approaches on a parabolic orbit, radiates energy and returns twice. Both integrations start with the same incoming binary. One includes radiation reaction through 5.5PN and the other through 4.5PN. The orbital-plane figure shows where the binaries are at the instant of the third burst. This explains why the change in burst arrival time and the change in the direction of closest approach give such different phase measurements.

[Secular evolution and quasi-circular phasing](secular-qc-diagnostics.ipynb) addresses the complementary weak-field question. A periodic reference orbit isolates a single post-Newtonian (PN) coefficient. Directly evolving a binary for two cycles gives a phase difference in radians. The first figure identifies the orbits used in the finite-time comparison.

## Which system does each notebook study?

| Physical question | Orbit or field used to answer it |
| --- | --- |
| [How much energy and angular momentum leave the orbit during a passage?](pointwise-balance.ipynb) | Four integrated trajectories, including two parabolic encounters of different strengths. Around each pericenter, compare mechanical losses and near-field terms with the radiation carried away. |
| [Can harmonic and effective-one-body forces be compared component by component?](force-and-coordinate-matching.ipynb) | Incoming and outgoing encounter geometries, four finite states with radial motion and a fifth at a radial turning point. The coordinate and force transformations determine which components to compare. |
| [Does recoil change the direction of successive pericenters?](recoil-over-many-orbits.ipynb) | A bound 3:1 binary with initial eccentricity 0.55. Follow 23 closest approaches with and without one recoil coupling and repeat the pair at finer numerical resolution. |
| [Why can two calculations agree on the flux but disagree on the chirp?](secular-flux-conventions.ipynb) | Bound orbits at fixed mean frequency. The flux and frequency-drift tests show where the choice of eccentricity enters. |
| [Can turning points and frequencies identify the same eccentric orbit?](eccentricity-and-test-mass.ipynb) | Two comparable-mass families and the Schwarzschild test-mass limit. Compare radial elements, then the radiated fluxes at fixed Darwin eccentricity. |
| [Which circular waveform modes agree with the reference?](circular-wave-modes.ipynb) | Nonspinning circular binaries with equal or unequal masses. Compare the complex strain mode by mode as the orbital frequency decreases. |
| [How closely does the measured strain derivative follow the news?](strain-and-news.ipynb) | Seven samples of the complex strain around the third pericenter of the 3:1 capture. Compare their time derivative with the news at the central sample. |
| [How accurately can we reconstruct displacement memory?](displacement-memory.ipynb) | An eccentric binary evolving along a sequence of Peters ellipses, a circular limit and a finite-eccentricity 3PN comparison. Two nonoscillatory modes retain a measurable discrepancy. |
| [Can the angular grid create a mode that is absent from the source?](observer-frame-projection.ipynb) | A prescribed radiation pattern on the observer’s sky. Its known angular dependence isolates the effects of sampling and a change of frame. |
| [What does the waveform retain from before the initial time?](prescribed-past.ipynb) | One animation follows a parabolic capture and three bound histories through their common position and velocity. Compare their subsequent pericenter times, orbital phases and quadrupole strain modes. |
| [Does restarting preserve the retarded force?](history-replay-and-restart.ipynb) | The three-passage capture supplies a stored trajectory for a direct sum over its history. Two further incoming orbits compare disk restart, in-memory restart and uninterrupted integration. |

Each notebook opens with the physical system, figures and tables. The calculation cells and embedded measurements follow the results. **Run All** in a Python Jupyter kernel with NumPy, pandas and Matplotlib to update them. Each notebook identifies its archived inputs. Coordinate definitions and source equations are in the [expression chapters](../expressions/README.md).

The capture uses the matched standard harmonic force through absolute 5.5PN, corresponding to relative 3PN orbital phasing. The 23-pericenter recoil study uses the earlier model with radiation reaction through 4.5PN and three local 5PN terms. The periodic and orbit-averaged references apply to the individual diagnostics that specify them. The direct phasing solver follows the orbit in source time without orbital averaging or a post-adiabatic expansion.
