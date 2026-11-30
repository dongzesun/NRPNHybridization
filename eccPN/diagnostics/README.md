# eccPN diagnostic notebooks

Open [Three pericenters in a capture](capture-phases.ipynb) to see why comparing two orbits at the same pericenter and at the same source time can give very different phase shifts. For a coefficient-by-coefficient check of relative 3PN phasing, start with [Eccentric secular and quasi-circular phasing](secular-qc-diagnostics.ipynb).

Each notebook has saved figures and tables. **Run All** in a Python Jupyter kernel with NumPy, pandas and Matplotlib to reproduce the analysis. The measurements are embedded, including complex strain samples where the comparison needs them. Raw orbit integrations are identified by the source-record fingerprints at the end of each notebook. The [expression chapters](../expressions/README.md) define the quantities used in the comparisons.

## Orbital dynamics

| Notebook | What the comparison measures |
| --- | --- |
| [Three pericenters in a capture](capture-phases.ipynb) | Six individual sector switches and a 4.5PN baseline on the same incoming orbit. Compare the return time, the orientation at return and the native burst phase, with numerical and past-history controls. |
| [Eccentric secular and quasi-circular phasing](secular-qc-diagnostics.ipynb) | Six eccentric orbits and four circular cases test the PN coefficients. Finite-history integrations give a separate two-cycle phase residual in microradians. |
| [Pointwise energy and angular-momentum balance](pointwise-balance.ipynb) | Reconstruct work, Schott derivative and outgoing flux at 36 events. Compare with finite-window energy and axial angular-momentum residuals on the same four histories. |
| [The force in two coordinate systems](force-and-coordinate-matching.ipynb) | Check the harmonic 2PM force against a boosted reference, then check the instantaneous EOB radial and azimuthal components in a common gauge, including a turning point. |
| [Recoil over 23 pericenters](recoil-over-many-orbits.ipynb) | Compare paired omission runs on two meshes. The timing change from omitting one recoil coupling is smaller than the mesh change of either trajectory alone. |

## Orbital elements and flux

| Notebook | What the comparison measures |
| --- | --- |
| [Secular flux and eccentricity conventions](secular-flux-conventions.ipynb) | Recompute the corrected maximum flux discrepancy on 486 cases. See how using ADM versus modified-harmonic eccentricity changes the chirp at fixed frequency. |
| [Eccentricity and the test-mass limit](eccentricity-and-test-mass.ipynb) | Compare the 3PN radial-element inversion with an invariant construction, then recover perturbative Schwarzschild energy and angular-momentum flux coefficients at fixed Darwin eccentricity. |

## Radiation and the observer

| Notebook | What the comparison measures |
| --- | --- |
| [Complex circular waveform modes](circular-wave-modes.ipynb) | Compare 82 mode labels at eight frequencies and three mass labelings. Resolve real and imaginary residuals, including weak modes. |
| [The derivative of strain and the native news](strain-and-news.ipynb) | Differentiate seven complex strain samples at a capture pericenter. Compare the measured residual with higher-order contributions and with the change under panel refinement. |
| [Displacement memory](displacement-memory.ipynb) | Leading eccentric and circular controls, followed by the unresolved finite-eccentricity 3PN DC discrepancy in the (2,0) and (4,0) modes. |
| [Observer-frame projection](observer-frame-projection.ipynb) | Reproduce an angular alias from two explicit spin-weighted harmonics. Compare the grids needed for an identity projection, a boost and a direction-dependent time shift. |

## Causal histories and numerical evolution

| Notebook | What the comparison measures |
| --- | --- |
| [Changing the prescribed past](prescribed-past.ipynb) | Change the prehistory while holding the whole forward orbit fixed, then let the orbit respond. Compare strain and news sensitivity with numerical refinement. |
| [History replay and checkpoint restart](history-replay-and-restart.ipynb) | Compare the history tree with direct panel summation on a capture, disk and memory restarts, and an older checkpoint read through two frozen implementations. |

The capture, matched-force, pointwise balance and strain–news results use the final matched standard-harmonic phasing implementation. The many-orbit recoil calculation used the earlier 4.5PN-plus-three-sector model. The circular-mode, analytic memory, prescribed-past and secular flux comparisons tested their respective waveform and reference implementations. Periodic and orbit-averaged calculations in these notebooks use explicitly matched reference orbits. The direct phasing solver advances the physical trajectory in source time without orbital averaging or a post-adiabatic expansion.
