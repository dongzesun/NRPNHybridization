# Eccentric binary phasing through 3PN

This note derives the equations behind `PhasingAccuracy(LocalReactionChart.matched_sh())` for two nonspinning compact bodies. Its observable is the orbital angle at a specified time, or at a specified passage through pericenter. Obtaining that angle requires the acceleration at every point of an eccentric orbit. Specifying only the energy and angular momentum lost per revolution leaves the motion inside each revolution undetermined.

The calculation evolves the separation in standard harmonic (SH) coordinates and the radiation emitted on its past trajectory. The leading reaction enters at 2.5PN. Retaining another three PN orders in the reaction brings the dissipative acceleration to absolute 5.5PN. The conservative dynamics run through 4PN. The same history supplies strain, news, and energy and angular momentum fluxes through relative 3PN at a fixed radiation cut. The accuracy statements refer to these PN expansions. Numerical phase differences for individual orbits are reported with their initial data and time convention.

## Contents

| Chapter | Question it answers |
| --- | --- |
| [1. Dynamics and orbital phase](dynamics-and-phase.md) | Which separation, clock and momentum are evolved? How do incoming data, the retarded state and a pericenter define a phase? |
| [2. Retarded radiation reaction](retarded-reaction.md) | How do the seven multipole pairs, ordinary tails, three nonlinear 5PN sectors, cubic tail and recoil enter the instantaneous equations? |
| [3. Matching to harmonic worldlines](harmonic-matching.md) | Which two-body field and variational data fix the six finite and six logarithmic contact coefficients? Why does the acceleration Hessian have its stated sign? |
| [4. Multipoles and radiation](multipoles-and-radiation.md) | How do the undifferentiated source moments give the canonical moments, radiative field, modes and fluxes at one cut? |
| [5. Mechanical work and the two radiated charges](balance.md) | Which balance statements are exact at fixed order, which depend on the choice of Schott charges, and how large are the residuals on actual orbits? |
| [Appendix. Coefficient atlas](coefficient-atlas.md) | What does each row multiply, how can I print an expression, and which calculations can I repeat independently of the integrator? |

## Conventions shared by the chapters

Write $m=m_1+m_2,\ \mu=m_1m_2/m,\ \nu=\mu/m,\ \Delta=(m_1-m_2)/m$. The relative SH state is $\mathbf x=\mathbf y_1-\mathbf y_2,\ \mathbf v=d\mathbf x/dt,\ r=|\mathbf x|,\ \mathbf n=\mathbf x/r$. Source time is $t$. $U=Gm/r$, $s=\mathbf n\cdot\mathbf v$ and $w=\mathbf v^2$ are the scalar arguments of the polynomials. The dynamics chapter also writes $V=w$. In the far-zone formulas $\tau$ is a **time delay** and $b$ is a **radiative time scale**. The matched worldlines use the same numerical length for both harmonic ultraviolet lengths and for the multipolar infrared length $r_0$. A retarded boundary condition and the initial recoil charges complete the orbital data.

| Quantity | Convention in this note |
| --- | --- |
| $g$, the grade | Explicit exponent in $c^{-g}$ after the stated leading factor is removed. For the acceleration, grade zero is Newtonian. For a moment it is the leading tensor of that rank. |
| $\mathbf y,\mathbf w$ in the retarded system | Auxiliary relative emitter position and velocity variable. A finite history supplies these as defined in Chapter 1. A physical incoming prescription matches the asymptotic SH state. The package's `state(t)` returns the physical $\mathbf x,\mathbf v$. |
| $I_L,J_L$, $M_L,S_L$, $U_L,V_L$ | Source, canonical and radiative mass/current tensors, respectively. $L=i_1\ldots i_\ell$ is a spatial multi-index. A superscript in parentheses counts ordinary time derivatives. |
| $H_{\ell m},N_{\ell m}$ | Modes of $R(h_+-i h_\times)$ and its graded retarded-time derivative. The orbital azimuth and the argument of $H_{22}$ are distinct observables. |
| Positive flux | Energy or angular momentum carried outwards. A time derivative of a stored near-field charge enters mechanical balance with the same sign as the outward flux. |

The order reduction differentiates local PN expressions with the lower-order equations of motion. The propagation integrals act on the actual preceding path. The evolution uses no post-adiabatic expansion, orbital averaging or small-eccentricity expansion. The remote incoming series expresses boundary data at large distance. Periodic, circular, self-force and weak-field comparisons appear where they test particular coefficients.

## An encounter in geometric units

With $G=m=c=1$, choose $m_1/m_2=3$, a Newtonian parabolic pericenter parameter of 32 and a connection to the incoming past at $t=-200000$. The axes below fix the positive sense of rotation and the complex phase of the native wave. The program follows the first encounter and samples the radiation on the cut with the numerical label of its first pericenter.

~~~python
from eccpn import Binary, LocalReactionChart, PhasingAccuracy, compute_radiation, evolve
from eccpn.incoming import ParabolicOrbit

binary = Binary(0.75, 0.25)
past = ParabolicOrbit(32.0, (1, 0, 0), (0, 1, 0),
                      cutoff=-200_000.0, asymptotic_order=4)
accuracy = PhasingAccuracy(LocalReactionChart.matched_sh())
orbit = evolve(binary, None, past, (past.cutoff, 120.0), accuracy)
phase = orbit.phasing([0.0, 120.0])
t_p = phase.periastron_time[0]
wave = compute_radiation(orbit, [t_p])
print(t_p, phase.periastron_radius[0], wave.h22[0], wave.news22[0])
~~~

| Quantity on this orbit or cut | Reference value |
| --- | ---: |
| $t_p/(Gm/c^3)$ | 3.0657573822 |
| $r_p/(Gm/c^2)$ | 28.9989501506 |
| $H_{22}/(Gm/c^2)$ | $-0.05096346+0.02367406\,i$ |
| $N_{22}/c$ | $0.00028961+0.00059498\,i$ |

The long capture in Chapter 1 returns twice more to pericenter. It illustrates why a phase difference at a common time and a phase difference at each trajectory's own third pericenter can have very different magnitudes. To reconstruct a single local coefficient or the complete contact before running an orbit, start with the [executable examples in the appendix](coefficient-atlas.md#obtaining-an-expression).
