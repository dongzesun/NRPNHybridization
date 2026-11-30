# Dynamics and orbital phase in standard harmonic coordinates

For two nonspinning bodies the orbital observables are functions of the relative standard harmonic (SH) position $\mathbf x=\mathbf x_1-\mathbf x_2$ and its derivative $\mathbf v=d\mathbf x/dt$ in a single source time $t$. A retarded gravitational field also depends on the orbit before $t$. Two binaries that share an instantaneous separation and velocity can consequently have different accelerations. The direct phasing problem solved by `evolve` specifies both a particle state and a past. With `PhasingAccuracy(LocalReactionChart.matched_sh())`, the conservative input is complete through 4PN and the dissipative input through absolute 5.5PN. The latter corresponds to relative 3PN with respect to the leading 2.5PN radiation reaction. The integration resolves the orbital motion itself, including pericenter passages. [Public evolution interface](../src/eccpn/dynamics.py) · [Chart and order selection](../src/eccpn/local_reaction_chart.py)

## The local relative acceleration

Write $m=m_1+m_2$, $X_A=m_A/m$, $\nu=X_1X_2$, $\mu=m\nu$, $\Delta=X_1-X_2$, $r=|\mathbf x|$, $\mathbf n=\mathbf x/r$, $s=\mathbf n\cdot\mathbf v$, $V=\mathbf v^2$ and $U=Gm/r$. These definitions keep $s$ signed on the incoming and outgoing parts of an encounter. We call an explicit factor $c^{-g}$ grade $g$ and use $g/2$ for its absolute PN order in the acceleration. A subscript in square brackets labels a contribution **including** its power of $c^{-1}$.

The local conservative force per unit reduced mass has the form

$$
 \mathbf a_{\rm cons,loc} =
 -\frac{U}{r}\left[\left(1+\sum_{k=1}^{4}\frac{A_k}{c^{2k}}\right)\mathbf n
                 +\sum_{k=1}^{4}\frac{B_k}{c^{2k}}\,\mathbf v\right].
$$

For example, $A_1=(1+3\nu)V-\tfrac32\nu s^2-(4+2\nu)U$ and $B_1=(-4+2\nu)s$. Inserting $s=0$ gives the 1PN circular relation $\Omega^2=(Gm/r^3)[1+(-3+\nu)U/c^2]+O(c^{-4})$ after eliminating $V=r^2\Omega^2$. At 3PN and 4PN the SH polynomials contain coordinate logarithms. The local-force routine evaluates the full $A_k,B_k$, including the five 4PN radial and four velocity blocks. In the machine-readable table the columns `u`, `s`, `w` are powers of $U$, $s$, $V$ respectively. The entries `a4_0` to `a4_4` and `b4_0` to `b4_3` sum to $A_4$ and $B_4$. The 4PN tail includes a further instantaneous term paired with its kernel, given below. [Bernard, Blanchet, Faye & Marchand, Secs. II and VI](https://arxiv.org/abs/1711.00283v2) · [Conservative and lower reaction coefficient table](tables/orbit.tsv) · [Explicit coefficient polynomials](../src/eccpn/generated/sh_local.py) · [Local assembly](../src/eccpn/local_force.py)

The leading harmonic radiation reaction is

$$
 \mathbf a_{[5]}=\frac{8\nu U^2}{5rc^5}
 \left[s\left(3V+\frac{17}{3}U\right)\mathbf n-(V+3U)\mathbf v\right].
$$

At a circular Newtonian event this force is opposite to $\mathbf v$. In a general orbit it has both radial and tangential projections. The 3.5PN and 4.5PN matter accelerations can be specified compactly by homogeneous polynomials in $U$, $S=s^2$ and $V$,

$$
 \mathbf a^{\rm mat}_{[g]}=\frac{\nu U^2}{rc^g}
 \sum_{i+j+k=d} U^i S^j V^k
       \big[p^{(g)}_{ijk}\,s\mathbf n+q^{(g)}_{ijk}\,\mathbf v\big],
 \qquad (g,d)=(7,2),(9,3).
$$

The factors of $s$ implement the time-reversal parity of the local reaction. Both vectors remain regular at $s=0$. The 4.5PN center-of-mass term must also be included. The two tables give the coefficients before adding that term. [Blanchet, Faye, Seraille & Trestini, Eqs. (6.6)–(6.12)](https://arxiv.org/abs/2601.06743v3) · [Implementation of the matter polynomials](../src/eccpn/generated/sh_local.py)

| Monomial | $p^{(7)}$ | $q^{(7)}$ |
|---|---:|---:|
| $U^2$ | $-92(14\nu+43)/35$ | $4(546\nu+1325)/105$ |
| $US$ | $-2(188\nu+147)/5$ | $2(424\nu+205)/15$ |
| $UV$ | $4(1267\nu-519)/105$ | $-4(777\nu+205)/105$ |
| $S^2$ | $-112$ | $120$ |
| $SV$ | $6(2\nu+19)$ | $-6(2\nu+113)/5$ |
| $V^2$ | $-6(2\nu+61/35)$ | $2(42\nu+313)/35$ |

| Monomial | $p^{(9)}$ | $q^{(9)}$ |
|---|---:|---:|
| $U^3$ | $2(-16344\nu^2+278694\nu+168461)/945$ | $2(11016\nu^2-390096\nu-249643)/2835$ |
| $U^2S$ | $(-270684\nu^2+290668\nu-83177)/945$ | $(69060\nu^2-97228\nu+85991)/315$ |
| $U^2V$ | $(13908\nu^2-58468\nu-129769)/315$ | $(-16164\nu^2+66632\nu+47459)/315$ |
| $US^2$ | $(-37296\nu^2+111636\nu+261883)/105$ | $(17880\nu^2-31938\nu-86323)/105$ |
| $USV$ | $(96168\nu^2-285858\nu-774655)/210$ | $(-39424\nu^2+43062\nu+224351)/210$ |
| $UV^2$ | $(-26590\nu^2+92674\nu+214605)/210$ | $(10614\nu^2-7546\nu-32241)/210$ |
| $S^3$ | $-36(14\nu+5)$ | $70(6\nu+5)$ |
| $S^2V$ | $7(3\nu^2+158\nu+47/2)$ | $-(3\nu^2+984\nu+1007/2)$ |
| $SV^2$ | $2(-33\nu^2-2181\nu/7+44/7)$ | $6(63\nu^2+3625\nu+963)/35$ |
| $V^3$ | $45\nu^2+1248\nu/35-1643/210$ | $-(4914\nu^2+37548\nu+4873)/630$ |

### Center of mass, recoil and coordinate changes

The outward linear momentum and boost fluxes enter two distinct balances. Denote the accumulated radiated momenta by $\boldsymbol\Pi_{[7]},\boldsymbol\Pi_{[9]}$ and the accumulated center displacement charge by $\boldsymbol\Gamma$. In the boost convention of the code they obey

$$
 \dot{\boldsymbol\Pi}_{[j]}=\boldsymbol{\mathcal F}_{P,[j]},\qquad
 \dot{\boldsymbol\Gamma}
 =\boldsymbol\Pi_{[7]}+\boldsymbol\Pi_{[9]}
  +\boldsymbol{\mathcal F}_{G,[7]}+\boldsymbol{\mathcal F}_{G,[9]},
 \qquad j=7,9.
$$

Define $\mathbf Q_j=\boldsymbol\Pi_{[j]}+\boldsymbol{\mathcal F}_{G,[j]}$. The relative acceleration at absolute 4.5PN contains

$$
 \mathbf a^{\rm CM}_{[9]}=
 \frac{G\Delta}{r^2c^2}\left[2(\mathbf v\cdot\mathbf Q_7)\mathbf n
                                 +(\mathbf n\cdot\mathbf Q_7)\mathbf v\right].
$$

The next momentum contributes to the same linear operator at grade 11. There is also a $c^{-4}$ response to the leading momentum. In the matched force the local flux and varying-center terms are already in the grade-11 polynomial. Its two additional history arguments are the independent $\boldsymbol\Pi_{[7]},\boldsymbol\Pi_{[9]}$. This accounting matters on a slowly precessing eccentric orbit, where an integrated vector flux can have a large coefficient. Exchange of the labels reverses $\Delta$ and the odd fluxes. Equal masses have zero generated recoil for symmetric incoming data. [Blanchet et al., Sec. VI](https://arxiv.org/abs/2601.06743v3) · [Bini et al., Eqs. (2.10), (5.17), (5.32)](https://arxiv.org/abs/2611.12093) · [Flux and recoil operators](../src/eccpn/recoil.py)

For the two body worldlines write $\mathbf x_1=X_2\mathbf x+\mathbf d$ and $\mathbf x_2=-X_1\mathbf x+\mathbf d$. The conservative local shift starts at $\mathbf d_{[2]}=\nu\Delta(V-U)\mathbf x/(2c^2)$. The leading inherited translation is $-\boldsymbol\Gamma_{[7]}/m$. At the next grade its contribution is

$$
 \mathbf d^{\rm hist}_{[9]}=-\frac{\boldsymbol\Gamma_{[9]}}m
 +\frac{\nu}{mc^2}\left[\left(\frac V2-U\right)\boldsymbol\Gamma_{[7]}
                +(\mathbf v\cdot\mathbf Q_7)\mathbf x\right].
$$

Here $\dot{\boldsymbol\Gamma}_{[j]}=\mathbf Q_j$. Differentiating these expressions gives the common velocity. The procedure retains the acceleration and $\dot{\mathbf Q}_7$ when the derivative acts on $(\mathbf v\cdot\mathbf Q_7)\mathbf x$. A common translation cancels in the relative position and enters individual body multipoles. [Bernard et al., Appendix B](https://arxiv.org/abs/1711.00283v2) · [Worldline and boost formulas](../src/eccpn/worldlines.py)

The ADM **mass** $M$ in a tail is a conserved source monopole. It is a separate concept from ADM **coordinates** for the relative orbit. For a hyperbolic past, to the order needed for the ordinary 5PN tail, $M=m+\mu v_\infty^2/(2c^2)$ with a constant increment fixed at infinity. A parabolic past has zero binding energy at infinity and $M=m$ to this order. A finite history supplies its own increment. Substituting the decreasing instantaneous mechanical energy into $M$ would change the retarded problem. [Asymptotic charges](../src/eccpn/incoming.py) · [Finite-history charges](../src/eccpn/finite_phasing.py)

Published quasi-Keplerian invariant frequencies can be compared at common energy and angular momentum. Comparing coordinate velocities or elements requires a contact transformation. For example, in the convention $\mathbf x_{\rm ADM}=\mathbf x_{\rm SH}+\boldsymbol\xi$, the leading term is

$$
 \boldsymbol\xi_{[4]}=\frac{Gm}{c^4}
 \left[\left(\frac{\nu s^2}{8}-\frac{5\nu V}{8}
                -\left(\frac14+3\nu\right)U\right)\mathbf n
                     +\frac94\nu s\mathbf v\right].
$$

Include the 3PN term $\boldsymbol\xi_{[6]}$ for a 3PN comparison and transform the velocity by $D_t\boldsymbol\xi$. Inverting through this order gives $\mathbf x_{\rm SH}=\mathbf x_{\rm ADM}-(\boldsymbol\xi_{[4]}+\boldsymbol\xi_{[6]})_{\rm ADM}$ and the corresponding velocity subtraction. Use the 1PN equations in $D_t\boldsymbol\xi_{[4]}$ and the Newtonian equations in $D_t\boldsymbol\xi_{[6]}$. If the ADM input is canonical momentum, first compute $\mathbf v_{\rm ADM}=\partial H_{\rm ADM}/\partial\mathbf p$ with its canonical normalization. Modified harmonic quasi-Keplerian elements have their own 3PN logarithmic shift from SH. The angular and radial frequencies are invariant for the conservative torus, whereas its coordinate radii and time eccentricity depend on the chart. Production evolves directly in the SH formulation. [Arun, Blanchet, Iyer & Qusailah, Secs. VI–VII](https://arxiv.org/html/0711.0302v2#S6)

## Retarded force and physical position

At 4PN a wave emitted earlier scatters from the monopole and returns to the near zone. With $I^N_{ij}=\mu x_{\langle i}x_{j\rangle}$, the combined retarded quadrupole term at this order has the SH representation

$$
 a^i_{\rm tail,[8]}=-\frac{8G^2m}{5c^8} x^j
 \int_{t_{\rm past}}^t {I^N_{ij}}^{(7)}(t')
               \log\!\left[\frac{c(t-t')}{2r(t)}\right]dt'
   + a^i_{\rm tail,loc},
$$

$$
 \begin{split}
 \mathbf a_{\rm tail,loc}=\frac{16(Gm)^3\nu}{15c^8r^4}
 \big\{&\mathbf n[-6U^2+70Us^2-36UV+608s^4-471s^2V+30V^2]\\
 &-3s\mathbf v(37U+136s^2-63V)\big\}.
 \end{split}
$$

The local term accompanies the convention $2r(t)/c$ for the subtraction time. With a decaying history the retarded kernel includes the time-symmetric 4PN tail and its dissipative partner together. The complete-past expression can be evaluated by parts. For a finite past, each integration by parts also produces a lower boundary term. The finite-history receiver includes these terms at the formation time. [Bernard et al., Eq. (6.3)](https://arxiv.org/abs/1711.00283v2) · [Local and retarded tail](../src/eccpn/tails.py) · [Finite onset terms](../src/eccpn/finite_phasing.py)

The ordinary tail at absolute 5PN involves the 1PN emitter and receiver of the mass quadrupole, its monopole correction $\delta M$, and the leading mass octupole and current quadrupole. The other three grade-10 terms arise from the failed tail, nonlinear memory and reaction squared. At grade 11 the local matched force contains the instantaneous multipole, coordinate, inertial and CM contributions. The quadrupolar cubic tail supplies its own hereditary response and local part with subtraction time $2r_0/c$, where $r_0$ is the multipolar infrared length. These terms form the six separately selectable sectors in the matched model. The reactive classification includes order-reduction terms quadratic in the leading reaction, which can be even under reversal of the velocities. The cubic receiver uses the compact-cut local term appropriate to the matched coordinates. Selecting all six and retaining the lower terms above defines the complete dissipative force. Setting the six switches empty gives a common-incoming baseline through 4.5PN with the leading 4PN tail active. [Derivation of the retarded sectors](retarded-reaction.md) · [Sector assembly](../src/eccpn/causal_known_sectors.py) · [Ordinary tail](../src/eccpn/ordinary_tail_completion.py) · [5PN nonlinear forces](../src/eccpn/nonlinear_force.py) · [Cubic tail](../src/eccpn/tail_of_tail.py)

### First-order retarded variables

Directly differentiating a tabulated multipole seven or eight times is ill-conditioned. The solver represents the retarded force by integrating lower derivatives against logarithms and evolving auxiliary position and velocity variables. Let

$$
 K_p(t;\tau_*)=\int_{t_{\rm past}}^t I^{(p)}(t')\log[(t-t')/\tau_*]\,dt'
$$

for a specified multipole and subtraction time. In the continuum with a decaying past, changing the subtraction scale adds a known multiple of $I^{(p-1)}(t)$. At finite formation it adds the same multiple of $I^{(p-1)}(t)-I^{(p-1)}(t_{\rm past})$. This accounts for the local partner when a radius-dependent kernel is rewritten at fixed time scale $\tau_*$. The leading ordinary velocity shift illustrates the sign and the units. At the retained leading order set $P_5={I^N}^{(5)}$ and $K_6=K_6(t;\tau_*)$ for this quadrupole. For a complete decaying history,

$$
 \dot{\mathbf y}=\mathbf w-\frac{8G^2m}{5c^8}
 \left[K_6-\log\!\left(\frac{2|\mathbf y|}{c\tau_*}\right)P_5\right]\cdot\mathbf y
       +\text{higher receiver terms}.
$$

Here $\mathbf y,\mathbf w$ are the phase-space arguments supplied to the emitter polynomials. The orbital part of the force samples the velocity including the ordinary shift, and the cubic sector also changes the drift. Differentiating the velocity shift generates the retarded $I^{(7)}$ term. The equation for $\dot{\mathbf w}$ carries the complementary product-rule terms from the derivatives of $\mathbf y$ and the radius-dependent logarithm. [First-order ordinary receiver](../src/eccpn/causal_ordinary_field.py) · [Cubic drift](../src/eccpn/causal_log_field.py)

The state actually advanced at each source time has 38 real components,

$$
 Y=(\underbrace{\mathbf z,\mathbf w}_{6},
     \underbrace{\boldsymbol\Pi_{[7]},\boldsymbol\Pi_{[9]},\boldsymbol\Gamma}_{9},
     \underbrace{L_{2,N},L_{2,1{\rm PN}},L_3,L_{J_2}}_{5+5+7+5},f).
$$

The $L$ fields integrate the lower ordinary-tail sources. The five or seven entries store the independent Cartesian components of a rank-two or rank-three symmetric trace-free tensor. The scalar $f$ has units of time and carries a cubic clock displacement. The integrated coordinate obeys $\mathbf z=\mathbf y+\boldsymbol\ell(\mathbf y,L)+f\mathbf w$. Writing $Q=L_{2,N}+L_{2,1{\rm PN}}$, $O=L_3$ and $J=L_{J_2}$ in the code's packed-field normalization,

$$
 \boldsymbol\ell(\mathbf y,L)=\frac{G^2m}{c^8}
 \left[4Q\cdot\mathbf y+\frac{\Delta}{c^2}
 \left(\frac{2}{9}O:\mathbf y\mathbf y
      -\frac{16}{9}\,\mathbf y\times(J\cdot\mathbf y)\right)\right].
$$

At each stage a three-dimensional Newton solve recovers $\mathbf y$ from $\mathbf z-f\mathbf w$. The forward derivative is
$\dot{\mathbf z}=(\mathbf1+\partial_{\mathbf y}\boldsymbol\ell)\dot{\mathbf y}
+\boldsymbol\ell(\mathbf y,\dot L)+\dot f\mathbf w+f\dot{\mathbf w}$.
This construction lets the lower fields and the orbit advance together. [Coordinate inversion, derivative and integrator interface](../src/eccpn/ordinary_single_field.py)

The published SH conventions already absorb a 4PN worldline displacement. In these conventions the matched physical output at the receiver contains the residual contact from reduction of the 1PN quadrupole, a cubic spatial shift, and the clock shift. With the corresponding sectors present the readout is

$$
 \mathbf x_{\rm SH}=\mathbf y+
  \frac{G^3m^2}{c^{11}}\left(-\frac{1804}{525}\right) K_6(t;2r_0/c)\cdot\mathbf y
  +f\mathbf w+
  \frac{4G^2m(1-3\nu)}{105c^{10}}
    \left[-11\,|\mathbf y|^2 K_7\cdot\mathbf y
          +17\,\mathbf y(\mathbf y\cdot K_7\cdot\mathbf y)\right].
$$

The cubic $K_6$ is the force field at its compact cut. The ordinary contact uses the single quadrupole history at $\tau_*$, including the prescribed onset in $K_7$ for a finite past. The physical velocity is the source-time derivative of this map, including $\dot K_6,\dot K_7,\dot f$ and the actual emitter rates. The public `state(t)` obtains it from the committed history. This explains how a velocity input on the asymptotic SH track can differ from the auxiliary $\mathbf w$ even with only the baseline forces selected. [SH worldline convention, Eq. (7)](https://arxiv.org/abs/2110.02240v3) · [Physical readout](../src/eccpn/ordinary_single_field.py) · [Quadrupole history for the contact](../src/eccpn/ordinary_high_jet.py)

### Source panels and time integration

The orbital state is accompanied by **68 scalar source channels per accepted panel**. They have different dimensions and derivative orders. The table describes the primitives from which the stored panel coefficients are formed. Superscripts in parentheses count derivatives. Subscripts $N$ and $[2]$ distinguish Newtonian and 1PN source coefficients.

| Components | Primitives |
|---:|---|
| 27 | $I_{2,N}^{(5)}, I_{2,[2]}^{(5)}, I_{2,N}^{(6)}, I_{3,N}^{(7)}, J_{2,N}^{(6)}$ in blocks of $5,5,5,7,5$ |
| 3 | $W_N^{(2)},W_{[2]}^{(2)},W_N^{(4)}$ |
| 15 | Fourth derivatives of the gauge moments $W_i,X,Y_i,Y_{ij},Z_i$, with $3,1,3,5,3$ components |
| 22 | The lower $I_{2,N}^{(4)}, I_{2,[2]}^{(4)}, I_{3,N}^{(6)}, J_{2,N}^{(5)}$ combinations, with the ADM increment multiplying the leading quadrupole in the 1PN block |
| 1 | Fourth derivative of the Newtonian squared separation for the scalar scattering clock |

For the first 45 channels a quadratic source on each accepted panel represents the derivative of a cubic Hermite primitive whose endpoint values and tangents are fixed on the emitter. For the last 23 channels the stored source is the second derivative of a shared $C^1$ primitive. Its endpoint slope is inherited from the preceding panel. Numerical source derivatives follow the actual emitter flow, including on the supplied physical incoming orbit. [Source channels](../src/eccpn/causal_ordinary_field.py) · [Lower multipole primitives](../src/eccpn/ordinary_lower_jet.py) · [Clock and Hermite panels](../src/eccpn/ordinary_clock_jet.py)

A three-node Lobatto IIIA scheme solves the implicit stages of the orbit and current source panel together. At a stage $t_i$, the right-hand side sees the declared incoming history, previously accepted panels and the current trial polynomial integrated only through $t_i$. The endpoint estimate compares one full step with two half steps using
$\max_j|Y^{\rm fine}_j-Y^{\rm coarse}_j|/[\mathrm{atol}+\mathrm{rtol}\max(|Y^{\rm start}_j|,|Y^{\rm fine}_j|)]$. Upon acceptance, the two fine panels and their cubic dense trajectories become part of the solution. Rejected trials commit neither state nor source. A hierarchy of past panels accelerates smooth distant-kernel evaluations and retains every accepted panel for readout or restart. This direct source-time evolution uses the fast orbital phase at each evaluation. Orbit averages, quasi-Keplerian elements and post-adiabatic expansions enter the comparison calculations only. [Implicit stages and step control](../src/eccpn/hereditary.py) · [Retained history representation](../src/eccpn/compressed_history.py)

## Initial data, continuation and restart

The fresh-run signature is `evolve(binary, initial_state, past, (start, stop), accuracy)`. The start equals the end of the supplied past. Passing `None` for `initial_state` takes both vectors from that past. An explicit pair is checked against the convention of its input. The following choices define different physical histories.

| Input | Vectors at the join | Physical boundary data |
|---|---|---|
| `IncomingOrbit` | SH $\mathbf x,\mathbf v$ | Relative velocity at infinity, asymptotic impact offset, origin of source time, asymptotic logarithmic reference and matching cut. The leading conserved current dipole is $\mu\,\mathbf b_{\rm imp}\times\mathbf v_\infty$. |
| `ParabolicOrbit` | SH $\mathbf x,\mathbf v$ | Zero incoming binding energy, orthonormal pericenter and transverse directions, and Newtonian pericenter parameter $r_{p,N}$. The leading angular momentum is $\mu\sqrt{2Gmr_{p,N}}$ along their cross product. The actual pericenter follows from the integration. |
| `FinitePhasingPast` | Emitter $\mathbf y,\mathbf w$ | A callable for these two vectors on successive finite intervals, formation time at the first boundary, ADM mass increment **including** $c^{-2}$, and the three inherited recoil vectors at formation. A conserved Newtonian current dipole is required for radiation. |
| A previously evolved `OneFieldTrajectory` | Physical SH $\mathbf x,\mathbf v$ if supplied | Resume from the last accepted source time with its chart, mass parameters, incoming history, quadrature settings and subtraction convention. |

The physical incoming branches integrate the analytic asymptotic past from $-\infty$ to the join, at the chosen asymptotic order. They invert the hereditary position and velocity corrections along that track to obtain the emitter history. At the join an iterative correction of both emitter vectors enforces $\mathbf x_{\rm SH}(t_0)=\mathbf x_{\rm in}(t_0)$ and $\mathbf v_{\rm SH}(t_0)=\dot{\mathbf x}_{\rm in}(t_0)$ using the committed fields. Refining the remote quadrature, taking an earlier matching cut and changing the asymptotic order probe separate errors. For a finite source, interpolation and the inherited momenta determine the fields integrated between formation and the join. The waveform uses the same declared past and charges. In this chart $r'_1=r'_2=r_0$ is a common length, the cubic subtraction time is $2r_0/c$, and the ordinary reference time $\tau_*$ defaults to $Gm/c^3$. The radiative logarithm has a separately specified time scale. [Incoming SH pullback](../src/eccpn/matched_incoming.py) · [Finite source and boundary terms](../src/eccpn/finite_phasing.py) · [Waveform source selection](../src/eccpn/phasing_waveform.py)

The phasing checkpoint saves the 38-component endpoint, next proposed step, dense cubic coefficients for every accepted interval, quadratic coefficients of all 68 sources, physical parameters, chart, scales and the origin of the incoming data. On loading a finite history, the caller supplies the original `FinitePhasingPast` and its numerical fingerprint is verified. A checkpoint with an older coordinate convention retains its original chart. Restoring a run at its boundary reconstructs the retarded state needed to continue the orbit and evaluate radiation; an isolated six-vector cannot reconstruct this past. [Archive format and continuation](../src/eccpn/phasing_restart.py) · [Physical incoming regression](../tests/test_incoming.py) · [Accepted-history restart regression](../tests/test_compressed_history.py)

## Measured radial and azimuthal phases

Let $\hat{\mathbf k}$ point along the initial $\mathbf x\times\mathbf v$. Take an in-plane unit $\mathbf e_1$ along the initial separation or the projected user reference, and $\mathbf e_2=\hat{\mathbf k}\times\mathbf e_1$. For $X=\mathbf x\cdot\mathbf e_1$, $Y=\mathbf x\cdot\mathbf e_2$ the physical observables are

$$
 r=|\mathbf x|,\qquad
 \dot r=\frac{\mathbf x\cdot\mathbf v}{r},\qquad
 \phi=\operatorname{unwrap}\!\big(\operatorname{atan2}(Y,X)\big),\qquad
 \dot\phi=\frac{X\dot Y-Y\dot X}{X^2+Y^2}.
$$

Dense trajectory panels provide candidate brackets for changes of sign of $\mathbf x\cdot\mathbf v$. The final root is evaluated on the physical SH readout. A change from negative to positive marks a pericenter. The same calculation with the signs reversed gives an apocenter. Angular subdivisions use the projected dense control polygons to track turns between sparse user output times. The first interior pericenter has radial phase zero and the $j$th subsequent one has radial phase $2\pi j$. For adjacent measured pericenters the cycle quantities are

$$
 T_{r,j}=t_{j+1}-t_j,\qquad
 \Omega_{r,j}=2\pi/T_{r,j},\qquad
 \Omega_{\phi,j}=(\phi_{j+1}-\phi_j)/T_{r,j},\qquad
 K_j=\Omega_{\phi,j}/\Omega_{r,j}.
$$

The advance of the pericenter direction is $2\pi(K_j-1)$. A phase obtained by interpolating between consecutive apsides requires both enclosing events. A single unbound encounter has a pericenter but no measured radial period. A strictly radial orbit has no orbital azimuth about an initial angular momentum axis. The native waveform projection uses a complex $m=2$ mode with leading circular phase $-2\phi$ up to a fixed phase origin. In an eccentric burst the mode also depends on radial motion and the retarded field. [Phasing and isolated roots](../src/eccpn/phasing.py) · [Native projection](../src/eccpn/projection.py)

### A parabolic capture

In units $G=m=c=1$, take $m_1=0.75$, $m_2=0.25$, $r_{p,N}=32$, an incoming cut at $t=-200000$, asymptotic order 4, common SH and IR length 1, and $\tau_*=1$. The following specifies the long capture with 32 remote nodes, $\mathrm{rtol}=3\times10^{-10}$, $\mathrm{atol}=\mathrm{rtol}/100$ and maximum step $10^5$. The explicit azimuth reference gives angles measured from the first Cartesian axis.

~~~python
from eccpn import Binary, LocalReactionChart, PhasingAccuracy, evolve
from eccpn.incoming import ParabolicOrbit

binary = Binary(0.75, 0.25)
past = ParabolicOrbit(32.0, (1, 0, 0), (0, 1, 0),
                      cutoff=-200000.0, asymptotic_order=4)
model = PhasingAccuracy(LocalReactionChart.matched_sh(),
                        rtol=3e-10, max_step=100000.0, remote_nodes=32)
orbit = evolve(binary, None, past, (past.cutoff, 33800000.0), model)
events = orbit.phasing([past.cutoff, 33800000.0],
                       azimuth_reference=(1, 0, 0))
~~~

| Physical pericenter | $t$ in $Gm/c^3$ | $r$ in $Gm/c^2$ | Unwrapped $\phi$ in rad |
|---:|---:|---:|---:|
| 1 | 3.06575738 | 28.99895015 | 0.170333245 |
| 2 | 23632013.26515 | 29.00046702 | 6.793351325 |
| 3 | 31988703.77025 | 28.99072475 | 13.416644918 |

The accumulated azimuth from the initial cut to the third pericenter is $16.407053236$ rad. A separate calculation located extrema by differencing the physical position and integrated $(\mathbf x\times\mathbf v)\cdot\hat{\mathbf k}/r^2$ through five consecutive turning points on each of four trajectories. The integral and geometric azimuth agreed to $2.58\times10^{-10}$ rad after assigning integer windings. This verifies the angular readout and event identification on these trajectories.

With identical SH incoming data, the full model reaches its third pericenter $247229.347\,Gm/c^3$ later than the baseline truncated through 4.5PN dissipation. The full-minus-baseline **orbital azimuth** difference is $-5.05607\times10^{-4}$ rad at their respective third pericenters and $-3.19516033$ rad at the full model's third-pericenter source time. The second quantity includes the shift in arrival time. The corresponding **mode** differences, $\arg(H_{22}^{\rm full}H_{22}^{{\rm base}*})$, are $+0.00110583$ and $-2.381726$ rad. A mode phase measured this way is a principal value at a single cut. Sparse burst samples do not fix the continuous waveform winding between bursts. Three orbit controls (step tolerance, distant-history quadrature and maximum step) gave maximum changes of $2.824\,Gm/c^3$ in the third-pericenter time, $6.09\times10^{-10}$ rad in the own-event azimuth and $0.02376$ rad in the common-time azimuth.

### Formal coefficients and finite-trajectory accuracy

The [secular and quasi-circular diagnostics notebook](../diagnostics/secular-qc-diagnostics.ipynb) tabulates measured and reference coefficients by PN order and plots the accumulated phase differences after two orbital cycles.

Formal order is tested by projecting a derivative onto a power of $c^{-1}$. For example, writing $D=D_0+D_{[2]}+\cdots$, with $D_0=\mathbf v\cdot\partial_{\mathbf x}+\mathbf a_N\cdot\partial_{\mathbf v}$, gives $[DP]_{[2]}=D_0P_{[2]}+D_{[2]}P_N$ for a local source. Integrating an equation truncated in the force and evaluating this derivative along the full numerical orbit retain products of higher grade. Independent comparisons therefore address different questions.

* On a common periodic past, the test compares secular $dx_\Omega/dt$ and $de_t/dt$ with 3PN quasi-Keplerian results, where $x_\Omega=(Gm\Omega_\phi/c^3)^{2/3}$. At $\nu=1/4,3/16,8/81$, $x_\Omega=0.012,0.031$ and $e_t=0,0.15,0.42,0.60$, the largest relative discrepancy of the compared 3PN rate coefficients was $1.46\times10^{-10}$. The circular chirp and inverse orbital phase coefficients agreed to $1.33\times10^{-10}$ and $1.13\times10^{-9}$. The periodic past fixes the hereditary convention on both sides. [3PN eccentric energy flux](https://arxiv.org/abs/0711.0302v2) · [Angular momentum flux and secular elements](https://arxiv.org/abs/0908.3854v2)
* On a finite weakly bound $m_1/m=0.7$ orbit with Newtonian semimajor-axis parameter $50Gm/c^2$, switching the local 5.5PN sector changed the azimuthal and radial phases by $8.30\times10^{-5}$ and $5.39\times10^{-5}$ rad over 3.7 Newtonian periods. Repeating both trajectories at relative tolerances $10^{-8}$ and $10^{-9}$ changed those **paired** effects by $1.76\times10^{-11}$ and $1.08\times10^{-11}$ rad. In a separate finite quasi-circular test at radius $90Gm/c^2$, extending the prescribed past from two to four cycles changed the measured two-cycle azimuth by $3.75\times10^{-6}$ rad. Frequency, past and endpoint conventions therefore enter comparisons to a secular series.
* At the third pericenter of the capture, the directly differenced $H_{22}$ and the PN-reduced native $N_{22}$ gave $|dH_{22}/dt-N_{22}|/|N_{22}|=1.62\times10^{-4}$. Independent fixed-state derivatives of the local source and the constant parts of the ordinary and cubic tails through grade 6 closed at the level of $3\times10^{-12}$ of the central news or better on three nearby events. Their unexpanded values reproduce the full complex residual to $5.5\times10^{-9}$ of the central news at the $0.2\,Gm/c^3$ differencing step. Doubling the near-pericenter wave panels changed the normalized complex residual by $7.72\times10^{-8}$. This distinguishes finite-velocity order mixing from numerical differentiation at a specified cut. [Graded radiation assembly](../src/eccpn/waveform_history.py) · [Causal wave primitives](../src/eccpn/causal_wave_primitive.py)

The secular and pointwise comparisons support the specified PN orders for weak-field, slow-motion nonspinning binaries in the matched SH chart. The capture measures numerical resolution and sensitivity to the retained sectors for one long history. Absolute phase accuracy for a strong-field encounter would require an independent waveform or orbit with matched physical initial data, past and frame.
