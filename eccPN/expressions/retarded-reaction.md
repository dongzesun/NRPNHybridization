# Retarded radiation reaction through 5.5PN

Radiation emitted near pericenter can still act on a binary after the bodies have separated. The mass monopole scatters part of the wave back into the near zone, where it contributes to the relative acceleration. In a capture or flyby, the phase of this field depends on the incoming branch. For a binary prepared at a finite time, the lower limit of the integral also contributes to its equations of motion. We construct the reaction force from the variation of a radiative multipole through to the acceleration in standard harmonic (SH) coordinates at a specified source time.

Write $\mathbf x=\mathbf y_1-\mathbf y_2$, $\mathbf v=d\mathbf x/dt$, $r=|\mathbf x|$, $\mathbf n=\mathbf x/r$, $s=\mathbf n\cdot\mathbf v$, $w=\mathbf v^2$, and $U=Gm/r$. The component masses define $m=m_1+m_2$, $\nu=m_1m_2/m^2$, $\mu=m\nu$ and $\Delta=(m_1-m_2)/m$. Absolute grade $g$ denotes a factor $c^{-g}$ in the acceleration. Thus $g=11$ is absolute 5.5PN and is 3PN relative to the leading reaction. A post-Minkowskian (PM) order counts explicit powers of $G$ at fixed $\mathbf x,\mathbf v$. Angle brackets on indices denote symmetric trace-free (STF) projection in three spatial dimensions. A colon contracts all multipole indices.

## Which interaction enters at each order?

| Absolute grade | Contribution to the relative motion | Source of its time dependence |
|---|---|---|
| $5,7,9$ | Instantaneous SH reaction at 2.5, 3.5 and 4.5PN, with leading center-of-mass recoil at grade 9 | Order-reduced matter multipoles and accumulated outward momentum |
| $8$ | Leading ordinary $M\times I_2$ tail and its local SH companion | Retarded quadrupole scattered by the mass monopole |
| $10$ | Next ordinary tail, including both ends of the 1PN quadrupole, the ADM mass correction, $M\times I_3$ and $M\times J_2$ | Retarded mass and current moments, their receiving derivatives and endpoints |
| $10$ | Failed tail, nonlinear memory reaction, square of the leading reaction | SH reductions of nonlinear interactions and lower-order substitutions |
| $11$ | Linear multipolar reaction, coordinate matching and center-of-mass terms | Seven multipole pairs and two accumulated momentum grades |
| $11$ | Cubic $M^2\times I_2$ tail and finite local term | Fixed-scale logarithmic field, its SH coordinate response and a local quadrupole derivative |

Here $M$ is the conserved ADM monopole. Its 1PN correction multiplies the grade-eight tail at grade ten. Only $m$ is needed in a term already at grade eleven. Energy lost to infinity during an encounter enters the orbital and radiation balance. The monopole in the scattering kernels remains the value specified by the past. [Dynamics and phase](dynamics-and-phase.md) · [Harmonic matching](harmonic-matching.md)

## Varying the source before reducing the motion

Let $Q_L$ be a mass moment $I_L$ or a current moment $J_L$ of rank $\ell$. In a two-history action, $Q_-$ is the difference between the two moments and $Q_+$ their average. The term linear in $Q_-$ determines the force in the physical limit. With the sign convention of the relative acceleration, the tree-level coupling has the form

$$
 S_Q=\frac{(-1)^{\ell+1}G C_Q}{c^{g_Q}}
      \int dt\, Q_{-L}(t)\, Q_{+L}^{(2\ell+1)}(t),
$$

$$
 C_{I_\ell}=\frac{(\ell+1)(\ell+2)}{(\ell-1)\ell\,\ell!\,(2\ell+1)!!},
 \qquad
 C_{J_\ell}=\frac{4\ell(\ell+2)}{(\ell-1)(\ell+1)!\,(2\ell+1)!!}.
$$

The source derivative has order $2\ell+1$ for both parities. A current coupling carries two extra inverse powers of $c$. With $Q_L=Q_L(\mathbf x,\mathbf v)$, variation of the left slot gives the Euler derivative

$$
 \mathcal R_Q[K]_i=(\partial_{x_i}Q_L)K_L-
       \frac{d}{dt}\left[(\partial_{v_i}Q_L)K_L\right].
$$

For an unreduced source depending on acceleration, the same variation includes $+d^2[(\partial_{a_i}Q_L)K_L]/dt^2$. Only after variation is the right slot $K_L$ set to the emitting source derivative. The result divided by $\mu$ is a force covector per unit reduced mass. Forming the acceleration requires the inverse conservative kinetic operator, including its products with lower-order reaction. Reducing an acceleration inside the action before variation requires a corresponding contact transformation. For example, a term proportional to $\mathbf a-\mathbf a_N$ can vanish on a Newtonian orbit while its derivative with respect to $\mathbf a$ contributes to the response. [Multipole and derivative coefficients](coefficient-atlas.md) · [Brunello, multipolar radiation reaction](https://arxiv.org/abs/2610.42057)

| Moment | $g_Q$ | $C_Q$ | Highest relative order needed in the source pair |
|---|---:|---:|---:|
| $I_2$ | 5 | $1/5$ | 3PN |
| $I_3$ | 7 | $1/189$ | 2PN |
| $J_2$ | 7 | $16/45$ | 2PN |
| $I_4$ | 9 | $1/9072$ | 1PN |
| $J_3$ | 9 | $1/84$ | 1PN |
| $I_5$ | 11 | $1/594000$ | Newtonian |
| $J_4$ | 11 | $4/14175$ | Newtonian |

At a given total order one sums all partitions of that order between the two slots and the motion used to differentiate them. For example, with $Q=Q_0+c^{-2}Q_1+\cdots$, put $D_0=\mathbf v\cdot\partial_{\mathbf x}+\mathbf a_N\cdot\partial_{\mathbf v}$ and $D_1=\mathbf a_{\rm 1PN}^{\rm coeff}\cdot\partial_{\mathbf v}$. The superscript denotes the coefficient before multiplication by $c^{-2}$. The source recurrence is

$$
 Q_{k+1,0}=D_0 Q_{k,0},\qquad
 Q_{k+1,1}=D_0 Q_{k,1}+D_1 Q_{k,0}.
$$

The second term accounts for each 1PN insertion in the chain of source derivatives. On scalar functions of $U,s,w,L=\ln(r/r_0)$, the Newtonian derivative satisfies

$$
 rD_0=-Us\,\partial_U+(w-s^2-U)\partial_s-2Us\,\partial_w+s\,\partial_L .
$$

Tensor differentiation also acts on the bases, with $rD_0\mathbf n=\mathbf v-s\mathbf n$. These formulas apply at $s=0$ and give the same regular Cartesian field at either turning point.

For $I_{ij}=\mu x_{\langle i}x_{j\rangle}$ the variation gives the Burke–Thorne acceleration $-2GI^{(5)}_{ij}x_j/(5c^5)$. The corresponding mechanical power is $-G I^{(1)}:I^{(5)}/(5c^5)$. Applying the product rule twice exhibits its balance,

$$
 \dot E_{\rm mech}+
 \frac{d}{dt}\left[\frac{G}{5c^5}
 (I^{(1)}:I^{(4)}-I^{(2)}:I^{(3)})\right]
 +\frac{G}{5c^5}I^{(3)}:I^{(3)}=0 .
$$

The middle term is the rate of change of a near-field, or Schott, energy. Its value depends on the source coordinates. In the SH coordinates used for the orbit, the corresponding leading acceleration is

$$
 \mathbf a_{5}^{\rm SH}=\frac{8\nu U^2}{5 r c^5}
 \left[s\left(3w+\frac{17}{3}U\right)\mathbf n-(w+3U)\mathbf v\right].
$$

At a circular Newtonian state it points opposite to $\mathbf v$. This fixes the sign convention for the higher retarded fields. [Blanchet, Faye, Seraille and Trestini, Eqs. (6.6)–(6.12)](https://arxiv.org/abs/2601.06743v3)

## A causal calculus for ordinary and squared logarithms

For a source $F$ define, at a positive time scale $b$ and an observation later than the first source time $t_i$,

$$
 \mathcal L_{k,b}[F](t)=\int_{t_i}^t du\,F(u)\ln^k[(t-u)/b],
 \qquad k=0,1,2 .
$$

A decaying physical incoming branch supplies the interval back to $t_i=-\infty$. A finite preparation supplies its actual earliest date, its pre-join orbit and its charges. For a smooth source on a finite interval, writing $\tau=t-u$ gives

$$
 D_t\mathcal L_{k,b}[F]
 =\mathcal L_{k,b}[\dot F]+F(t_i)\ln^k[(t-t_i)/b].
$$

At a join with an earlier source the boundary term uses the right trace minus the left trace. A join within a continuous history therefore has zero jump in $F$. A scale change by $b\mapsto b e^\lambda$ gives $\mathcal L_{1,b e^\lambda}=\mathcal L_{1,b}-\lambda\mathcal L_{0,b}$ and $\mathcal L_{2,b e^\lambda}=\mathcal L_{2,b}-2\lambda\mathcal L_{1,b}+\lambda^2\mathcal L_{0,b}$. Changing a near-zone subtraction time thus changes local endpoints as well as the integral.

One nonperiodic test is $F(t)=F_0e^{pt}$ with $\Re p>0$ and an infinite past. With $h=-\gamma_E-\ln(pb)$, Laplace integration gives $\mathcal L_{0,b}[F]=F/p$, $\mathcal L_{1,b}[F]=hF/p$ and $\mathcal L_{2,b}[F]=(h^2+\pi^2/6)F/p$. These measure the signs of the logarithms and the finite $\pi^2$ term on a known source. Time evolution uses the actual incoming source, accepted trajectory panels and the current implicit trial panel. [Logarithmic quadrature](../src/eccpn/history.py) · [Retarded time evolution](../src/eccpn/hereditary.py)

## The ordinary tail at 4PN and 5PN

Let $K_j[Q]=\mathcal L_{1,b}[Q^{(j)}]$ with **fixed** $b$. At the emitter the lowest moments are

$$
 I_{ij,N}=\mu x_{\langle i}x_{j\rangle},\qquad
 I_{ijk,N}=-\mu\Delta x_{\langle i}x_jx_{k\rangle},\qquad
 J_{ij,N}=-\mu\Delta x_{\langle i}h_{j\rangle},\qquad
 \mathbf h=\mathbf x\times\mathbf v .
$$

The 1PN part of the reduced conservative quadrupole, including its $c^{-2}$, is

$$
 I_{ij,[2]}=\frac{\mu}{c^2}\left[
 \left(\frac{29(1-3\nu)}{42}w+\frac{8\nu-5}{7}U\right)x_{\langle i}x_{j\rangle}
 -\frac{4(1-3\nu)}{7}rs\, x_{\langle i}v_{j\rangle}
 +\frac{11(1-3\nu)}{21}r^2 v_{\langle i}v_{j\rangle}\right].
$$

Write $K_{7,N}$ for the leading quadrupolar kernel and $K_{7,[2]}$ for the complete 1PN part of its source derivatives, including the motion in the recurrence above. The variation of $M I_- K[I_+]$ has separate emitting, receiving and monopole contributions. Define $A=-4G^2m/(5\mu c^8)$ and $\delta M=M-m$ through 1PN. The normalized 1PN velocity Hessian of the conservative Lagrangian is

$$
 H_1=\frac{1-3\nu}{2}(w{\bf 1}+2\mathbf v\mathbf v^{T})
          +U[(3+\nu){\bf 1}+\nu\mathbf n\mathbf n^{T}].
$$

Inverting $\mathbf 1+H_1/c^2$ on the leading covector gives the minus sign in the grade-ten acceleration. At fixed scale the logarithmic radiative terms are

$$
\begin{aligned}
 \mathbf a_{8}^{\log}={}&A\,\mathcal R_{I_{2,N}}[K_{7,N}],\\
 \mathbf a_{10}^{\log}={}&A\left(
 \mathcal R_{I_{2,N}}[K_{7,[2]}]+\mathcal R_{I_{2,[2]}}[K_{7,N}]
 +\left[\frac{\delta M}{m}{\bf1}-\frac{H_1}{c^2}\right]
                   \mathcal R_{I_{2,N}}[K_{7,N}]\right)\\
 &+\frac{4G^2m}{189\mu c^{10}}\,\mathcal R_{I_{3,N}}[K_9[I_{3,N}]]
 -\frac{64G^2m}{45\mu c^{10}}\,\mathcal R_{J_{2,N}}[K_7[J_{2,N}]] .
\end{aligned}
$$

For example, $\mathcal R_{I_{2,N}}[K]=2\mu K\mathbf x$. The 1PN receiving quadrupole and leading current quadrupole depend on velocity, so their Euler derivatives also sample $\dot K$ at reception. Equal masses suppress both the octupole and current quadrupole by exchange symmetry. Zero-energy parabolic data have $\delta M=0$ at this order. Bound or positive-energy incoming data generally give a nonzero mass correction. [Ordinary-tail variational response](../src/eccpn/ordinary_tail.py) · [Henry and Larrouturou, 5PN tail interactions](https://arxiv.org/abs/2307.05860v3)

The SH equations at 4PN pair the integral at the observation-dependent scale $2r(t)/c$ with an explicit local acceleration. For the decaying incoming case the complete pairing is

$$
\begin{aligned}
 \mathbf a_{8}^{\rm tail,SH}
 ={}&-\frac{8G^2m}{5c^8}
      \mathcal L_{1,2r/c}[I_N^{(7)}]\,\mathbf x\\
 &+\frac{16\nu(Gm)^3}{15c^8 r^4}\big[
 (-6U^2+70Us^2-36Uw+608s^4-471s^2w+30w^2)\mathbf n\\
 &\hspace{42mm}-3s(37U+136s^2-63w)\mathbf v\big].
\end{aligned}
$$

At a finite start the integral retains the specified lower limit. For a fixed scale $b$, rewriting $\mathcal L_{1,2r/c}$ brings in $-\ln[2r/(cb)]\mathcal L_{0,b}$. Differentiation acts on this local logarithm too. At grade ten the reduction of the raw 1PN quadrupole gives an additional position contact in the matched SH readout,

$$
 \boldsymbol\xi_{10}^{I_2}=
 \frac{4G^2m(1-3\nu)}{105c^{10}}
 \left[-11r^2 K_{7,N}\mathbf x+
 17\mathbf x(\mathbf x\cdot K_{7,N}\mathbf x)\right].
$$

The corresponding velocity is its material derivative on the same trajectory. The lower-order Bernard–Blanchet–Faye–Marchand harmonic equations already include the ordinary-tail worldline choice. Applying its spatial shift a second time would change the 4PN prediction. [Bernard et al., Eq. (6.3)](https://arxiv.org/abs/1711.00283v2) · [Larrouturou et al., Eq. (7)](https://arxiv.org/abs/2110.02240v3) · [SH tail readout](../src/eccpn/ordinary_single_field.py)

### Continuing the derivative chain on an actual orbit

The formal equalities above are between coefficients at fixed PN order. The numerical orbit contains simultaneously conservative, local reaction and hereditary accelerations. The implementation interpolates derivatives of a common set of source primitives on this actual orbit. For the emitting quadrupole it starts with the order-reduced fifth derivatives $P_{5,0}$ and $P_{5,[2]}$, for the receiving quadrupole with $P_{6,0}$, for the octupole with $P_{7,0}^{I_3}$ and for the current quadrupole with $P_{6,0}^{J_2}$. STF packing gives $5+5+5+7+5=27$ components for these ordinary terms. The log field of $\dot P_5$ first supplies a velocity shift. Differentiating at reception gives the acceleration kernel of formal derivative order seven. The octupole uses the same reduction by one derivative, with its tensor contracted against two positions. Derivatives of those receiving positions also enter the drift. [Source primitives, receiver momentum and coupled equations](../src/eccpn/causal_ordinary_field.py)

For example, $D(P_{5,0}+P_{5,[2]})$ at 1PN equals $D_0P_{5,0}+D_0P_{5,[2]}+c^{-2}D_1P_{5,0}$. Inserting the full 1PN part of the *sixth* order-reduced derivative in addition to the actual derivative of the leading fifth-order primitive would repeat the last term. Numerically, each panel preserves the increment of its primitive. For a panel of duration $h$, endpoint values $P_L,P_R$ and endpoint rates $d_L,d_R$, its rate polynomial in $z=(t-t_L)/h$ is

$$
 d_L+(6m_P-4d_L-2d_R)z+3(d_L+d_R-2m_P)z^2,\qquad
 m_P=(P_R-P_L)/h .
$$

Its integral is exactly $P_R-P_L$ in exact arithmetic. The collocation iteration evaluates the retarded field with the current trial panel before accepting that panel. This supplies an unaveraged continuation for a long capture. Independent substitution of separately order-reduced higher derivatives agrees at the retained grades but can drift on a full dissipative trajectory.

## The cubic tail in the near zone and at null infinity

For a continuous, decaying history let $L_j=\mathcal L_{1,b_*}[I_N^{(j)}]$ with $b_*=2r_0/c$, where $r_0$ is the matching length. Put $C=G^3m^2/c^{11}$. The retarded near-zone metric of Blanchet, Faye and Whiting gives the original SH coordinate acceleration

$$
 \frac{\mathbf a_{11}^{\log,\mathrm{SH}}}{C}
 = A_c L_8\mathbf x+B_c L_7\mathbf v+
 D_c\frac{Gm}{r^2}\mathbf n\,(\mathbf n\cdot L_6\mathbf n),
 \quad A_c=-\frac{1804}{525},\quad B_c=-\frac{152}{15},\quad
 D_c=\frac{76}{5}.
$$

The term proportional to $D_c$ comes from the Newtonian superpotential in the metric and can survive at a radial turning point. For finite formation set $B_j^{\rm end}=D_t L_j-L_{j+1}$. The original metric contributes the additional $C[-832 B_7^{\rm end}\mathbf x/225-152 B_6^{\rm end}\mathbf v/15]$. For a regular finite-start source $B_j^{\rm end}=I_N^{(j)}(t_i)\ln[(t-t_i)/b_*]$ at $t>t_i$. A physical incoming branch joined at a numerical cutoff uses its incoming traces. [Blanchet, Faye and Whiting, Eqs. (5.7)–(5.13)](https://arxiv.org/abs/1312.2975v2) · [Finite-formation terms](../src/eccpn/finite_phasing.py)

A check follows from the Newtonian variation of a displacement $\mathcal J_N\boldsymbol\xi=D_0^2\boldsymbol\xi-(\nabla\mathbf a_N)\boldsymbol\xi$. Add the Jacobi image of $(76/15)CL_6\mathbf x$ to the original-chart acceleration. On the decaying common history $D L_6=L_7$ and $D L_7=L_8$. The $L_7\mathbf v$ and longitudinal terms cancel and the compact logarithm becomes $(856/525)C L_8\mathbf x$. In the fixed-cut convention the local companion is

$$
 K_{\rm fin}=\frac{8\pi^2}{15}-\frac{116761}{36750},
 \qquad \mathbf a_{11}^{\rm cut}=C K_{\rm fin} I_N^{(7)}\mathbf x .
$$

The finite term combines the self-energy, source renormalization at both quadrupole vertices and the matching of the radiation balance containing the ordinary-tail square. The finite mixed coordinate contact is already present in the matched SH local polynomial. Evolution adds the compact cut with `include_contact=False`. [Edison and Levi, renormalized cubic tail](https://arxiv.org/abs/2310.20066v2) · [Finite local force and original-coordinate logarithm](../src/eccpn/tail_of_tail.py) · [Harmonic matching](harmonic-matching.md)

A first-order Volterra formulation supplies the same SH logarithm without taking two numerical derivatives of the history. For this sector alone let $\mathbf y,\mathbf w$ be the auxiliary variables, $K=L_6$, $\mathbf a_N=-Gm\,\mathbf n_y/|\mathbf y|^2$, and $T_N\mathbf z=(\nabla\mathbf a_N)\mathbf z$. The increments to the auxiliary drift and the physical readout are

$$
\begin{aligned}
 \delta\dot{\mathbf y}&=C(B_c-2A_c)K\mathbf w,\\
 \delta\dot{\mathbf w}&=C\left[
 A_c T_N(K\mathbf y)-(B_c-A_c)K\mathbf a_N+
 D_c\frac{Gm}{|\mathbf y|^2}\mathbf n_y(\mathbf n_y\cdot K\mathbf n_y)\right],\\
 \mathbf x&=\mathbf y+C A_c K\mathbf y,\qquad
 \mathbf v=\dot{\mathbf y}+C A_c(\dot K\mathbf y+K\dot{\mathbf y}).
\end{aligned}
$$

Differentiating $\mathbf x$ twice and evaluating the Newtonian acceleration at $\mathbf x$ recovers the three original-chart terms through grade eleven. The full readout also applies the ordinary receiving contact and the scalar scattering clock at the same source time. [Volterra form of the cubic logarithm](../src/eccpn/causal_log_field.py) · [Force assembly](../src/eccpn/causal_known_sectors.py)

At infinity the twice-scattered wave has a squared logarithm. For the canonical mass quadrupole $\mathcal M_{ij}$ at retarded time $T$, let $\tau=T-u$ and let $b_{\rm rad}$ denote the radiative time scale. The radiative quadrupole contains

$$
\begin{aligned}
 U_{ij}={}&\mathcal M_{ij}^{(2)}
 +\frac{2GM}{c^3}\int_{t_i}^T\!du\,\mathcal M_{ij}^{(4)}(u)
 \left[\ln\frac{\tau}{2b_{\rm rad}}+\frac{11}{12}\right]\\
 &+\frac{2(GM)^2}{c^6}\int_{t_i}^T\!du\,\mathcal M_{ij}^{(5)}(u)
 \left[\ln^2\frac{\tau}{2b_{\rm rad}}+\frac{11}{6}\ln\frac{\tau}{2b_{\rm rad}}
 -\frac{107}{105}\ln\frac{\tau}{b_*}+\frac{124627}{44100}\right]+\cdots .
\end{aligned}
$$

The omitted terms include other multipole interactions, treated in the radiation chapter. Write $N_0,N_3,N_6$ for the tree, ordinary-tail and cubic pieces of the news. The relative-grade-six energy flux includes $2N_0:N_6+N_3:N_3$ with the common quadrupolar normalization. Angular momentum retains the ordered strain–news contractions and its own endpoints. A squared logarithm in the wave amplitude, an ordinary tail multiplied by itself in the flux, and a single logarithm in the cubic near-zone force all enter this balance. The radiative clock and the near-zone subtraction scale have distinct definitions. [Faye, Blanchet and Iyer, radiative moments](https://arxiv.org/abs/1409.3546v2) · [Radiative kernels](../src/eccpn/radiation_kernels.py) · [Multipoles and radiation](multipoles-and-radiation.md)

## The three nonlinear 5PN accelerations

Porto, Riva and Yang give the quadratic reaction as three accelerations in their radiation coordinates. Their failed tail couples the current dipole to a mass quadrupole, their memory term involves two radiative quadrupoles, and their reaction-squared term contains an explicit substitution of the leading reaction into the equations. The following transformation assigns the terms to the three named SH sectors. It also specifies the meaning of a numerical experiment that turns off one of them. [Porto, Riva and Yang, Sec. IV.3 and supplementary accelerations](https://arxiv.org/abs/2409.05860v2) · [Original BT coefficients](tables/burke-thorne.tsv) · [SH coefficients](tables/reaction.tsv)

In this subsection write $\epsilon=c^{-5}$ and display coefficients before powers of $\epsilon$. The leading Burke–Thorne (BT) to harmonic map shifts the time by $\epsilon\tau$ and the separation by $\epsilon\boldsymbol\sigma$ at the old time,

$$
 \tau=-\frac43 Gm\nu(w-U),\qquad
 \boldsymbol\sigma=Gm\nu U\left(\frac83s\mathbf n-4\mathbf v\right).
$$

At a common numerical time the net displacement is $\epsilon(\boldsymbol\sigma-\tau\mathbf v)$. Applying $\mathcal J_N$ to its coefficient and adding the BT force gives the grade-five SH acceleration above. Suppose a time-preserving displacement is $\epsilon\boldsymbol\xi+\epsilon^2\boldsymbol\zeta$ and the original force is $\mathbf a_N+\epsilon\mathbf f+\epsilon^2\mathbf g$. Put $D_f=\mathbf f\cdot\partial_{\mathbf v}$ and $\widehat{\mathbf f}=\mathbf f+\mathcal J_N\boldsymbol\xi$. Expansion about the new position and velocity gives $\widehat{\mathbf g}=\mathbf g+\mathcal J_N\boldsymbol\zeta-\mathcal C(\mathbf f,\boldsymbol\xi)$, where

$$
\begin{aligned}
 \mathcal C(\mathbf f,\boldsymbol\xi)={}&
 (\boldsymbol\xi\cdot\partial_{\mathbf x}+D_0\boldsymbol\xi\cdot\partial_{\mathbf v})\widehat{\mathbf f}
 +\tfrac12(\partial_{\mathbf x}^2\mathbf a_N)[\boldsymbol\xi,\boldsymbol\xi]\\
 &-D_f(D_0\boldsymbol\xi)-D_0(D_f\boldsymbol\xi).
\end{aligned}
$$

The Hessian term expands the Newtonian force at the displaced position. The last two terms differentiate the coordinate change along the perturbed motion. A second-order force change can consequently arise even if $\boldsymbol\zeta=0$. [Exact two-component transformation](matching/nonlinear.py)

The clock also acts at second order. In the intermediate canonical radiation coordinates the time map is $t'=t+\epsilon\tau+\epsilon^2\tau_{10}$. Its monopolar source gives

$$
 \tau_{10}=-\frac{8}{45}r\nu^2 U^3s(100U+57s^2-73w).
$$

Indeed $W_N/m=\nu rs/3$, so $\tau=-4GmD_0(W_N/m)$. The next order differentiates the grade-five source correction together with the retiming of $W_N$ and its regular homogeneous contribution $2GmD_0^2[(W_N/m)^2]$. One also inserts the leading canonical acceleration into $D(W_N/m)$. Inverting the time map gives the equal-time displacements $-\tau\mathbf v$ and $\tau^2\mathbf a_N/2+(\tau D_0\tau-\tau_{10})\mathbf v$. Denote their induced grade-ten change by $\mathbf T$. Its components, in the convention $\mathbf T=(T_n\mathbf n+T_v\mathbf v)/r$, are

$$
\begin{aligned}
 T_n={}&\frac{16\nu^2 U^4}{45}
 (100U^2+300Us^2-81Uw+285s^4-384s^2w+77w^2),\\
 T_v={}&\frac{8\nu^2 U^3s}{45}
 (1020U^2+2310Us^2-1514Uw+1995s^4-3150s^2w+1035w^2).
\end{aligned}
$$

At one physical event the acceleration transforms as $\mathbf a'=\mathbf a/(dt'/dt)^2-\mathbf v(d^2t'/dt^2)/(dt'/dt)^3$. Reexpressing the arguments at the new time gives an independent check on $\mathbf T$. [SH source-coordinate convention](https://arxiv.org/abs/2601.06743v3)

The quadrupole-squared metric supplies another local displacement and lapse. One polynomial representative has displacement $\boldsymbol\zeta=\zeta_n\mathbf n+\zeta_v\mathbf v$ and clock rate $\lambda$,

$$
\begin{aligned}
 \zeta_n={}&\frac{2r\nu^2 U^3}{315}
 (-554U^2+5902Us^2-5103Uw+39795s^4-51588s^2w+9729w^2),\\
 \zeta_v={}&\frac{2r\nu^2 U^2s}{4725}
 (-44700U^2-200170Us^2+226665Uw+2891s^4-4165s^2w+1260w^2),\\
 \lambda={}&-\frac{2\nu^2 U^2}{675}
 (2478s^6-4445s^4w+2145s^2w^2-180w^3).
\end{aligned}
$$

The corresponding force contribution is $\mathbf B=\mathcal J_N\boldsymbol\zeta-2\lambda\mathbf a_N-(D_0\lambda)\mathbf v$. Replacing $(\boldsymbol\zeta,\lambda)$ by $(\boldsymbol\zeta-h\mathbf v,\lambda-D_0h)$ preserves $\mathbf B$, since $\mathcal J_N(h\mathbf v)=(D_0^2h)\mathbf v+2(D_0h)\mathbf a_N$. This identity allows the independent metric lapse to select a representative with the same SH force. [Contact and lapse in the polynomial transformation](matching/nonlinear.py) · [Quadratic multipolar metric, Eq. (4.13)](https://arxiv.org/abs/gr-qc/9710037v1)

Let $\mathbf f_{\rm FT},\mathbf f_{\rm M},\mathbf f_{\rm RR2}$ denote the three BT input coefficients. Let $\delta\mathbf f_{\rm spin}$ be the change from the published failed tail to the SH spin-background geodesic plus its retarded rotation. In the dimensionless projection $r=m=1$, $G=U$, that rotation contributes $U^2[2\,\mathrm{Anti}(I^{(4)}I^{(3)})\mathbf v+\mathrm{Anti}(I^{(5)}I^{(3)})\mathbf x]/15$, where $\mathrm{Anti}(A)=(A-A^T)/2$ and $I=I_N$. The current dipole in this computation is orbital angular momentum. Its static background and its variation both contribute for nonspinning bodies.

The static part can be recovered directly from tensors. Work in the projection units just introduced, and interpret all displayed derivatives of moments as Newtonian material derivatives taken **before** setting $r=m=1$. Write $Q_j=I_N^{(j)}$, $\Omega=\nu(\mathbf x\mathbf v^T-\mathbf v\mathbf x^T)$, and $\mathrm{STF}(A)=(A+A^T)/2-\mathbf 1\,\mathrm{tr}(A)/3$. Define the spatial tensor, vector-potential gradient and scalar-potential gradient by

$$
\begin{aligned}
 H&=\tfrac{22}{15}U^2\mathrm{STF}(\Omega Q_5),
 &H_1^{\rm spin}&=\tfrac{22}{15}U^2\mathrm{STF}(\Omega Q_6),\\
 Z&=U^2(4Q_6\Omega-\Omega Q_6)/9,
 &Z_1&=U^2(4Q_7\Omega-\Omega Q_7)/9,\\
 \mathbf g&=\tfrac{8}{45}U^2\mathrm{STF}(Q_7\Omega)\mathbf x .
\end{aligned}
$$

Here $H_1^{\rm spin}$ and $Z_1$ denote the time derivatives of the metric coefficients evaluated in these units. The homogeneous metric gives $-\mathbf g/4-Z_1\mathbf x-(Z-Z^T)\mathbf v+H_1^{\rm spin}\mathbf v$. Its coupling to the Newtonian potential supplies a further $-3U\mathbf x(\mathbf x\cdot H\mathbf x)/2$. It follows by solving the mixed Poisson equation with $\nabla^2|\mathbf X-\mathbf y_A|=2/|\mathbf X-\mathbf y_A|$ and evaluating the geodesic at each body. Terms proportional to $H\mathbf n$ cancel between the gradient and inverse-metric contributions. The sum of this mixed term, the homogeneous geodesic and the displayed antisymmetric rotation equals the complete SH failed tail. Subtracting the BT failed-tail row gives $\delta\mathbf f_{\rm spin}$ used below.

The assignments are

$$
\begin{aligned}
 \mathbf f_{\rm FT}^{\rm SH}&=\mathbf f_{\rm FT}+\delta\mathbf f_{\rm spin},\\
 \mathbf f_{\rm M}^{\rm SH}&=\mathbf f_{\rm M}+\mathbf B-\delta\mathbf f_{\rm spin},\\
 \mathbf f_{\rm RR2}^{\rm SH}&=\mathbf f_{\rm RR2}-\mathcal C(\mathbf f_{\rm BT,5},\boldsymbol\sigma)+\mathbf T .
\end{aligned}
$$

The spatial part $\boldsymbol\sigma$ occurs in the last composition because $\mathbf T$ already accounts for the canonical-to-source time transformation. The spin change cancels in the sum of the first two rows. The explicit grade-ten RR-square coefficient and the second-order *trajectory response* obtained by integrating the grade-five force enter different parts of the perturbation expansion. A second explicit copy of that trajectory response would alter the result. [STF construction and force transport](matching/nonlinear.py) · [Henry and Larrouturou, Eqs. (3.9)–(3.12)](https://arxiv.org/abs/2307.05860v3)

For example, at a turning point $s=0$ the three accelerations are radial. Write each one as $\nu^2 U^3\mathbf n\, (aU^3+bU^2w+dUw^2+ew^3)/(r c^{10})$. The parameter $w$ can take its actual eccentric-orbit value.

| SH contribution at $s=0$ | $a$ | $b$ | $d$ | $e$ |
|---|---:|---:|---:|---:|
| Failed tail | $0$ | $-2216/45$ | $1792/9$ | $-904/5$ |
| Memory | $-1004/21$ | $-26126/105$ | $106744/105$ | $-26794/35$ |
| Reaction square | $14576/225$ | $23464/225$ | $-47632/75$ | $2688/5$ |

From the expressions directory, run `python matching/nonlinear.py` to reproduce the transformation with SymPy. The calculation builds the STF tensors by Newtonian material differentiation, transports all three BT coefficient pairs, and subtracts the complete SH coefficient rows. Both force components are compared as polynomials in $U,s,w,\nu$ for each sector.

All three reduced local polynomials start at $G^3$ at fixed phase-space state. The label “quadratic” on a radiative interaction counts radiative moments or insertions and need not equal the PM order of the reduced orbital force. Memory also produces a hereditary shear in the angular momentum carried to infinity. For the leading quadrupole in radiative-moment units, $\dot H_{ij}=-2G I^{(3)}_{a\langle i}I^{(3)}_{j\rangle a}/(7c^5)$. Its initial value belongs to the past. The shear crossed with instantaneous emission can contribute to angular momentum even when its derivative is locally small. [Full nonlinear polynomials](../src/eccpn/generated/radiative_reaction_5pn.py) · [Multipoles and radiation](multipoles-and-radiation.md)

## The second post-Minkowskian slice and the complete local force

There is an independent constraint on the SH radiation field before the higher powers of $G$ are matched. At second PM order the two-body coordinate accelerations are available as a function of the relative speed in the incoming rest frame of each body. Free straight worldlines suffice *inside an already $G^2$ field* because the first deflection raises the PM order. Transform both accelerations to the same inertial center-of-mass frame, evaluate them at simultaneous events, subtract, and expand the resulting speed dependence through $c^{-11}$. This gives an entire slice at **absolute 5.5PN**. The three even-grade 5PN polynomials above and this odd-grade 2PM term have different orders, parity and physical origins. [Bini, Damour and Geralico, Eqs. (83)–(86) and Tables IV–V](https://arxiv.org/abs/2408.17193v1) · [2PM coefficients](../src/eccpn/generated/harmonic_2pm_rr.py)

In the notation of this chapter the result is

$$
 \mathbf a_{11,G^2}=\frac{\nu U^2}{rc^{11}}
 \sum_{j=0}^{4}s^{8-2j}w^j\left(a_j s\,\mathbf n+b_j\mathbf v\right).
$$

| $j$ | $a_j$ | $b_j$ |
|---:|---|---|
| 0 | $66(-21\nu^2+6\nu-10)$ | $9(105\nu^2+14\nu+143/2)$ |
| 1 | $9(14\nu^3+2485\nu^2-318\nu+563)/4$ | $-7(2\nu^3+2349\nu^2+804\nu+551)/4$ |
| 2 | $(-714\nu^3-29359\nu^2+4468\nu-3588)/4$ | $3(210\nu^3+54969\nu^2+14474\nu+3000)/28$ |
| 3 | $(29106\nu^3+269919\nu^2-68918\nu+26242)/84$ | $(-21546\nu^3-1244349\nu^2-118912\nu+4366)/420$ |
| 4 | $(-921690\nu^3-593307\nu^2+352264\nu-162867)/4620$ | $(447678\nu^3+3400551\nu^2-85646\nu-67055)/13860$ |

At a turning point this slice reduces to $\nu U^2 b_4 w^4\mathbf v/(r c^{11})$. The other PM orders can remain important there. In the bound PN regime $w\sim U$ they have the same virial order as the displayed term. In the matched force this slice is already part of the full local SH polynomial. The separate evaluator `harmonic_2pm_5p5pn` can be used for a comparison at fixed state. [Local force](../src/eccpn/local_force.py) · [Coefficient atlas](coefficient-atlas.md)

The full local polynomial is $\mathbf a_{11,\mathrm{poly}}=(A\mathbf n+B\mathbf v)/(r c^{11})$, with $A,B$ depending on $U,s,w,\nu,\ln(r/r_0)$. Obtaining it from the seven tree covectors requires the conservative inverse inertia, lower-order force substitutions, mass and coordinate conversion, and matching of the remaining finite and logarithmic SH displacements. In particular the variation of an acceleration-squared term in the conservative action couples to the leading reaction. A change of the grade-eleven position by $\boldsymbol\xi_{11}$ changes the force by $\mathcal J_N\boldsymbol\xi_{11}$ and the physical velocity by $D_0\boldsymbol\xi_{11}$. The induced changes to the Newtonian charges are

$$
 \delta E_N=\mu[\mathbf v\cdot D_0\boldsymbol\xi_{11}+
               (Gm/r^2)\mathbf n\cdot\boldsymbol\xi_{11}],\quad
 \delta\mathbf J_N=\mu[\boldsymbol\xi_{11}\times\mathbf v+
                         \mathbf x\times D_0\boldsymbol\xi_{11}].
$$

The local Schott charges absorb the opposite change. This explains how force balance alone can admit several coordinate representatives and why field matching supplies additional information. The coefficient atlas gives the local vector used in the public branch, while the harmonic matching chapter derives the finite coefficients and length dependence. [Matched local chart](../src/eccpn/local_reaction_chart.py) · [Harmonic matching](harmonic-matching.md) · [Coefficient atlas](coefficient-atlas.md)

## Momentum carried away and the moving center of mass

In the outward convention, evolve two physical accumulated momenta and one center-of-mass integral,

$$
 \dot{\boldsymbol\Pi}_7=\boldsymbol{\mathcal F}_{P,7},\qquad
 \dot{\boldsymbol\Pi}_9=\boldsymbol{\mathcal F}_{P,9},\qquad
 \dot{\boldsymbol\Gamma}=\boldsymbol\Pi_7+\boldsymbol\Pi_9+
                         \boldsymbol{\mathcal F}_{G,7}+\boldsymbol{\mathcal F}_{G,9}.
$$

Each suffix includes its indicated factor $c^{-g}$. The vectors at the join are inherited from the specified history. For instance, the leading momentum flux is

$$
 \boldsymbol{\mathcal F}_{P,7}=\frac{m\Delta\nu^2 U^3}{r c^7}
 \left[s\mathbf n\left(\frac{32}{35}U-\frac{24}{7}s^2+\frac{88}{21}w\right)
 +\mathbf v\left(-\frac{64}{105}U+\frac{304}{105}s^2-\frac{80}{21}w\right)\right].
$$

Put $P_n=\mathbf n\cdot\mathbf P$ and $P_v=\mathbf v\cdot\mathbf P$. The leading boost acceleration is the linear function

$$
 \mathbf C_9(\mathbf P)=\frac{G\Delta}{r^2c^2}
        [2P_v\mathbf n+P_n\mathbf v] .
$$

At grade nine its argument is $\boldsymbol\Pi_7+\boldsymbol{\mathcal F}_{G,7}$. The two inherited grade-eleven terms are $\mathbf C_9(\boldsymbol\Pi_9)+\mathbf C_{11}(\boldsymbol\Pi_7)$. With $P_n,P_v$ now evaluated from $\boldsymbol\Pi_7$,

$$
\begin{aligned}
 \mathbf C_{11}(\boldsymbol\Pi_7)={}&\frac{G\Delta}{r^2c^4}\bigg\{
 \mathbf n\left[\tfrac32\nu s P_n(3w-5s^2)+
       P_v(3\nu s^2-4\nu w-U(8-\nu))\right]\\
 &+\mathbf v\left[P_n\left(\tfrac92\nu s^2+(2-\nu)(w/2-2U)\right)
 -(4+\nu)s P_v\right]\bigg\}.
\end{aligned}
$$

Local flux terms from the boost, including the time dependence of the center velocity, are already contained in the matched static polynomial at grade eleven. Adding the full center acceleration to it would repeat them. With exchanged masses all outward momentum and center-flux vectors reverse at fixed relative-axis convention, while the prefactor reverses too. The inherited-force contribution vanishes for equal-mass, recoil-symmetric incoming data. A source with zero instantaneous momentum flux can still have nonzero $\boldsymbol\Pi$ from earlier asymmetric emission. [Blanchet and Faye, center-of-mass balance](https://arxiv.org/abs/1811.08966) · [Bini et al., Eqs. (2.10), (5.17), (5.32)](https://arxiv.org/abs/2611.12093) · [Recoil assembly](../src/eccpn/recoil.py)

## From a physical past to a measured residual

The normal evolution interface accepts `PhasingAccuracy(LocalReactionChart.matched_sh())`. The six optional sectors in this choice are `ordinary_tail_5pn`, `failed_tail`, `memory`, `reaction_square`, `local_5p5pn` and `tail_of_tail_5p5pn`. Selecting an empty tuple retains the leading causal 4PN tail and local plus recoil physics through 4.5PN. A physical comparison starts each configuration from the same specified SH incoming data. Each is then free to develop its own trajectory and hence its own later history. To compare kernels alone, evaluate them on one prescribed history.

For a zero-energy parabolic encounter in units $G=m=c=1$, the following inputs select the full matched branch. The cutoff separates the asymptotic incoming solution from the numerical panels. The remote branch supplies the field before that time.

```python
from eccpn import Binary, LocalReactionChart, PhasingAccuracy, evolve
from eccpn.incoming import ParabolicOrbit

binary = Binary(0.75, 0.25)
past = ParabolicOrbit(
    pericenter_distance=32.0,
    pericenter_direction=(1.0, 0.0, 0.0),
    transverse_direction=(0.0, 1.0, 0.0),
    cutoff=-200000.0,
    asymptotic_order=4,
    harmonic_scale=1.0,
    second_harmonic_scale=1.0,
)
accuracy = PhasingAccuracy(LocalReactionChart.matched_sh())
trajectory = evolve(binary, None, past, (past.cutoff, 120.0), accuracy)
position, velocity = trajectory.state(0.0)
```

Time zero in this example labels the asymptotic incoming convention. The physical readout at $t=0$ is approximately $\mathbf x=(28.700813,4.177555,0)$, $\mathbf v=(-0.0379174,0.2410189,0)$ in the stated units. With these parameters the matched calculation finds pericenter at approximately $t=3.066\,Gm/c^3$. The SH pericenter can be located independently from $\mathbf x\cdot\mathbf v=0$. Hyperbolic incoming data specify the nonzero energy at infinity. An explicitly finite preparation instead supplies the emitter trajectory, formation epoch and ADM mass correction, with any required angular momentum and early shear for waveform extraction. The ordinary and cubic kernels use that same history. The matched branch fixes equal harmonic and multipolar infrared lengths and the cut $2r_0/c$ for the cubic field. The ordinary subtraction time is a separate argument, and the radiative reference time belongs to the waveform definition. A restart carries the accepted history, coordinate convention, recoil and integration state across its join. [Incoming orbits](../src/eccpn/incoming.py) · [Finite preparation](../src/eccpn/finite_phasing.py) · [Restart](../src/eccpn/phasing_restart.py)

The local balance test expands the actual force, mechanical charges, Schott charges and independent outgoing flux through grade eleven at each source event. It also differentiates the recoil projections, including the rotation of $\mathbf n$ and the derivative of $\boldsymbol\Pi$. Ordinary-tail tests vary the emitting and receiving STF tensors independently. The cubic check pairs the same incoming source with the original SH metric, the compact displacement and the ordinary-tail square in the flux. Solving for admissible local Schott polynomials proves existence for a specified force. The independent near-zone and worldline matching selects the SH representative.

An end-to-end test can keep the finite-strength trajectory intact and measure $\dot E_{\rm mech}+\dot E_S+\Phi_E$ and $\dot{\mathbf J}_{\rm mech}+\dot{\mathbf J}_S+\boldsymbol\Phi_J$ on the same absolute cuts. For a $3:1$ parabolic encounter with incoming Newtonian pericenter $2048\,Gm/c^2$, a 65-cut pericenter window gave signed integrated energy and axial angular-momentum residuals of $9.39\times10^{-9}$ and $8.52\times10^{-9}$ of their respective outward integrals. The largest absolute pointwise ratios to the contemporaneous outward fluxes were $5.57\times10^{-8}$ and $3.87\times10^{-8}$. Here the mechanical rates subtract the drift of the truncated conservative charges under the purely conservative flow, and the local Schott rates use the actual orbit tangent. At incoming pericenter $32\,Gm/c^2$ the corresponding signed integrated fractions were $5.20\times10^{-3}$ and $5.77\times10^{-3}$. The size of a finite-strength residual depends on field strength, history, cancellation and terms beyond the controlled truncation. A PN-order identification additionally requires the fixed-order and same-history tests above. [Dynamics and phase](dynamics-and-phase.md)
