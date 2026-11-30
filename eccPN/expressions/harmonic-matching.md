# Matching the local 5.5PN reaction to standard harmonic worldlines

Balance determines the energy and angular momentum lost to infinity. A displacement of both the mechanical variables and their near-zone field charges can leave those losses invariant while changing the instantaneous acceleration on an eccentric orbit. This chapter fixes the corresponding displacement by comparing a radiation-reaction action with the two-body metric at the same harmonic time. The exterior polar solution fixes the returning wave sourced by the mass quadrupole. The two particle neighborhoods fix finite source and clock terms that survive the subtraction of dimensional poles. The comparison also requires an acceleration-dependent part of the conservative action whose value and first variation vanish on an unperturbed Newtonian orbit.

## 1. Relative coordinates and result

Let $m=m_1+m_2$, $X_A=m_A/m$, $\mu=mX_1X_2$, $\nu=\mu/m$ and $\Delta=X_1-X_2$. For the relative worldline define $\mathbf x=\mathbf y_1-\mathbf y_2$, $r=|\mathbf x|$, $\mathbf n=\mathbf x/r$, $\mathbf v=d\mathbf x/dt$, $u=Gm/r$, $s=\mathbf n\cdot\mathbf v$ and $w=\mathbf v^2$. The assumptions are nonspinning point masses, dimensional regularization, an isolated retarded field, and a nonrelativistic near zone. All formulas below keep terms linear in the dissipative perturbation. The calculation retains $s$ and $w$ as independent variables. The three arbitrary lengths associated with the two harmonic worldlines and the multipolar infrared subtraction take one common value $\ell$. Write $L=\ln(r/\ell)$. The origin of the radiative retarded-time logarithm is a separate convention.

The zero of the local family includes the established 2.5PN, 3.5PN and 4.5PN transformations and the conversion linear in $\nu$ between the minimally subtracted source and the shell representative. Relative to that zero, the additional 5.5PN position is

$$
 \frac{\boldsymbol\xi}{r}=\frac{\nu^2}{c^{11}}
             \sum_{i=1}^6(F_i+L\,K_i)\,\mathbf b_i .
$$

The displacement has the sign for which the acceleration in the matched chart increases by $\mathcal J_N\boldsymbol\xi$, with $\mathcal J_N q=\ddot q-(q\cdot\nabla)\mathbf a_N$ and $\mathbf a_N=-u\mathbf n/r$. Dots here use Newtonian motion. This sign includes the evaluation of the original force at the transformed position.

| Component | $\mathbf b_i$ | $F_i$ | $K_i$ |
|---|---|---:|---:|
| $f_{40}$ | $u^4s^3\mathbf n$ | $-16278838/24255+189\pi^2/8$ | $400$ |
| $f_{41}$ | $u^4sw\mathbf n$ | $9923948/72765-111\pi^2/10$ | $-544/5$ |
| $f_{50}$ | $u^5s\mathbf n$ | $1831859/311850+1463\pi^2/120$ | $-152/3$ |
| $g_{40}$ | $u^4s^2\mathbf v$ | $777879383/1455300-591\pi^2/16$ | $-144$ |
| $g_{41}$ | $u^4w\mathbf v$ | $895819523/4365900+1149\pi^2/80$ | $64/15$ |
| $g_{50}$ | $u^5\mathbf v$ | $-16576141/311850-9863\pi^2/480$ | $304/5$ |

These twelve numbers specify the remaining quadratic-in-$\nu$ contact in the instantaneous sector. Evaluation of a trajectory also uses the lower-order acceleration, inherited center-of-mass momentum and retarded source histories. The scale derivative in the table is taken at fixed event with respect to $L$. Varying $\ln\ell$ at fixed $r$ reverses its sign.

## 2. Exterior quadrupole and returning coordinate field

Consider the quadrupolar perturbation of Schwarzschild–Tangherlini in $d=3+\epsilon$ spatial dimensions. Use areal radius $R$, sphere dimension $N=d-1$, $h=d-2$, mass parameter $M_d$, $z=2M_d/R^h$, $f=1-z$, and positive Laplace frequency $p=ck$. The mass quadrupole propagates as an even-parity gravitational perturbation. A component of the coordinate change satisfies a scalar wave equation driven by this perturbation. Treating both as homogeneous scalar waves loses the finite returning field. For either homogeneous tortoise master $\Phi$ the radial equation is

$$
 f^2R^2\Phi''+hzfR\Phi'-(R^2V+k^2R^2)\Phi=0.
$$

Set $a=\ell_{\rm ang}(\ell_{\rm ang}+h)$, $m_\ell=a-N$, $H=m_\ell+N(N+1)z/2$. The scalar potential is $R^2V_s=f[a+N(N-2)f/4+Nhz/2]$. The gravitational potential is $R^2V_P=fQ/(16H^2)$ with
$$
\begin{aligned}
 Q={}&16m_\ell^3+4N(N+2)m_\ell^2
 -12N[(N-4)m_\ell+N(N+1)(N-2)]m_\ell z\\
 &+N(N+1)[4(2N^2-3N+4)m_\ell+N(N-2)(N-4)(N+1)]z^2
 +N^4(N+1)^2z^3 .
\end{aligned}
$$
This choice specializes to the Zerilli potential for $d=3,\ell_{\rm ang}=2$. [Kodama and Ishibashi, master equations](https://arxiv.org/abs/hep-th/0305147)

Expand the regular leg in $k^{2j}(2M_d)^b R^{t+2j-bh}A_{jb}$, $t=\ell_{\rm ang}+N/2$. The decaying leg has $t=1-\ell_{\rm ang}-N/2$. Let $v_i=[z^i]R^2V$, $q=t+2j-bh$, $C_1(t)=-2t(t-1)+ht$, $C_2(t)=t(t-1)-ht$. Through $b=2$ the recurrence starts with $A_{00}=1$ and zero entries at negative indices,

$$
 [q(q-1)-v_0]A_{jb}
   = A_{j-1,b}
     -\sum_{i=1}^b[C_i(q+ih)-v_i]A_{j,b-i}.
$$

At $j=1,b=2$ the coefficient in units of $k^2M_d^2R^{-2\epsilon}$ is $4A_{12}$. It is $-19/(15\epsilon)-218/225$ on the regular scalar dipole and $-107/(105\epsilon)+2731/9800$ on the regular gravitational quadrupole, through finite order. Expanding $R^{-2\epsilon}$ gives logarithmic slopes $38/15$ and $214/105$. The decaying gravitational master also drives the harmonic-coordinate equation. Its inhomogeneous decaying dipole has coefficient $13/(21\epsilon)-11821/3528$ for a unit leading gravitational master in areal radius.

The mixed equation follows by varying the harmonic condition on the background coordinates $\rho(R)N^i$. With $\chi=R^{N/2}\delta X$ its master source in geometric units is $fR^{-N/2}\partial_R[R^2 f\rho'Y]+p^2R^{2-N/2}\rho'\widetilde Z$. Here $Y,\widetilde Z$ are the scalar-type metric reconstruction functions for a given $\Phi$. Eliminating $\Phi''$ yields an operator $A(R)\Phi/R+C(R)\partial_R\Phi+E(R)k^2 R\Phi$. The adjoint with measure $dR/f$ includes the derivative $-f\partial_R(C/f)$. The supplied radial calculation generates all three multipliers, solves the inhomogeneous dipole recurrence, and converts it from areal to harmonic radius. Run `python matching/polar.py` from this chapter's directory to print the two regular legs, the mixed decaying areal coefficient and the returned residue and finite part at $\ln(\rho/r_d)=0$. [Exterior radial reconstruction](matching/polar.py)

To normalize this wave to a two-body source, fix the static angular metric by the Newtonian STF mass quadrupole $I_{ij}$. Here STF denotes the symmetric trace-free part. For a field direction $N^i$, write $I_{NN}=I_{ij}N^iN^j$. The decaying master has amplitude $N(N+1)M_d I_{NN}/(2m)$. The angular dipole part of $N^i I_{NN}$ is $2I_{ij}N^j/(N+3)$. Converting to the harmonic field-point radius $\rho$ gives an equivalent source residue $+13/35$ in units of $(Gm)^2 I_{ij}^{(2)}$ with powers of $c$ stripped. The two-body bare source has residue $-13/35$ in precisely these units. The dimensionally continued particular solution has finite coefficient $-26\ln(\rho/r_d)/35-3781/7350$. The exterior standard-harmonic metric has $-26\ln(\rho/r_d)/35-1137/490$ at the same field point, where $r_d$ denotes the dimensional subtraction length in this comparison. Matching the irregular and regular bases gives the physical returning coefficient $13/(35\epsilon)+6637/3675$. The pole must multiply the same $d$-dimensional STF projector, orbital derivative and retarded kernel at emission and reception. Taking $d=3$ separately at either end alters the finite answer.

There are independent amplitude and timing tests for this normalization. In geometric units, the physical decaying Zerilli amplitude is $A/(3GI)=1+107077(Mp)^2/9800+O((Mp)^3)$, with $M$ the geometric mass. For the spatial orbital dipole of the coordinate transformation, the coefficient of $Gp^3 I_{ij}N^j\rho\,(Mp)^2$ is
$$
 \frac{38}{15}\ln(\rho/r_0)+\frac{76}{15}[\gamma_E+\ln(2pr_0)]
     -\frac{4\pi^2}{3}-\frac{1846}{315}.
$$
The regular spatial orbital octupole and temporal component have coefficients $1/10$ and $1/18$ in their respective regular-wave normalizations. The physical energy-flux transfer fixes the wave coefficient $116761/14700-4\pi^2/3$.

For use in the equation of motion let $C=G^3m^2/c^{11}$ and $H_j[A](t)=-\int_{-\infty}^{t}\ln[(t-t')/(2r_0/c)]A^{(j+1)}(t')\,dt'$. In the harmonic metric of Eq. (5.10) of Blanchet, Faye and Whiting, the STF history contributes
$$
 C\left\{-\frac{856}{525}H_7[I]\mathbf x+
              \frac{76}{15}\mathcal J_N\big(H_5[I]\mathbf x\big)\right\}.
$$
Matrix-vector multiplication means contraction of one quadrupole index. The scalar clock adds $+(88/9)\mu C H_4[r^2]\mathbf v$ to the position. Its force is $+(88/9)\mu C(H_6[r^2]\mathbf v+2H_5[r^2]\mathbf a_N)$. The finite transfer still to be added to the instantaneous result is $-(2/5)C(116761/14700-4\pi^2/3) I^{(7)}\mathbf x$. The finite contact $C(-76/35-4\pi^2/3)\mathcal J_N(I^{(5)}\mathbf x)$ has already entered the matched local field. Adding it twice changes the pointwise force and both mechanical charges. The ordinary tail uses the separate published leading harmonic force and its paired local term. An additional inverse 4PN spatial and time transformation produced pointwise relative errors from $0.609$ to $1.991$ in the time-odd force at four phases of a Newtonian orbit with eccentricity $0.27$. A circular average cannot detect this error. [Harmonic cubic metric, Eqs. (5.10)–(5.13)](https://arxiv.org/abs/1312.2975) · [Ordinary-tail equations in harmonic coordinates](https://arxiv.org/abs/1711.00283) · [Direct harmonic radiation reaction](https://arxiv.org/abs/2601.06743)

## 3. Two-center source and its finite part

The exterior solution fixes the wave boundary condition. To determine what excites it at finite mass ratio, evaluate the mass, current and gauge moments of the two-body harmonic source $\tau^{\mu\nu}$, which includes matter and gravitational stresses. The relaxed equation is $\Box h^{\mu\nu}=16\pi G_d\tau^{\mu\nu}/c^4$ for the gothic perturbation with $\partial_\nu h^{\mu\nu}=0$. Apply the infrared finite part at fixed $d$, combine compact terms, ordinary two-center integrals and local worldtube contributions, then expand at $\epsilon=0$. In spatial integrals let $\mathbf X$ denote the field position, $\rho_A=|\mathbf X-\mathbf y_A|$, and $R=|\mathbf X|$. The distributional contact in
$$
 \partial_{ij}\rho_A^{-1}
   =\operatorname{Pf}\frac{3N_{Ai}N_{Aj}-\delta_{ij}}{\rho_A^3}
      -\frac{4\pi}{3}\delta_{ij}\delta_A
$$
enters even when two exterior fields agree everywhere away from the particles. The bare subtraction logarithm below is $L_d=\ln(\sqrt{4\pi e^{\gamma_E}}\,r/\ell_0)$, where $\ell_0$ is the dimensional length. The cancellation of the bare scales precedes the choice of $\ell$ in Section 1.

The two-center volume integrations can be continued independently along two regulator directions. For the elementary factors in three dimensions the Riesz integral is
$$
 \int d^3X\,\rho_1^\alpha\rho_2^\beta =
 \pi^{3/2}r^{\alpha+\beta+3}
 \frac{\Gamma((\alpha+3)/2)\Gamma((\beta+3)/2)\Gamma(-(\alpha+\beta+3)/2)}
 {\Gamma(-\alpha/2)\Gamma(-\beta/2)\Gamma((\alpha+\beta+6)/2)} .
$$
This relation is initially an equality in the common convergence strip and then a meromorphic identity. Tensor contractions reduce using $2r\rho_1\,\mathbf N_1\cdot\mathbf n=\rho_2^2-\rho_1^2-r^2$ when $\mathbf N_1$ points from body 1 to the field point. Exponent shifts in directions $(1,2)$ and $(3,1)$ give the same finite source after local terms have been added. Individual radial integrals may have direction-dependent finite parts. The logarithmic two-center potential also requires integrals containing $\rho_1+\rho_2+r$.

As a concrete projection, denote the scalar gauge-source moment by $X$ and the rank-two STF gauge-source moment by $Y_{ij}$. Strip $m\nu^2r^2u^2/c^4$ from their two-gravitational-power velocity terms. The result of the two-center stress and current integrals is
$$
\begin{aligned}
 X &= -1583s^2/560+37031w/15120,\\
 Y_{ij}&=\frac{-56717s^2+143293w}{11088}n_{\langle i}n_{j\rangle}
     -\frac{40219s}{2772}n_{\langle i}v_{j\rangle}
     +\frac{2638}{385}v_{\langle i}v_{j\rangle}.
\end{aligned}
$$
For $X$, direct use of the vector conservation law changes the ordinary three-dimensional integral by $+s^2/2$ relative to the spatial-stress form. The time derivative of the moving worldtube contributes $-s^2/2$. The four coefficients of $Y_{ij}$ can be measured with general planar velocities before specializing the orbit. Integrating only a radial orbit identifies fewer tensor components. [Harmonic gauge-moment definitions and source stresses](https://arxiv.org/abs/2601.06743)

For the bare static terms strip $m\nu^2r^2u^3/c^4$; $Y$ denotes the coefficient of $n_{\langle i}n_{j\rangle}$. Here the static projection is evaluated at an event of zero velocity. Particle accelerations still enter the differentiated moments.
$$
 X=-\frac1{3\epsilon}+L_d-\frac{15383}{7560}-\frac{7\pi^2}{192},
 \qquad
 Y=-\frac2{\epsilon}+6L_d+\frac{539\pi^2-89160}{4928}.
$$
For example, integration of the vector conservation law with weight $R^2X_i$ gives the instantaneous part
$$
 \frac{X_{k=0}}{C_X}
 =\tfrac12 D_t\int R^2X_i j_i\,d^dX
 -\left(\tfrac12+\tfrac1d\right)\int R^2\tau^{kk}\,d^dX,\qquad
 C_X=\frac1{2(d-1)(d+2)} ,
$$
where $j_i$ is the mass current. The two ordinary integrals, with $D_t$ taken on the first, give $-493/6$ and $-25/6+7\pi^2/8$ in the stripped static normalization. The current and spatial-stress evaluations differ by $+3/20$ in their ordinary finite parts. Their local terms are $-5/12$ and $-4/15$ at identical residue $-1/3$. For $Y$ the ordinary current difference is $-18/5$, the two local terms are $4/3$ and $-34/15$, and both residues are $-2$. These comparisons test the finite normalization at the excised particles.

The time-coordinate monopole $W$ is particularly sensitive to the trace. For its unretarded current, integration of $\partial_\nu\tau^{0\nu}=0$ gives $W_{c0}=D_t\int R^2\tau^{00}/c^2\,d^dX/(2d)$, including the regulated boundary terms. Adding the retarded current samples and the derivative of $X$ gives, in units of $m\nu^2 r u^3s/c^6$,
$$
 W_{\rm stat}=-\frac{2}{9\epsilon}+\frac{2}{3}L_d+
                \frac{-5416136+297675\pi^2}{181440}.
$$
An earlier direct-current evaluation differed from this answer by a pole as well as a rational finite part. The energy-based value minus that current value is $-1/(9\epsilon)+L_d/3+131/18$. Changing only the finite part by $+131/18$ moves $(g_{40},g_{41},g_{50})$ by $(-262/3,262/9,-262/9)$. Flux balance supplies no measurement of this shift.

An STF quadrupole test also misses an isotropic source improvement $H_A\nabla^2\delta_A$. The local dimensions allow $H_A=G^2m_A^3(\alpha u_A+\beta v_A^2)/c^6$, with $u_A$ the companion potential. At the two centers the relevant mass sums are $\sum_A X_A^3X_B=\nu-2\nu^2$ and $\sum_A X_A^3X_B^2=\nu^2$, with $B\ne A$. A difference of the size above would require $\alpha-\beta=131/36$. A weight equal to $z_\perp^2$ near the particle, with $z_\perp$ normal to the orbital plane, has $\nabla^2 z_\perp^2=2$. Its weak integral on the boosted, externally redshifted cubic Schwarzschild–Tangherlini field exists in the strip $0<h<1$. Analytic continuation from that strip fixes the integral on the worldtube and removes the candidate improvement. A second test keeps the separation and speed fixed and compares radial and transverse motion. The published 3PN STF moment and its explicit retardation terms give a difference $-23$ in the bare $zz$ projection. The full trace-sensitive scalar integrals at the two events are $169/30$ and $-199/20$. Together with the spatial stress trace difference $223/4$, these imply an energy trace difference $60$. This tests the anisotropic clock direction that vanishes in head-on motion. Both routes use the harmonic spatial stress. The location of the finite discrepancy inside the older noncompact current was never uniquely assigned to one tensor term. The trace-sensitive worldtube and pole cancellation fix which source enters the force. [General-orbit 3PN mass quadrupole](https://arxiv.org/abs/1204.1043) · [Dimensional regularization of the source quadrupole](https://arxiv.org/abs/gr-qc/0503044)

The regular waves incident on both particles require a further receiver calculation. For a harmonic polynomial $P$, an explicit inverse is $\nabla^{-2}[P(\mathbf z)/|\mathbf z-\mathbf y|]=|\mathbf z-\mathbf y|\int_0^1P(\mathbf y+t(\mathbf z-\mathbf y))\,dt/2$, with the regular solution selected by matching. This gives a second calculation of the two-center clock and spatial mass-quadrupole waves, the mass octupole and the current quadrupole. Their summed quadratic-mass displacement in the six-column basis, projected on the $u^4,u^5$ terms, is $(-120,-12164/45,-5608/45,11098/45,6662/135,1274/27)$. A spatially uniform dipole at emission also develops a relative displacement on propagation in the Newtonian field. For a spatial gauge vector $\xi^i$ constant in space, the leading correction satisfies $\nabla^2\psi^i=4U_N\partial_t^2\xi^i/c^4$. One must evaluate its solution at *both* particles. Finally the center-of-momentum boost $\mathbf b$ changes the relative worldline at common time by $-\Delta r(\mathbf n\cdot\mathbf b)\mathbf v/c^2$. These last two terms vanish at equal masses and have nonzero coefficients when expanded in powers of $\nu$.

## 4. The sign of the generalized action

The generalized harmonic Lagrangian contains an acceleration-squared term with two powers of $G$. Let $\mathbf e=\ddot{\mathbf x}-\mathbf a_N$. This term is quadratic in a defect of the Newtonian equations and is often removed in a conservative calculation. Radiation reaction first gives $\mathbf e$ a value of order $c^{-5}$. Varying the 3PN action with respect to the independent coordinate accelerations before order reduction therefore makes this term contribute to the 5.5PN force.

The ordered diagrams in Fig. 3 of Foffa and Sturani yield the interaction potential $V$. The interaction in the Lagrangian is $-V$. Two low-order checks fix the convention. Expanding the test-mass Lagrangian $-m_{\rm t}\sqrt{1-v^2-2U(1+v^2)}$ at a transverse event in a static weak Schwarzschild field gives $+11m_{\rm t}Uv^6/16$, in geometric units. The potential diagrams give $-11/16$ for this coefficient. Two ordered jerk–jerk coefficients $23/288$ and $-1/96$ likewise appear with opposite signs in the independently published generalized Lagrangian. [Potential diagram conventions](https://arxiv.org/abs/1104.1122v3) · [Generalized Lagrangian, Eq. (22)](https://arxiv.org/abs/1206.7087) · [Near-zone bare Lagrangian, Eq. (3.4)](https://arxiv.org/abs/1903.05118)

For an ordered pair $A,B$, set $\mathbf e_A=X_B\mathbf e$, $\mathbf e_B=-X_A\mathbf e$, $T=\mathbf e_A\cdot\mathbf e_B$, $S=\mathbf e_A^2$, $h_A=\mathbf n\cdot\mathbf e_A$, $h_B=\mathbf n\cdot\mathbf e_B$, and $\lambda=\ln(r/L_0)$. Here $L_0$ is the dimensional length in the potential convention. In the normalization used below only seven diagrams have a nonzero quadratic projection.

| Fig. 3 diagram | Ordered projection of the potential |
|---:|---|
| 1 | $-T/8$ |
| 2 | $2T$ |
| 3 | $(4\lambda/3-8/9-2/(3\epsilon))T+(2\lambda/3-11/18-1/(3\epsilon))S-h_A^2/3+4h_Ah_B/3$ |
| 4 | $T/6+h_Ah_B/2$ |
| 6 | $-T/3-2S/3$ |
| 7 | $(-16\lambda+4+8/\epsilon)T$ |
| 9 | $(-8\lambda+8+4/\epsilon)S$ |

Multiply the table by $-X_A^2X_B$. To that ordered Lagrangian add the individual worldline counterterm
$$
 -\frac{11}{3}X_A^3X_B^2
 \left(\frac1\epsilon-2\ln\frac{r'_A}{L_0}-\frac{327}{1540}\right)\mathbf e^2.
$$
Add the exchanged image and divide by $(X_1X_2)^2$. With $\ln r'_0=X_1\ln r'_1+X_2\ln r'_2$, the bare isotropic coefficient is $11/(3\epsilon)-(22/3)\ln(r/L_0)-137/72$, and its counterterm is $-11/(3\epsilon)+(22/3)\ln(r'_0/L_0)+(11/3)(327/1540)$. The resulting quadratic Lagrangian at $r'_0=\ell$ is
$$
 \frac{L_{\rm dz}}{\mu\nu(Gm)^2/c^6}
    = A\,\mathbf e^2+D\,(\mathbf n\cdot\mathbf e)^2,\qquad
 A=-\frac{2833}{2520}-\frac{22}{3}L,\quad D=\frac{13}{6}.
$$
The independent-acceleration extension of the worldline shift here agrees with the one used at the two ends of the radiation action. A conservative on-shell worldline fixes only its value at $\mathbf e=0$. Adding $K(\mathbf x)\mathbf e$ to the extension changes the conservative pullback, the radiation receiver and the physical readout by $(-2,+1,+1)\mathcal J_N(K\mathbf a_{\rm RR})$ at linear order in reaction. Their sum vanishes even when $K$ varies along the orbit. [Point-particle position renormalization](https://arxiv.org/abs/gr-qc/0311052)

The Newtonian Euler derivative is $\mu(\mathbf a_N-\ddot{\mathbf x})$. For a Lagrangian addition $\mu\mathbf e^TH\mathbf e/2$, varying it first gives $+\mu\mathcal J_N(H\mathbf a_{\rm RR})$ when the leading Burke–Thorne acceleration $\mathbf a_{\rm RR}$ is inserted. In the same representative define its stripped value $\mathbf B= r c^5\mathbf a_{\rm RR}/\nu$. Then
$$
 \mathbf B=\frac85 u^2
 \left[s(18w-25s^2+2u/3)\mathbf n+(-6w+15s^2+2u)\mathbf v\right],
 \qquad
 \frac{c^{11}\boldsymbol\xi_H}{r\nu^2}
 =2u^2[A\mathbf B+D(\mathbf n\cdot\mathbf B)\mathbf n] .
$$
Inserting the potential with its unaltered sign passes the first-mass and far-zone flux checks. Correcting that single input changes the six finite coefficients by
$$
 (2596/63,\ 6456/175,\ 152056/4725,\ -11332/105,\ 22664/525,\ -22664/1575)
$$
and the six logarithmic coefficients by
$$
 (3520/3,\ -4224/5,\ -1408/45,\ -704,\ 1408/5,\ -1408/15).
$$
The comparison with the static test particle determines which of these two otherwise balanced forces represents the signed action.

## 5. Polynomial comparison at a common event

All remaining operations are rational polynomial algebra in $(u,s,w,L)$ and $\pi^2$. For a vector $r^p(f\mathbf n+g\mathbf v)$, write its Newtonian time derivative as $r^{p-1}\mathcal T_p(f,g)$ in the moving $(\mathbf n,\mathbf v)$ basis. Differentiating $r,u,s,w,L$ gives
$$
 \begin{split}
 \mathcal D_p f&=ps f-us\,\partial_u f+(w-s^2-u)\partial_s f
          -2su\,\partial_w f+s\,\partial_L f,\\
 \mathcal T_p(f,g)&=(\mathcal D_p f-sf-ug,\ \mathcal D_p g+f).
 \end{split}
$$
For the position pair $z=(f,g)$, the force pair $r\mathcal J_N[r(f\mathbf n+g\mathbf v)]$ is
$$
 Jz=\mathcal T_0\mathcal T_1 z+u\{z-3(f+sg)(1,0)\}.
$$
In particular $D_tL=s/r$ contributes to the *finite* rows of a logarithmic displacement. Treating $L$ as locally constant gives the wrong matching matrix and the wrong eccentric force.

The distributed polynomial table gives the two components of each field and action contribution *prior* to solving for the twelve coordinates. Each force entry includes $r$ and each position entry has been divided by $r$. Both have the common factor $\nu^2/c^{11}$ stripped. Their signs implement subtraction of the zero-parameter family from the physical force. This representation permits a fresh elimination without using the answer in Section 1. [Exact two-center sector polynomials](matching/two_body_sectors.json)

| Input in the table | Contribution to the comparison |
|---|---|
| `action_tree`, `balance_family_at_zero`, `lower_family_conversion` | Local radiation action, subtraction of the balance-family representative and conversion already assigned to the first mass power. The last input vanishes in this projection. |
| `lower_chart_5`, `lower_chart_7`, `lower_chart_9` | Promotion of the fixed lower-order coordinates, including their action on lower-order dynamics. |
| `source_euler`, `second_PN_inertia`, `third_PN_inertia_except_G2` | Off-shell source variation and the two orders of inverse inertia. The ordered $G^2$ quadratic term is supplied separately by Section 4. |
| `mass_dipole_schott`, `retarded_boost` | Local center-of-mass momentum correction and the force induced by the retarded boost. |
| `flat`, `outgoing_receiver` | Flat-space source with its finite regularization and the curvature/individual-worldline correction at reception. |
| `lower_wave_promotion`, `incident_polynomials` | Lower-order coordinate waves promoted to this order and the regular incident polynomial waves evaluated at both centers. |
| `Xi_wave_position`, `Noether_simultaneity_position` | Curvature propagation of the uniform dipole and the common-time correction from the boost momentum. |

Form the target $t=\sum{\rm force}+J(\sum{\rm position}+c^{11}\boldsymbol\xi_H/(r\nu^2))$. Terms at lower powers of $u$ present in the separate inputs cancel. This cancellation tests more of the force than projecting only onto the final six basis elements. The finite force rows are the coefficients of the following monomials in the stated order,
$$
\begin{aligned}
 \mathbf n:\ &u^4s^5,\ u^4s^3w,\ u^4sw^2,\ u^5s^3,\ u^5sw,\ u^6s,\\
 \mathbf v:\ &u^4s^4,\ u^4s^2w,\ u^4w^2,\ u^5s^2,\ u^5w,\ u^6 .
\end{aligned}
$$
Take the same rows with an additional $L$ for the log force. If $A_0$ contains the columns $J\mathbf b_i$ and $D_0$ the finite parts of $J(L\mathbf b_i)$, the system is
$$
 \begin{pmatrix} A_0&D_0\\0&A_0\end{pmatrix}
   \begin{pmatrix}F\\K\end{pmatrix}
    =\begin{pmatrix}t_{\rm fin}\\t_{\log}\end{pmatrix}.
$$
For readability the following table gives the two $12\times6$ blocks row by row. All twelve components of $t$ in each part can be obtained by polynomial addition and differentiation of the distributed inputs.

| Row | $A_0$ | $D_0$ |
|---:|---|---|
| 1 | $63,0,0,0,0,0$ | $-16,0,0,0,0,0$ |
| 2 | $-49,35,0,0,0,0$ | $7,-12,0,0,0,0$ |
| 3 | $6,-15,0,0,0,0$ | $0,3,0,0,0,0$ |
| 4 | $43,26,48,10,0,0$ | $-7,-4,-14,-2,0,0$ |
| 5 | $-12,5,-18,-4,6,0$ | $0,-3,3,0,-2,0$ |
| 6 | $6,6,14,4,4,8$ | $0,0,-3,0,0,-2$ |
| 7 | $-14,0,0,35,0,0$ | $2,0,0,-12,0,0$ |
| 8 | $6,-10,0,-25,15,0$ | $0,2,0,5,-8,0$ |
| 9 | $0,2,0,2,-3,0$ | $0,0,0,0,1,0$ |
| 10 | $-6,-4,-12,23,18,24$ | $0,0,2,-5,-4,-10$ |
| 11 | $0,-2,2,-4,1,-4$ | $0,0,0,0,-1,1$ |
| 12 | $0,0,-2,2,2,4$ | $0,0,0,0,0,-1$ |

From this chapter's directory, run the following with Python 3 and SymPy.

~~~sh
python matching/solve.py --matrix
~~~

The reconstruction evaluates both ordered images and cancels the counterterm poles symbolically. It then builds the target and the matrix independently. The output labels the sorted monomials by component and powers of $(u,s,w,L)$, gives the target, pivot rows and solution, and checks *every* row after elimination. The full matrix has 24 rows, rank 12, and zero residual over $\mathbb Q[\pi^2]$. The finite and log coefficients agree with the matched chart used by the integrator. [Standalone reconstruction](matching/solve.py)

The force that enters an orbit has contributions at other powers of $\nu$ as well. In the scalar table, `family_zero` gives the local family with all twelve coordinates set to zero, before the first-mass conversion. `first_mass` is the Jacobi response of the minimally subtracted position shift with the bare shell clock already removed. Write their sum as $P_0$ and let $z=\sum_i(F_i+LK_i)\mathbf b_i$ from Section 1. In the common numerator basis the final pair is $P_{\rm SH}=P_0+\nu^2Jz$. Multiplication by $1/(rc^{11})$ and contraction with $(\mathbf n,\mathbf v)$ gives the intrinsic acceleration. The inherited momenta supply their additional force at evaluation time. The following command reconstructs both final polynomials and checks every monomial against `matched_local`. The baseline and the first-mass terms are supplied inputs to this last algebraic check. [Intrinsic force components](tables/reaction.tsv) · [General-orbit assembly](matching/assemble.py)

~~~sh
python matching/assemble.py
~~~

## 6. What tests constrain the answer?

Equal-mass and first-order self-force comparisons probe different physics. At first mass order the angular modes and finite position/time transformations can be checked against perturbations of an exterior Schwarzschild spacetime at arbitrary radial velocity. At equal mass the unequal-center dipole and simultaneity terms vanish. The two finite-mass constructions do share a portion of the same two-center field. Given $P(\nu)=\nu f_1+\nu^2 f_2+\nu^3 f_3+\nu^4 f_4$, the combination $16P(1/4)$ contains $f_2$ with unit weight. A common alteration of $f_2$ consequently has rank zero in a test which subtracts this estimate from $[\nu^2]P$. A change $\nu^2(1-4\nu)\delta\boldsymbol\xi$ evades both endpoint measurements altogether. The all-mass calculation keeps separate particle masses, expands through eighth degree in $X_1$, and checks the neglected higher coefficients when reconstructing in $\nu=X_1(1-X_1)$. The remaining force at $\nu^3,\nu^4$ vanishes separately. Exchange symmetry alone does not supply this result.

The independent constraints have different scopes. A Cartesian action check, with the published conservative term $41\mu\nu\pi^2 u^3(w-3s^2)/(64c^6)$ and the bare $\pi^2$ source coefficients for $X,Y,W$, determines all six $\pi^2$ coefficients at rank six. The trace-sensitive calculations in Section 3 constrain possible *rational* errors in the higher gauge sources. With their lower-order source and propagation operators fixed, the dimensions of the error image in the six-coordinate space are successively $5,3,1,0$ when the static $X,Y$, higher static tensor sources and nonradial scalar clock are supplied after the first-order field and radial checks. The eight-column velocity-source problem has independent direct controls on the two $X$ and four $Y$ coefficients quoted above. The remaining two $W$ combinations are distinguished by radial and transverse events. These tests share the spatial-stress trace, lower-order dynamics and point-particle model. A second reduction of the full conservative rational action compares 18 terms against Cartesian Euler variations. Its combined force-response space has rank 14 and zero intersection with the six pure-coordinate directions once both lower gravitational powers are retained. The unreduced acceleration Hessian has two finite directions with genuine coordinate sensitivity; the signed action and its receiver determine both.

Finally, under a contact $\delta\mathbf x=\boldsymbol\xi$, the mechanical charge changes at this order are $\delta E/\mu=\mathbf v\cdot\dot{\boldsymbol\xi}+u\,\mathbf n\cdot\boldsymbol\xi/r$ and $\delta\mathbf J/\mu=\boldsymbol\xi\times\mathbf v+\mathbf x\times\dot{\boldsymbol\xi}$. Differentiation gives the work and torque associated with the force variation in the transformed variables, including evaluation of the Newtonian force at the displaced position. The near-zone Schott charges acquire the opposite endpoint terms. The outflow thus checks preservation of balance; the finite two-center field, worldtube trace and signed particle action specify the pointwise harmonic acceleration measured here.
