# Mechanical work and the two radiated charges

An eccentric orbit exchanges energy and angular momentum with its near gravitational field. The outward flux need not equal the instantaneous loss from the bodies alone. In the matched harmonic coordinates let $S_E,\mathbf S_J$ denote the near-field (Schott) charges. At a common source time, consistency requires
$$
 D(E_{\rm mech}+S_E)=-\Phi_E,\qquad
 D(\mathbf J_{\rm mech}+\mathbf S_J)=-\boldsymbol\Phi_J
$$
at the retained orders. The hereditary part on each side uses the same emission history, formation endpoints and shear convention. The two tests below use this statement differently.

## A representative for the local charges

Put $J_N=\mu|\mathbf x\times\mathbf v|$. For planar motion write the local angular charge as a scalar times $\mathbf J_N=\mu\mathbf x\times\mathbf v$; this expression also has a continuous radial limit. The table gives $E_{\rm mech}/\mu$, $\mathbf J_{\rm mech}/\mathbf J_N$ in this scalar sense, and one compatible pair $S_E/\mu,\ \mathbf S_J/\mathbf J_N$. Each row carries $c^{-g}$. The mechanical terms through grade six suffice for their product with the leading grade-five force in a grade-eleven test. The leading terms are
$$
 E_{\rm mech}/\mu=w/2-U,\quad \mathbf J_{\rm mech}=\mathbf J_N,\quad
 S_E/\mu=\frac{8\nu U^2sw}{5c^5},\quad
 \mathbf S_J=-\frac{8\nu U^2s}{5c^5}\mathbf J_N .
$$
Inserting the leading SH acceleration and the Newtonian flow in these expressions cancels the local power and torque. On a circular Newtonian orbit both Schott charges vanish. At a turning point with $s=0$ a vanishing Schott charge can still have a finite derivative. [Local charge polynomials](tables/charges.tsv) · [Mechanical charges, Eqs. (3.1)–(3.2)](https://arxiv.org/abs/1711.00283v2) · [SH reaction and balance, Sec. VI](https://arxiv.org/abs/2601.06743v3)

Here is a construction at the remaining orders. Divide the radial and velocity force components by $1/r$, writing $r\mathbf a=A\mathbf n+B\mathbf v$. Form $rD E_{\rm mech}/\mu$ with the scalar derivative of [Eq. (3)](multipoles-and-radiation.md). For a coefficient multiplying $\mathbf J_N$, add $B$ times the coefficient since $rD\mathbf J_N=B\mathbf J_N$. Keep the derivatives of all lower-order Schott polynomials at the current grade. Recoil-dependent rows use $\delta=\Delta$ and `recoil_n,v` for the projections of $c^7\boldsymbol\Pi_7/m$ on $\mathbf n,\mathbf v$. At grade nine use $c^7(\boldsymbol\Pi_7+\boldsymbol\Pi_9)/m$, keeping its $\boldsymbol\Pi_9$ term through total grade eleven. Differentiate the projections with the same momentum flux as in the orbit. At grade ten the memory rate and the instantaneous quadratic radiative tensor contribute to power. In the torque the inherited memory shear produces a boundary term when one derivative is integrated by parts. The wave terms follow by inserting the `instantaneous` and `memory` rows in Eq. (10) of the radiation chapter.

At each grade collect the remaining local residual $R_g$, including the outward flux. Solve $rD_N S_g=-R_g$ by equating monomials in $U,s,w$, logarithm and recoil components. At grade eleven the trial polynomials include logarithms, their finite derivatives and the inherited momentum. In the reported representative undetermined homogeneous coefficients are set to zero. The energy identities at grades $5,7,9,10,11$ have respectively $10,15,30,21,72$ coefficient constraints, the angular identities $6,10,19,15,51$. All have zero symbolic residual with the supplied force and flux. This construction verifies existence of compatible charges. Its inputs include the very force being tested, so the local identity alone cannot select the SH chart. The full balance also has the ordinary tail, cubic tail and memory-shear boundary charges. [Hereditary pairings and boundary terms](retarded-reaction.md) · [Local charge coefficients](tables/charges.tsv)

## An independent consequence of a change of chart

Let $\delta\mathbf x=r c^{-11}(f\mathbf n+g\mathbf v)$. Write $\delta\mathbf v=c^{-11}(p\mathbf n+q\mathbf v)$ and $L=\ln(r/r_0)$. Applying the Newtonian flow gives
$$
\begin{aligned}
 {\cal D}&=-Us\,\partial_U+(w-s^2-U)\partial_s-2Us\,\partial_w+s\,\partial_L,\\
 p&={\cal D}f-Ug,\qquad q=f+sg+{\cal D}g,\\
 c^{11}\delta E_N/\mu&=sp+wq+U(f+sg),\qquad
 c^{11}\delta\mathbf J_N=(f+q)\mathbf J_N.
\end{aligned}
$$
At the same physical event the new acceleration adds $\mathcal J_N\delta\mathbf x=D_N^2\delta\mathbf x-(\nabla\mathbf a_N)\delta\mathbf x$. The required shifts in $S_E,\mathbf S_J$ are the negatives of the corresponding mechanical changes. These relations predict the changes in both charges from a displacement fixed by the two-body action. In particular they detect the sign change from the 3PN potential to its contribution in the Lagrangian. The 24-row matching system determines that displacement before the charge comparison. [Signed Hessian and Jacobi map](harmonic-matching.md)

## What the numbers measure

At fixed source state and explicit PN order, the historical two-charge check gave maximum normalized discrepancies of $4.01\times10^{-14}$ for energy and $4.91\times10^{-14}$ for angular momentum. An integral along an actual finite-strength trajectory also contains products beyond the retained PN order. In a mass-ratio-three parabolic encounter, the window integral of mechanical loss plus field and flux terms, divided by the outward charge on that window, gave the following signed residuals.

| Newtonian pericenter parameter, in $Gm/c^2$ | Energy | Angular momentum along the orbital normal |
| --- | ---: | ---: |
| 32 | $+5.2033\times10^{-3}$ | $+5.7710\times10^{-3}$ |
| 512 | $+9.4002\times10^{-7}$ | $+8.5841\times10^{-7}$ |
| 2048 | $+9.3899\times10^{-9}$ | $+8.5167\times10^{-9}$ |

All three rows are fractions of the actual outgoing flux integral. They use the gradient of the local Schott terms along the trajectory, on 33 cuts for the first two rows and 65 for the last. An endpoint evaluation provides a second integration check. The near-capture residual sets a scale for interpreting a fixed-order identity on the actual orbit. A bound on accumulated orbital phase requires independent phase data with matched initial conditions. [Orbit, event and phase comparisons](dynamics-and-phase.md) · [Flux definitions](multipoles-and-radiation.md)
