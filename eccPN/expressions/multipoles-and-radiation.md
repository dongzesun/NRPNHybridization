# From source moments to strain, news and flux

At a given pericenter the local quadrupole fixes the leading burst. Its tail also carries waves emitted on the incoming branch and during any previous encounter. Both contributions refer to the same binary. This chapter constructs the native radiation on the orbit of [Dynamics and orbital phase](dynamics-and-phase.md). The observer receives the distance-scaled complex strain $H=R(h_+-i h_\times)$ and the news $N=\partial_u H$ with the derivative taken to the stated PN order. Chapter 1 gives the measured difference from a direct time derivative on the integrated trajectory. Here $u$ denotes the native retarded time. In formulas involving local coefficients below we write $U=Gm/r$ for the potential, denoted `u` in the tables.

## 1. An STF basis for a general orbit

Let $X_A=m_A/m$, $\mu=mX_1X_2,\ \nu=X_1X_2,\ \Delta=X_1-X_2$, $s=\mathbf n\cdot\mathbf v,\ w=\mathbf v^2,\ \mathbf h=\mathbf n\times\mathbf v$, with $\mathbf n=\mathbf x/r$. Angular brackets on spatial indices denote symmetric trace-free (STF) projection with unit-weight symmetrization. At Newtonian order, substituting $\mathbf y_1=X_2\mathbf x,\ \mathbf y_2=-X_1\mathbf x$ in the point-mass and mass-current moments gives

$$
\begin{aligned}
I_L^{\rm N}&=\mu\,[X_2^{\ell-1}+(-1)^\ell X_1^{\ell-1}]\,x_{\langle L\rangle},\\
J_L^{\rm N}&=\mu\,[X_2^\ell-(-1)^\ell X_1^\ell]\,
x_{\langle L-1}(\mathbf x\times\mathbf v)_{i_\ell\rangle}.
\end{aligned}
$$

Thus an equal-mass binary has zero odd mass moments and zero even current moments. For $\ell=2$, $I_{ij}^{\rm N}=\mu(x_i x_j-\delta_{ij}r^2/3)$. These formulas also supply the highest leading modes, $I_7,I_8,J_7$. [Newtonian arbitrary-rank moments, Eqs. (5.21)–(5.22)](https://arxiv.org/abs/0802.1249v3)

For a source or gauge moment $Q$, write $p$ for the initial radius power, $h=0,1$ for the number of axial factors, and $d$ for the number of polar factors. A subscript $k$ counts the velocities amongst the $d$ polar factors. The entire angular dependence is

$$
T_k=\mathrm{STF}\,[\,\mathbf n^{\otimes(d-k)}\mathbf v^{\otimes k}\mathbf h^{\otimes h}\,],
\qquad
Q^{(j)}=\mu\,D_Q\,r^{p-j}\sum_{g,k}c^{-g}C^{(j)}_{gk}(U,s,w,\nu,L_h,L_i)\,T_k .
\tag{1}
$$

For $I_\ell$, $(p,d,h)=(\ell,\ell,0)$. For $J_\ell$ these are $(\ell,\ell-1,1)$. In the tables $D_Q=\Delta$ for $I_3,J_2,J_6,W_i,Y_i$, $D_Q=-\Delta$ for $I_5,J_4$, and $D_Q=1$ for the other tabulated quantities. This choice keeps the signs of the published coefficient bases when body labels are exchanged. $L_h=\ln(r/r'_0), L_i=\ln(r/r_0)$. The common-length choice sets the two equal after their respective contributions have been included. Gauge basis triples for $W,W_i,W_{ij},X,Y_i,Y_{ij},Z_i$ are respectively $(1,0,0),(2,1,0),(3,2,0),(2,0,0),(1,1,0),(2,2,0),(2,0,1)$. [Source moment coefficients](tables/moments.tsv) · [Harmonic gauge moments, Appendix D](https://arxiv.org/abs/2601.06743v3)

For example, the first two grades of $I_{ij}$, divided by $\mu r^2$, are
$$
T_0+\frac{1}{c^2}\left\{
\left[\frac{8\nu-5}{7}U+\frac{29(1-3\nu)}{42}w\right]T_0+
\frac{4(3\nu-1)}7s\,T_1+\frac{11(1-3\nu)}{21}T_2
\right\}.
\tag{2}
$$
The mixed tensor $T_1=n_{\langle i}v_{j\rangle}$ already contains a factor $1/2$ in the symmetrization. At grade five the same moments acquire $\nu U^2(-24s T_0+48T_1)/7$. This odd contribution enters the wave at 2.5PN. The even-graded linear reaction action uses its own even source inventory. [Mass quadrupole, Eqs. (A1)–(A3)](https://arxiv.org/abs/1204.1043v2)

| Source | Nonzero relative grades retained for native $H,N$ | Origin of the coefficients |
| --- | --- | --- |
| $I_2$ | 0, 2, 4, 5, 6 | [Faye et al., Eqs. (A1)–(A3)](https://arxiv.org/abs/1204.1043v2) |
| $I_3,J_2$ | 0, 2, 4, 5 | [Faye, Blanchet & Iyer, Eqs. (4.9)–(4.10)](https://arxiv.org/abs/1409.3546v2), [Henry, Faye & Blanchet, Eqs. (3.6)–(3.7)](https://arxiv.org/abs/2105.10876v2) |
| $I_4,J_3$ | 0, 2, 4 | [Mishra et al., Eqs. (3.23), (3.26)](https://arxiv.org/abs/1501.07096v2) |
| $I_5,J_4,I_6,J_5$ | 0, 2 | [General-orbit higher moments](https://arxiv.org/abs/1501.07096v2) |
| $I_7,I_8,J_6,J_7$ | 0 | Newtonian formula above |

The absolute wave grade is $o+g$, where $o=\ell-2$ for mass and $o=\ell-1$ for current. A grade-six calculation keeps $o+g\le6$. The lower grades needed inside the flux have a different rank budget because a flux contains two radiative factors.

## 2. Differentiating before numerical evolution

Write $r\,\mathbf a=A\mathbf n+B\mathbf v$. Define the operator acting on any polynomial $F$ of the local scalar arguments by
$$
\mathcal D_p F=s\left(pF-U F_U+\sum_a F_{L_a}\right)
 +(w-s^2+A+sB)F_s+2(sA+wB)F_w .
\tag{3}
$$
This is $r^{1-p}d(r^pF)/dt$, since $r\dot U=-sU$ and $r\dot L_a=s$. The label $a$ includes every logarithm present. In differentiating Eq. (1), use $r\dot{\mathbf n}=\mathbf v-s\mathbf n$, $r\dot{\mathbf v}=A\mathbf n+B\mathbf v$ and $r\dot{\mathbf h}=(B-s)\mathbf h$. A coefficient $F_k$ at derivative order $j$ contributes the following to the next order,
$$
\begin{aligned}
k:\ &\mathcal D_{p-j}F_k+
       [-(d-k+h)s+(k+h)B]F_k,\\
k+1:\ &(d-k)F_k,\qquad
k-1:\ kAF_k .
\end{aligned}\tag{4}
$$
On the right, $A,B,F_k$ are graded sums. Multiply them by convolution in $g$ and discard grades above the desired budget at each step. For example, Eq. (4) gives $(I_{ij}^{\rm N})^{(2)}=2\mu(T_2-U T_0)$ and $(I_{ij}^{\rm N})^{(3)}=\mu U(6sT_0-8T_1)/r$. Equations (2)–(4) generate the sixth and seventh derivatives in the ordinary tail and the eighth Newtonian derivative in the cubic sector. With the higher moment seeds the same recurrence generates the right-hand derivatives in all seven linear reaction couplings. The operator only requires the local equations of motion to the remaining explicit grade. This operation leaves the evolving orbit and its history unexpanded. [Executable recurrence](evaluate.py) · [Retarded reaction](retarded-reaction.md)

## 3. Canonical moments and radiative interactions

Use $M_L,S_L$ for canonical mass and current moments and $U_L,V_L$ for radiative moments. The first gauge correction to the source mass quadrupole through the common order is
$$
M_{ij}=I_{ij}+\frac{4G}{c^5}
  \left(W^{(2)}I_{ij}-W^{(1)}I_{ij}^{(1)}\right).
\tag{5}
$$
The other surviving source-to-canonical corrections act on $M_{ijk}$ and $S_{ij}$. For example, $c^5(M_{ijk}-I_{ijk})/G=\mathrm{STF}_{ijk}[-4 I_{ijk}^{(1)}W^{(1)}+4 I_{ijk}W^{(2)}+12 I_{ij}Y_k^{(1)}]$ at its first nonlinear order. The algebraic map uses the local Newtonian current dipole $\mu\mathbf x\times\mathbf v$. Propagation uses the conserved dipole supplied by the incoming solution or finite past. [Source-to-canonical maps, Eq. (3.11)](https://arxiv.org/abs/1409.3546v2) · [Dimensionally regularized quadrupole, Eq. (2.39)](https://arxiv.org/abs/2304.11186v4)

Start $U_L=M_L^{(\ell)}$, $V_L=S_L^{(\ell)}$. Add the instantaneous products and integrated memory in the accompanying table. Each row is $G c^{-g}(a/b)$ times the STF projection of the indicated Einstein contraction. A factor `M2/4/ai` means $M_{ai}^{(4)}$. Repeated indices are contracted, free indices keep the order $i,j,k,\ldots$, $\epsilon_{123}=+1$. `W0` denotes the scalar $W$. Apply the ordinary product rule when differentiating. A memory row integrates the product from the emission boundary to $u$ for strain and takes the product at $u$ for news. For example,
$$
U_{ij}^{\rm mem}=-\frac{2G}{7c^5}
\int^{u}M_{a\langle i}^{(3)}(t)M_{j\rangle a}^{(3)}(t)\,dt .
\tag{6}
$$
There are additional memory terms in $U_3,U_4,U_5$. Include the remote integral for physical incoming data. On a finite formation history, integrate from formation and carry any separately specified strain constant with its reference cut. Through grade six the formal MPM memory rows already enter the native wave. The optional higher-grade flux-integrated memory in the general package is a separate configuration. [All retained contractions](tables/tensor-products.tsv) · [Radiative interactions, Eqs. (3.4)–(3.10)](https://arxiv.org/abs/1409.3546v2)

For either parity let $C_L=M_L$ or $S_L$, let $M$ denote the conserved mass monopole and let $\tau=u-t$. The ordinary tail is
$$
\frac{2GM}{c^3}\int^u C_L^{(\ell+2)}(t)
 \left[\ln\frac{\tau}{2b}+\kappa_\ell\right]dt,\qquad
\kappa_\ell^{M}=\sum_{j=1}^{\ell-2}\frac1j+
 \frac{2\ell^2+5\ell+4}{\ell(\ell+1)(\ell+2)},\quad
\kappa_\ell^{S}=\sum_{j=1}^{\ell-1}\frac1j+
 \frac{\ell-1}{\ell(\ell+1)}.
\tag{7}
$$
Sum the allowed grades of the emitter and the mass monopole with the explicit grade three and rank offset. For the quadrupole, the leading mass tail thus has constant $11/12$. The only wave tail-of-tail at common grade six is
$$
U_{ij}^{M^2M_2}=\frac{2G^2m^2}{c^6}\int^u M_{ij}^{(5)}(t)
 \left[\ln^2\frac{\tau}{2b}+\frac{11}{6}\ln\frac{\tau}{2b}
 -\frac{107}{105}\ln\frac{c\tau}{2r_0}+\frac{124627}{44100}\right]dt
\tag{8}
$$
with the leading quadrupole in the integrand. The choice of radiative origin $b$ sets the Bondi cuts and $r_0$ is a source length. Keep both scales in the logarithms, including when their numerical values coincide in geometric units. [Tail kernels, Sec. III](https://arxiv.org/abs/1409.3546v2)

For incoming radiation from infinity with vanishing early emission, replacing $b$ by $b'$ shifts the waveform through the retained grades. At the same numerical label, $H_{b'}(u)=H_b(u-\delta)$ with $\delta=2GM\ln(b'/b)/c^3$, expanded including the grade-two ADM correction and the quadratic Taylor term at grade six. Compare $H_{b'}(u+\delta)$ with $H_b(u)$ to follow the same physical cut. A finite formation time supplies additional initial-moment terms in this identity.

The derivative of a finite-formation integral includes its boundary. For $F(u)=\int_{t_f}^u P(t)K(u-t)dt$, shifting to the delay variable gives $F'(u)=\int_{t_f}^u P'(t)K(u-t)dt+P(t_f)K(u-t_f)$ for $u>t_f$. At a join with a remote history, use the *jump* after combining the two pieces. A constant-kernel integral can then be expressed by an endpoint difference. The numerical waveform uses a shared piecewise quintic source primitive for both $H$ and $N$, with value, first and second derivatives matched at knots. The knot estimates on the evolved branch use preceding source samples. Far from the cut, integration by parts moves derivatives onto the kernel. For physical incoming data the primitive starts one derivative below the tail source, for a finite history two below. The source sampler uses the physical SH state on both sides of an incoming match. A finite history uses its continuous emitter coordinates on both sides. Their ordinary-tail displacement to the SH readout starts at grade eight, above this wave's grade-six budget. A split in delay changes the numerical representation of the same retarded integral. A finite difference of the final sampled strain tests both this representation and the higher-order terms retained by directly integrating the orbit. [Causal wave primitive](../src/eccpn/causal_wave_primitive.py) · [Canonical integration and memory](../src/eccpn/waveform_history.py)

## 4. Projection and radiated charges

Define $\mathcal Y_L^{\ell m}$ by $Y_{\ell m}(\mathbf n)=\mathcal Y_L^{\ell m}n_L$, using orthonormal scalar harmonics with the Condon–Shortley phase. For $H=\sum H_{\ell m}\,{}_{-2}Y_{\ell m}$, set
$$
\begin{aligned}
C_\ell&=\frac{16\pi G}{\sqrt2\,c^{\ell+2}(2\ell+1)!!},\\
H_{\ell m}&=C_\ell\,\overline{\mathcal Y_L^{\ell m}}
\left[
 \sqrt{\frac{(\ell+1)(\ell+2)}{2\ell(\ell-1)}}\,U_L+
 \frac{2i}{c}\sqrt{\frac{\ell(\ell+2)}{2(\ell+1)(\ell-1)}}\,V_L
\right].
\end{aligned}\tag{9}
$$
Use $\dot U,\dot V$ for $N_{\ell m}$. The basis, complex conjugation, current sign and normalization in Eq. (9) must travel together. A check that also fixes the phase origin is $(Q^{(2)}_{xx}-Q^{(2)}_{yy}-2iQ^{(2)}_{xy})$ for the leading $22$ mode, multiplied by the real projection factor from Eq. (9). [Kidder, Eqs. (13)–(19)](https://arxiv.org/abs/0710.0614v1) · [Cartesian projector](../src/eccpn/projection.py)

Define $\alpha_\ell=(\ell+1)(\ell+2)/[(\ell-1)\ell\,\ell!(2\ell+1)!!]$ and $\beta_\ell=4\ell(\ell+2)/[(\ell-1)(\ell+1)!(2\ell+1)!!]$. For $C=U,V$ use respectively $f_\ell=G\alpha_\ell/c^{2\ell+1},\,G\beta_\ell/c^{2\ell+3}$. The outward energy and angular momentum fluxes on the native cut are
$$
\mathcal F_E=\sum_{\ell,C} f_\ell\,\dot C_L\dot C_L
 =\frac{c^3}{16\pi G}\sum_{\ell m}|N_{\ell m}|^2,\qquad
\mathcal F_{J_i}=\sum_{\ell,C}\ell f_\ell\,
 \epsilon_{iab} C_{aK}\dot C_{bK},\quad |K|=\ell-1 .
\tag{10}
$$
Form the products by grade before summing. For example, the square of the leading quadrupole tail has grade six in the power and is retained along with the cross term between the Newtonian news and Eq. (8). Squaring an already summed strain or news series also introduces products above the requested order. The code's scalar energy readout sums the published local canonical luminosity and the $2\dot C_{\rm can}\delta\dot C+(\delta\dot C)^2$ corrections. The native mode power and STF torque provide separate assembly checks. The Newtonian value $\mathcal F_E=8G^3m^2\mu^2(12w-11s^2)/(15r^4 c^5)$ follows by inserting the third quadrupole derivative after Eq. (4). [Local power by grade](tables/luminosity.tsv) · [Flux, Sec. VI A](https://arxiv.org/abs/2304.11186v4) · [Thorne, Sec. IV](https://doi.org/10.1103/RevModPhys.52.299)

The natural units for $H,N,\mathcal F_E,\mathcal F_J$ are $Gm/c^2,c,c^5/G,mc^2$. If an output Bondi transformation is requested, the two `*_flux_infinity` attributes retain the native charges on native cuts and axes. [Observer frames](../src/eccpn/frame.py)
