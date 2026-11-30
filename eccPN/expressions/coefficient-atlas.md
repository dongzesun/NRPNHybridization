# Coefficient atlas and reproducible checks

The long expressions use a common set of rotational invariants. A reader can reconstruct a tensor or acceleration at an arbitrary eccentric state from short scalar polynomials. This appendix gives the basis, dimensional factors and commands. The exact matching calculation and the numerical comparison with the package answer different questions.

## Reading one row

Let $U=Gm/r,\ s=\dot r,\ w=\mathbf v^2$. The six scalar coefficient tables use the layout

~~~text
quantity      grade   slot   u   s   w   coefficient
i2            2       1      0   1   0   4*(3*nu - 1)/7
~~~

The row contributes $4(3\nu-1)s/7$ to the $n_{\langle i}v_{j\rangle}$ component of $I_{ij}$ at grade two. Multiply by $\mu r^2/c^2$ to recover the physical tensor. In general, for each (quantity, grade, slot) sum `coefficient` times $U^{i}s^{j}w^{k}$ using the three exponent columns. An unlisted monomial has zero coefficient. Integers and rational divisions are exact. `pi` is $\pi$, `lh` and `li` are the harmonic and infrared logarithms, and `lk` is the second harmonic logarithm in the local force. In the parabolic boundary series `lk` instead stands for the *constant ratio* of harmonic lengths as specified below. A mathematical reader can read `**` as exponentiation.

| Table | What it contains | How the coefficients enter |
| --- | --- | --- |
| [Orbit and incoming data](tables/orbit.tsv) | Conservative force, matter radiation reaction, CM shift, boost flux, recoil compensation, incoming boundary series | Use the factors below and the contact maps in [Dynamics](dynamics-and-phase.md). |
| [Original nonlinear accelerations](tables/burke-thorne.tsv) | Published `aft`, `am`, `arr2` in the input radiation coordinates | Multiply the two components by $(\mathbf n,\mathbf v)/(rc^{10})$ and sum. The second-order position and clock maps are in [Retarded reaction](retarded-reaction.md). |
| [Matched accelerations](tables/reaction.tsv) | SH failed tail, orbital memory and explicit radiation-reaction square at grade ten. Grade eleven provides the zero-parameter family, the first-mass conversion and the assembled matched result | $ (P_n\mathbf n+P_v\mathbf v)/(rc^g)$. The integral momenta and hereditary fields have separate terms. |
| [Source and gauge moments](tables/moments.tsv) | The undifferentiated $C^{(0)}_{gk}$ in the mass, current and gauge tensors | Restore $\mu D_Qr^p/c^g$ and the STF tensor in Eq. (1) of [Multipoles and radiation](multipoles-and-radiation.md). Eq. (4) generates the needed derivatives. |
| [Canonical local luminosity](tables/luminosity.tsv) | The canonical local power before nonlinear propagation | Multiply each relative grade by $m/(r c^{5+g})$. The mass moments and their propagation supply the remaining terms in the flux. |
| [Mechanical and local Schott charges](tables/charges.tsv) | Conservative energy and angular momentum through grade six and one admissible local dissipative representative through grade eleven | Multiply each scalar by $\mu/c^g$ for energy or $\mathbf J_N/c^g$ for angular momentum. [Charge definitions and recoil convention](balance.md) |
| [Tensor products](tables/tensor-products.tsv) | Higher-rank canonical substitutions, instantaneous radiative products, and formal memory rates through common grade six | The last column gives tensor names, derivative orders and Cartesian indices. Multiply by $G a/(b c^g)$, contract and project to STF. The quadrupole canonical substitution is printed separately in Eq. (5) of [Multipoles and radiation](multipoles-and-radiation.md). |

### Orbit and CM prefactors

* `a1` through `a4_4` and `b1` through `b4_3` give the radial and velocity coefficients of the conservative acceleration. Sum the subscripted 4PN blocks separately. The common prefactor is $-U/(rc^g)$. Add the Newtonian term and the 4PN tail, including its instantaneous partner. `rr35n,v` and `rr45mattern,v` have the prefactor $\nu U^2/(rc^g)$. The separate grade-five SH force is printed in the dynamics chapter.
* `CM` has slots `p,q` for the two common position coefficients and `vn,vv` for the velocity coefficients. The tensor basis is $(\mathbf n,\mathbf v)$. The prefactors are $\nu\Delta r/c^g$ and $\nu\Delta/c^g$. Add the individual Newtonian mass fractions and the radiative CM history when constructing body worldlines.
* `FG` is the grade-nine correction to the outward center-of-mass flux and has prefactor $m\Delta\nu^2/c^9$. `recoil_compensation` gives the local change between the two charge representations with prefactor $(\Delta\nu)^2/(r c^g)$. These rows specify the conversion. The matched polynomial in [reaction.tsv](tables/reaction.tsv) already incorporates its local terms. The additional grade-eleven force uses the two independent inherited momenta as set out in the dynamics chapter.
* `hyperbolic` gives the radial coefficient at infinity, its projection along the incoming direction, and its derivative with respect to $U$, in slots 0, 1 and 2. Here `speed` is $v_\infty$. Divide each row by $c^g$. With $T=t_{\rm origin}-t>0$ and projected sum $P$, the leading correction to $-T\mathbf v_\infty+\mathbf b_{\rm imp}$ is $-(Gm/v_\infty^3)P\mathbf v_\infty\ln(T/T_*)$. Higher powers follow by inserting this series in the Cartesian equations and equating each power of $1/T$ and $\ln T$. [Incoming connection](../src/eccpn/incoming.py)
* `parabola` uses the row index $j$ in the column `grade`. Set $r_g=Gm/c^2,\ p^2=r_{p,N}/r_g,\ z=[\sqrt{2}r_g/(3cT)]^{1/3},\ L_z=\ln(r_g/r'_1)-2\ln z$. Add $r_g\sum_{j\ge2}z^{j-2}(\mathbf a_j+L_z\mathbf b_j)$ to the exact Kepler parabola in its pericenter and transverse basis. Slots `x,y` are the two coordinates of $\mathbf a_j$, `x_log,y_log` those of $\mathbf b_j$. The order-three prescription ends at $j=7$, order four at $j=9$. Here `lk` is $\ln(r'_1/r'_2)$ and `tail_constant` is $\tfrac12\ln(r'_1/r_g)-\ln(3\sqrt2)+\psi(1)-\psi(14/3)$, where $\psi$ is the digamma function. Differentiating the position series gives the velocity on the same incoming branch. [Parabolic boundary](../src/eccpn/parabolic_series.py)

## Obtaining an expression

From this directory, Python 3 and SymPy suffice to read a single polynomial or reconstruct all of its source derivatives. These operations read only the data in this edition.

~~~sh
python evaluate.py i2 2 1
python evaluate.py i2 0 1 --derivative 3
python evaluate.py matched_local 11 n --latex
python matching/solve.py --matrix
python matching/polar.py
python matching/nonlinear.py
python matching/assemble.py
~~~

The first command gives $4s(3\nu-1)/7$. The second returns $-8U$, the coefficient of $n_{\langle i}v_{j\rangle}$ in the third Newtonian quadrupole derivative after removing $\mu/r$. The third prints the full normal coefficient of the local grade-eleven acceleration in TeX. The fourth command constructs the signed acceleration Hessian from ordered images and counterterms, combines the independent two-body components, builds the Jacobi matrix and prints its pivot rows and solution. The next two commands reconstruct the polar radial field and transform all three 5PN accelerations from their input chart to SH. The final command applies the fitted displacement and reconstructs the complete local grade-eleven polynomial for arbitrary $U,s,w,\nu,L$, separately checking each component as an identity. The target data in the matching problem give the contributions by physical origin. [Harmonic matching](harmonic-matching.md) · [Two-body components](matching/two_body_sectors.json)

## What the comparison tests

The scalar tables are an algebraic edition of the implemented coefficients. Collecting like powers removes the runtime's intermediate variables and retains rational numbers, $\pi^2$ and logarithms. This transcription tests normalization and assembly. Independent information enters through the primary equations and variational comparisons in the chapters, the two-center input to the matching calculation, and differentiating the undifferentiated source moments in Eq. (4). An error in a published source coefficient can propagate into both a table and its implementation.

Install the package and the optional documentation dependency in the environment of your choice, then run the comparison from this directory.

~~~sh
python -m pip install .. sympy
python verify.py
~~~

The comparison rebuilds source jets as exact polynomials, then evaluates the polynomials and the package at two generic states with different masses, signs of radial velocity and logarithms. The 2,294 scalar comparisons include the seven linear reaction multipoles, the sixth/seventh quadrupole derivatives in the ordinary tail, and the Newtonian eighth derivative in the cubic tail. Three additional states test dimensional acceleration and power with $c\ne1$, including equal masses. A third calculation contracts the 74 rows of the tensor-product table and compares each aggregate map and grade to the package. It uses the package's final STF projector on both sides. The code checks the public callable definitions of the force separately from these waveform products. For a direct integration check with numerical targets, see the [worked encounter](README.md#an-encounter-in-geometric-units).
