# The driving force in Eq. (93) and a first-order correction

::: lead
I obtain a driving force of $8\varepsilon Hq$ for a fictitious sphere in a uniform solid. To understand this result, I recalculated the power in Appendix A.4, distinguishing two velocities and two thickness derivatives. The resulting expression gives zero for the same sphere and passes two further tests.
:::

<nav aria-label="Sections">
<a href="#why"><b>01</b> The discrepancy</a>
<a href="#how"><b>02</b> The correction</a>
<a href="#results"><b>03</b> Tests and scope</a>
</nav>

::: {#why .part}

## [01　WHY]{.step} Why test Eq. (93) in a uniform solid?

::: setup
![Section through a spherical layer of radius R and thickness 2ε with outward normal.](sphere.svg){.sphere}

Fix the boundary displacement. Mark a spherical layer of radius $R$ and thickness $2\varepsilon\ll R$. The material, concentrations and bulk grand potential density $j_0$ are uniform. There are no body forces or extra surface energies. Take the identity deformation and a uniform hydrostatic stress,

$$\mathbf F=\mathbf I,\qquad \mathbf P=q\mathbf I,\qquad q\ne0.$$

Here $q$ is a signed stress component. Varying $R$ changes only the partition. Every material point retains its position and stored energy density. **The force conjugate to this virtual motion should vanish.**
:::

### Direct substitution in the published equation

With the outward normal $\mathbf n=\mathbf n_0$, the paper's convention gives $H=-1/R$. In Eq. (93) on p. 21, the bulk states agree, so $[\mathbf C]=0$. On a sphere $\widehat{\mathbf h}=0$, and homogeneity eliminates the explicit material gradient. Two of the five terms remain.

::: term
**Term 2 · Surface divergence**　With $\Pi$ the tangent projector, Eq. (92) gives $\mathcal C_{\mathrm{tan}}=2\varepsilon(j_0-q)\Pi$. Footnote 6 gives $\operatorname{div}(\varphi\Pi)\cdot\mathbf n=2H\varphi$.

::: line
$\operatorname{div}\mathcal C_{\mathrm{tan}}\cdot\mathbf n$ $=4\varepsilon H(j_0-q)$
:::
:::

::: term
**Term 4 · Area mismatch**　I read the product as a full three-dimensional contraction, $\mathbf F:\mathbf P=\mathbf I:q\mathbf I=3q$.

::: line
$-4\varepsilon H\langle j_0-\mathbf F:\mathbf P\rangle$ $=-4\varepsilon H(j_0-3q)$
:::
:::

::: result
The $j_0$ terms cancel. The stress terms give $(-4+12)\varepsilon Hq$.

::: total
$f_{\mathrm{conf}}^{(93)}=8\varepsilon Hq$ $=-8\varepsilon q/R\ne 0.$
:::
:::

**Why does this matter?** The residual is of the same order as the thickness corrections retained in the paper. With Eq. (90), it predicts a normal speed of $8M_\nu\varepsilon Hq$. The residual tends to zero with thickness, yet the finite-thickness prediction still needs an explanation. This substitution can be checked independently of the proposal below.

<details>
<summary>Checking Eq. (92) and mechanical equilibrium in Eq. (74)</summary>

Let $\Pi=\mathbf I-\mathbf n\otimes\mathbf n$ be the tangent projector. From Eq. (54), the definition after Eq. (63) and Eq. (71), the surface deformation gradient is $\mathcal F=\Pi$, the surface grand potential density is $\mathfrak j_0=2\varepsilon j_0$ and the surface stress is $\mathcal P=2\varepsilon q\mathbf I$. Thus Eq. (92) gives

$$\mathcal C_{\mathrm{tan}}=(\mathfrak j_0\Pi-\mathcal F^T\mathcal P)\Pi=2\varepsilon(j_0-q)\Pi.$$

With the divergence convention following Eq. (52), $\operatorname{div}(\mathcal P\Pi)=4\varepsilon Hq\mathbf n$. This cancels $-4\varepsilon H\langle\mathbf P\rangle\mathbf n$ in Eq. (74). Both the traction jump and the body force vanish.

</details>

<details>
<summary>Does the same residual occur for phases of different stiffness?</summary>

Set chemical potentials and fluxes to zero. For the inner phase, the layer and the outer phase, indexed by $a$, choose the same $q$ and different $\kappa_a>0$. Let

$$f_0^a(\mathbf F)=q\det\mathbf F+\frac{\kappa_a}{4}\lVert\mathbf F^T\mathbf F-\mathbf I\rVert^2.$$

At $\mathbf F=\mathbf I$, the second term and its first derivative vanish. Thus $j_0=f_0^a=q$ and $\mathbf P=q\mathbf I$ everywhere. The total energy $q|\Omega_0|$ is independent of $R$. Term 2 vanishes by itself. Term 4 still gives $8\varepsilon Hq$.

</details>

:::

::: {#how .part}

## [02　HOW]{.step} Recovering the driving force from the power balance

Replacing $3q$ by $q$ would make the two terms cancel. Would that change also work under unequal stretches? To find out, I return to Eq. (A.7) and collect the coefficient of the virtual normal speed $V=V_\nu$.

**Scope**　I retain isothermal, quasistatic conditions, coherent contact and the linear kinematics of Eq. (50). The layer has a local elastic free energy. Its two faces have no separate storage or dissipation. Thickness is constant, material inhomogeneity is fixed in the reference coordinates, and curvature and the derivatives needed for the expansion are uniformly bounded. An overbar denotes a layer field. I use $\doteq$ for equality through first order in thickness.

### 1　Separate the surface marker velocity from the material velocity

In $\bar{\mathbf x}=\mathfrak f+\zeta\boldsymbol\ell$, the vector $\boldsymbol\ell$ describes deformation in the thickness direction. Let $\mathbf u$ follow a marker on the moving mid-surface. Let $\mathbf v_*$ be the material velocity evaluated there. The chain rule gives

$$\mathbf u-\mathbf v_*=V\boldsymbol\ell.$$

In the spherical test, the material is at rest, $\mathbf v_*=\mathbf0$, while the marker moves with $\mathbf u=V\mathbf n$. Between (A.7) and (A.8), Eq. (74) balances the forces on the two faces against the lateral and body forces. **When the velocities differ, the corresponding powers need not cancel.**

Orient both tractions with the same normal, $\mathbf t^\pm=\mathbf P^\pm\mathbf n$. Weight their areas by $G_\pm\doteq1\mp2\varepsilon H$ and write $[Ga]=G_+a^+-G_-a^-$. The two contributions then give

$$\mathbf u\cdot[G\mathbf t]-\mathbf v_*\cdot[G\mathbf t]=V\boldsymbol\ell\cdot[G\mathbf t].$$

### 2　Retain the normal work and the full material rate

In (A.10), traction continuity constrains only $\mathbf P\mathbf n$. Using the bulk stress in the full contraction and the layer stress in the tangential contraction need not reproduce the normal work. I therefore retain $N=(\mathbf F\mathbf n)\cdot\mathbf t$ separately at each face.

Combining thickness stretch and rotation with lateral deformation power gives the following replacement for Eq. (81). A dot denotes differentiation at fixed material coordinates. A subscript star means evaluation at the mid-surface.

$$\mathscr W_m\doteq\mathcal P:\dot{\bar{\mathbf F}}_*+V\big(\boldsymbol\ell\cdot[G\mathbf t]-[GN]\big).$$

Here $\mathcal P=2\varepsilon\bar{\mathbf P}_*$. The first term cancels the full mechanical term in the stored energy rate. The bracket contributes to the driving force. [Original §2 · Face power](full-en.html#s2)

<details>
<summary>Two intermediate steps from (A.7) to (81)</summary>

A circle denotes the derivative following the mid-surface, with $\mathbf n^\circ=-\operatorname{grad}V$. Differentiating coherence at each face gives

$$\mathbf v^\pm=\mathbf u\pm\varepsilon\boldsymbol\ell^\circ-V\mathbf F^\pm\mathbf n\mp\varepsilon\mathbf F^\pm\mathbf n^\circ.$$

Take the dot product with $G_\pm\mathbf t^\pm$ and subtract. In addition to $\mathbf u\cdot[G\mathbf t]-V[GN]$, the difference contains

$$2\varepsilon\boldsymbol\ell^\circ\cdot\langle G\mathbf t\rangle-2\varepsilon\mathbf n^\circ\cdot\langle G\mathbf F^T\mathbf t\rangle.$$

Angle brackets denote the arithmetic mean over the two faces. By coherence and traction continuity, this expression equals $(\mathcal P\mathbf n)\cdot(\boldsymbol\ell^\circ-\mathcal F\mathbf n^\circ)$ through first order. The bracket is $\dot{\bar{\mathbf F}}_*\mathbf n$. Adding $(\mathcal P\Pi):\operatorname{grad}\mathbf v_*$ gives $\mathcal P:\dot{\bar{\mathbf F}}_*$. Counting this work again as a force would count it twice.

</details>

### 3　Differentiate the physical deformation gradient through the layer

Equations (49) and (50) give the reference and deformed positions. The tangent basis of a parallel surface varies with $\zeta$. Accounting for this variation and writing $\mathbf h=-\operatorname{grad}\mathbf n$ and $\mathcal F=\bar{\mathbf F}_*\Pi$ gives

$$\bar{\mathbf F}'_*=\operatorname{grad}\boldsymbol\ell+\mathcal F\mathbf h.$$

The quantity $\mathbf Q=-\mathcal F\mathbf h$ in footnote 9 works for the geometric decomposition. The free energy chain rule from Eq. (91) to Eq. (93) requires the physical derivative $\bar{\mathbf F}'_*$. Under the identity deformation the physical derivative is $-\mathbf h+\mathbf h=0$, whereas $\mathbf Q=-\mathbf h$. Cancelling one against the other changes the first-order power. [Original §3 · Thickness derivative](full-en.html#s3)

<details>
<summary>Where does the plus sign come from?</summary>

At fixed $\zeta$, differentiation along the mid-surface gives $d\mathbf X=(\Pi-\zeta\mathbf h)d\mathbf p$ and $d\bar{\mathbf x}=(\mathcal F+\zeta\operatorname{grad}\boldsymbol\ell)d\mathbf p$. Thus

$$\bar{\mathbf F}\Pi=(\mathcal F+\zeta\operatorname{grad}\boldsymbol\ell)(\Pi-\zeta\mathbf h)_T^{-1}.$$

The inverse acts on the tangent plane and its derivative at zero is $+\mathbf h$. The normal column $\bar{\mathbf F}\mathbf n=\boldsymbol\ell$ is independent of $\zeta$. These two facts give the full derivative above.

</details>

### 4　Combine mechanical power, chemical power and stored energy

I retain the relative fluxes of the paper and the approximation for chemical potential in Eq. (82). In $\mathscr W_m+\mathscr W_c-\mathscr R_f$, the material deformation rates and species storage rates cancel separately. The moving faces contribute $[G(j_0-N)]$ and the area change contributes $2H\mathfrak j_0$. Here $j_0$ and $\mathfrak j_0$ are the bulk and surface grand potential densities of Eq. (92).

Let $f'_{\mathrm{exp}}$ denote the explicit thickness derivative at fixed deformation and concentrations. The chain rule gives

$$\begin{aligned}
&-2\varepsilon\Big(\bar f'_{0*}-\sum_i\mu_i^{\mathcal S}\bar C'_{i*}\Big)\\
&\qquad=-\mathcal P:\bar{\mathbf F}'_*-2\varepsilon f'_{\mathrm{exp}}.
\end{aligned}$$

Collecting the coefficient of $V$ now gives

::: candidate
**Proposed replacement for Eq. (93)**

$$\begin{aligned}
f_{\mathrm{conf}}^*&\doteq [G(j_0-N)]+2H\mathfrak j_0\\
&\quad+\boldsymbol\ell\cdot[G\mathbf t]\\
&\quad-\mathcal P:(\operatorname{grad}\boldsymbol\ell+\mathcal F\mathbf h)\\
&\quad-2\varepsilon f'_{\mathrm{exp}} .
\end{aligned}$$
:::

The second line comes from the velocity difference. The third uses the physical thickness derivative. No division by $V$ is involved, so the formula can be tested at rest. In the surface stress form of Eqs. (94)–(97), these lines generate an edge contribution $\operatorname{div}\boldsymbol\tau^*$, where $\boldsymbol\tau^*=-\Pi\mathcal P^T\boldsymbol\ell$. This term is essential in the third test. [Original §4 · Power balance](full-en.html#s4)

<details>
<summary>Chemical work and signs from (89*) to (93*)</summary>

Let $J_i$ be the area-weighted relative normal flux and $\boldsymbol{\mathcal j}_{i0}$ the in-plane flux. Under the paper's flux convention, the surface dissipation is

$$\begin{aligned}
\mathfrak d_0 &\doteq V f_{\mathrm{conf}}^*-\sum_i[\mu_i]J_i\\
&\quad-\sum_i\boldsymbol{\mathcal j}_{i0}\cdot\operatorname{grad}\mu_i^{\mathcal S}.
\end{aligned}$$

Here $\mu_i^{\mathcal S}=\bar\mu_{i*}$. The chemical power $-V[G\sum_i\mu_i C_i]$ at the faces combines with the free energy swept out at rate $V[G f_0]$ to give $V[G j_0]$. Adding the mechanical power $-V[GN]$ gives $V[G(j_0-N)]$. The remaining flux terms stay in the dissipation.

</details>

<details>
<summary>Surface stress form corresponding to Eqs. (94)–(97)</summary>

Set $\mathbf S=\mathcal P\Pi$, let $\mathfrak b_0$ be the thickness-integrated body force and write $\mathcal C_{\mathrm{tan}}=\mathfrak j_0\Pi-\mathcal F^T\mathbf S$. Eq. (74) gives $[G\mathbf t]\doteq-\operatorname{div}\mathbf S-\mathfrak b_0$. Using the product rule for the lateral power and defining $\boldsymbol\tau^*=-\mathbf S^T\boldsymbol\ell$ gives

$$\begin{aligned}
f_{\mathrm{conf}}^*&\doteq [G(j_0-N)]+\mathcal C_{\mathrm{tan}}:\mathbf h\\
&\quad+\operatorname{div}\boldsymbol\tau^*-\boldsymbol\ell\cdot\mathfrak b_0\\
&\quad-2\varepsilon f'_{\mathrm{exp}}.
\end{aligned}$$

For an outward conormal $\mathbf m$ along the edge of a patch, $\mathbf n\otimes\boldsymbol\tau^*$ supplies the edge traction $\mathbf n(\boldsymbol\tau^*\cdot\mathbf m)$. A vector parallel to $\mathbf n$ as in Eq. (94) cannot supply this traction. The explicit material term of Eq. (97) remains. Curvature anisotropy is contained in $\mathcal C_{\mathrm{tan}}:\mathbf h$.

</details>

:::

::: {#results .part}

## [03　RESULTS]{.step} What does the correction explain?

### Test 1　Return to the original sphere

Here $\boldsymbol\ell=\mathbf n$, $N=q$ and $\mathfrak j_0=2\varepsilon j_0$. Both the physical thickness derivative and the explicit material gradient vanish. In the order of the proposed terms,

::: result
$$\begin{aligned}
f_{\mathrm{conf}}^*&\doteq -4\varepsilon H(j_0-q)+4\varepsilon Hj_0\\
&\quad-4\varepsilon Hq=0 .
\end{aligned}$$
:::

**Where does the extra $8\varepsilon Hq$ enter?** Under the material rate convention above, set $L=4\varepsilon Hq$. The table subtracts the proposal from the published expression. The signs are carried by $H$ and $q$.

::: ledger
| Location | Source of the difference in this test | Difference |
|:--|:--|:--:|
| (A.7) to (A.8) | The proposal retains $\boldsymbol\ell\cdot[G\mathbf t]=-L$ | $L$ |
| After (A.10) | Bulk and layer stresses coincide here | $0$ |
| Footnote 9 to (93) | $\mathcal P:\bar{\mathbf F}'_*=0$, while $\mathcal P:\mathbf Q=-L$ | $L$ |
:::

The sum is $L+0+L=8\varepsilon Hq$. The location assigned to each difference depends on the rate convention. The direct substitution in the first section is independent of that assignment. [Original §5 · Subtraction term by term](full-en.html#s5)

<details>
<summary>General difference and two potentially misleading details</summary>

Write $\mathbf A=\mathcal F^T\mathcal P\Pi$. Using $\widehat{\mathbf h}=\mathbf h-H\Pi$ and subtracting (93*) gives $f_{\mathrm{conf}}^{(93)}-f_{\mathrm{conf}}^*\doteq R_v+R_P+R_\zeta$, where

$$\begin{aligned}
R_v&=-\boldsymbol\ell\cdot[G\mathbf t],\\
R_P&=4\varepsilon H\langle\mathbf F:\mathbf P-N\rangle-2H\mathbf A:\Pi,\\
R_\zeta&=\mathcal P:\bar{\mathbf F}'_*+\mathbf A:\mathbf h.
\end{aligned}$$

Take a spatially constant virtual speed for this test. The director rate in (A.7) vanishes. The coefficient printed as $-2\varepsilon H$ on the left of (A.8) and (A.9) would be $-4\varepsilon H$ by Eq. (80), but here it multiplies zero material velocity. Neither point accounts for the residual.

</details>

### Test 2　Add the same volume energy to distinct phases and the layer

Fix the outer boundary and consider a compatible, orientation-preserving deformation with no new cavities. Add $\Delta f_0=c\det\mathbf F$ in both phases and the layer. This adds $c$ times the current volume to the total energy, independently of the partition. We test the **change in the driving force**. The initial force may be nonzero.

Let $J=\det\mathbf F$. Then $\Delta\mathbf P=c\operatorname{cof}\mathbf F$. Since $\mathbf F^T\operatorname{cof}\mathbf F=J\mathbf I$, the bulk and tangential surface configurational stresses and $\boldsymbol\tau^*$ are unchanged. The published area term contains $\Delta(j_0-\mathbf F:\mathbf P)=-2cJ$. With angle brackets denoting the arithmetic mean over the faces, this gives

$$\Delta f_{\mathrm{conf}}^{(93)}=8\varepsilon Hc\langle J\rangle,\qquad \Delta f_{\mathrm{conf}}^*\doteq0.$$

### Test 3　Would replacing the full contraction by the normal work suffice?

Take $\mathbf F=\operatorname{diag}(2,2,1)$ and $\mathbf P=q\mathbf F$ throughout. At the north pole $\mathbf n=\mathbf e_3$ of the sphere, $\mathbf F:\mathbf P=9q$ and $N=q$. The entries below are in units of $\varepsilon Hq$.

::: comparison
| Uniform state | Eq. (93) | Replace by $N$ only | Proposal |
|:--|:--:|:--:|:--:|
| Identity | $8$ | $0$ | $0$ |
| Affine stretch | $20$ | $-12$ | $0$ |
:::

At the pole the vector $\boldsymbol\tau^*$ vanishes, yet the normal rotates in its neighbourhood. The surface divergence $\operatorname{div}\boldsymbol\tau^*=12\varepsilon Hq$ supplies exactly the contribution missed by changing the contraction alone. [Original §6 · All three tests](full-en.html#s6)

<details>
<summary>Independent check for affine deformation and edge traction</summary>

In any uniform affine state, $\boldsymbol\ell=\mathbf F\mathbf n$, $\boldsymbol\ell\cdot\mathbf t=N$ and $\bar{\mathbf F}'_*=0$. The two face terms in the proposal therefore combine into $[Gj_0]=-4\varepsilon Hj_0$, which cancels $2H\mathfrak j_0$.

Here $\mathbf B=\mathbf F^T\mathbf P=q\operatorname{diag}(4,4,1)$. Take the surface divergence of $\boldsymbol\tau^*=-2\varepsilon\Pi\mathbf B^T\mathbf n$ before evaluating at the pole. This gives

$$\begin{aligned}
\operatorname{div}\boldsymbol\tau^*&=2\varepsilon(\mathbf B:\mathbf h-2H\mathbf n\cdot\mathbf B\mathbf n)\\
&=2\varepsilon(8Hq-2Hq)=12\varepsilon Hq.
\end{aligned}$$

</details>

### Scope and questions for the authors

These tests support a first-order correction for a regular thin layer. If the face conditions (31), (43) and (45) also hold, the force reduces to $f_{\mathrm{conf}}^*\doteq-\sum_i\bar C_{i*}[\mu_i]$. Its power cancels the advective contribution from the relative flux. The calculation alone cannot establish the kinetic law (90) or settle a sharp-interface limit with unbounded derivatives.

::: question
**Could you clarify two conventions?** Between (A.7) and (A.8), where does the difference between the marker velocity in Eq. (58) and the material velocity in Eq. (79) enter? If footnote 9 uses an auxiliary extension, how is its derivative converted to the physical derivative in the free energy chain rule following Eq. (91)?
:::

:::
