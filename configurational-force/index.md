# Configurational driving force in a moving interphase of finite thickness

**An independent technical note for discussion with the authors**

This note concerns the article by Tao Wu, Wenyi Wang and Bing Li, [*Thermodynamics of evolving interfaces: An asymptotic analysis from Cahn to Gurtin*](https://doi.org/10.1016/j.jmps.2026.106887), *Journal of the Mechanics and Physics of Solids* **219** (2027), 106887. Page and equation references follow the 29-page published article. Starred equation numbers identify the proposed revisions.

## 1. Question and main finding

A useful test of the finite-thickness terms in Eqs. (91)–(97) is to draw a curved dividing surface inside a uniformly deformed, homogeneous solid. Moving that surface through the solid changes neither the physical fields nor the total free energy. Its location should therefore carry zero driving force.

For identity deformation and uniform stress $\mathbf P=q\mathbf I$, direct substitution in Eq. (93) gives $8\varepsilon Hq$. This term is of the order retained in the paper. Under Eq. (90) it would change the predicted normal speed by $8M_\nu\varepsilon Hq$ at a prescribed state.

This note follows the power calculation from Appendix A.4 (pp. 27–28) through Eqs. (76)–(97) (pp. 17–22). Keeping the material velocity distinct from the velocity of a point on the moving mid-surface, and using the physical thickness derivative throughout, removes two equal contributions to the discrepancy. A further difference can arise when tangential stresses differ across either contact. Section 5 gives a term-by-term comparison. Section 6 tests the result in three settings, including a change of energy that leaves the two phases distinct.

## 2. Scope, geometry and notation

We retain the isothermal, quasistatic, coherent setting with locally elastic mechanical response, constant reference thickness $2\varepsilon$, and the linear dependence of position on thickness in Eq. (50). The two contacts have no separate storage or dissipation. We take the local free energy to depend on $\mathbf F$, the species concentrations $C_i$, and possibly the reference position $\mathbf X$. Any explicit material inhomogeneity is fixed in the reference body. An inhomogeneity prescribed to move with the interface would require an additional explicit time derivative at fixed $\mathbf X$.

The symbol $\doteq$ denotes equality up to $O(\varepsilon^2)$ in quantities per unit reference mid-surface area. We assume a regular tubular neighbourhood, bounded curvature and speeds, and uniform bounds on the derivatives needed for the midpoint approximations in Table 2. This qualification matters for a family of increasingly steep profiles. We make no claim about the limit of a layer with singular energy or concentration gradients.

Use $\mathbf n=\mathbf n_0$ directed from the minus side to the plus side, $V=V_\nu$, and the conventions of Eqs. (49)–(55) on pp. 14–15. Surface gradients act on the right, with divergence taken row by row. Write

$$
\begin{aligned}
\Pi&=\mathbf I-\mathbf n\otimes\mathbf n,\qquad
\mathbf h=-\nabla_s\mathbf n,\qquad 2H=\operatorname{tr}\mathbf h,\\
\widehat{\mathbf h}&=\mathbf h-H\Pi,\qquad
K=\det_T\mathbf h,\qquad G(\zeta)=1-2H\zeta+K\zeta^2 .
\end{aligned}
$$

The subscript $T$ restricts an operation to the tangent plane. Bars denote fields inside the layer and a subscript $*$ denotes their evaluation at $\zeta=0$. To distinguish the position of the mid-surface from its free energy, we use $\mathfrak f$ for position and $\mathfrak f_0$ for energy per unit reference area. The kinematics and resultants are

$$
\begin{aligned}
\mathbf X&=\mathbf p+\zeta\mathbf n,\qquad
\bar{\mathbf x}=\mathfrak f+\zeta\boldsymbol\ell,\qquad
\mathcal F=\nabla_s\mathfrak f,\\
\bar{\mathbf F}_*&=\mathcal F+\boldsymbol\ell\otimes\mathbf n,\qquad
\mathcal P=2\varepsilon\bar{\mathbf P}_*,\\
\mathbf S&=\mathcal P\Pi,\qquad
\mathfrak b_0=2\varepsilon\bar{\mathbf b}_{0*}.
\end{aligned}
$$

For end values, $[a]=a^+-a^-$ and $\langle a\rangle=(a^++a^-)/2$. We use $G_\pm=G(\pm\varepsilon)$, so that $[Ga]=G_+a^+-G_-a^-$. The exact area weights satisfy

$$
\begin{aligned}
[Ga]&=(1+\varepsilon^2K)[a]-4\varepsilon H\langle a\rangle,\\
\langle Ga\rangle&=(1+\varepsilon^2K)\langle a\rangle-\varepsilon H[a].
\end{aligned}
$$

## 3. Mechanical power from the two ends and the lateral surface

### 3.1. The rates in Eqs. (58)–(60) and (79)

A dot denotes differentiation at fixed $\mathbf X$, followed by evaluation at the point indicated. A circle denotes differentiation following $\mathbf p^\circ=V\mathbf n$. For the moving marker and the material particle currently at that marker, respectively, define

$$
\mathbf u=\mathfrak f^\circ,\qquad
\mathbf v_*=(\partial_t\bar{\mathbf x}|_{\mathbf X})_*,
\qquad \mathbf u=\mathbf v_*+V\boldsymbol\ell .
$$

Differentiating the orthogonality of the normal to the moving tangents gives $\mathbf n^\circ=-\nabla_s V$. At either end let

$$
\mathbf v^\pm=\dot{\mathbf x}^\pm,\quad
\mathbf t^\pm=\mathbf P^\pm\mathbf n,\quad
\mathbf r^\pm=\mathbf F^\pm\mathbf n,\quad
N^\pm=\mathbf r^\pm\cdot\mathbf t^\pm .
$$

Both tractions are oriented with the same $\mathbf n$. Differentiation of the contact positions $\mathbf x^\pm(\mathbf p\pm\varepsilon\mathbf n,t)=\mathfrak f\pm\varepsilon\boldsymbol\ell$ gives

$$
\mathbf v^\pm=\mathbf u\pm\varepsilon\boldsymbol\ell^\circ
-V\mathbf r^\pm\mp\varepsilon\mathbf F^\pm\mathbf n^\circ .
$$

For spatially uniform $V$, Eq. (58) thus uses $\mathbf u$ for the rate of $\mathfrak f$. The body-force power in Eq. (79) uses $\mathbf v_*$. Even for $\bar{\mathbf x}=\mathbf X$, a moving marker has $\mathbf u=V\mathbf n$ while the material is at rest.

### 3.2. End power in Eqs. (A.7)–(A.9)

For $\nabla_s V=0$, using Eqs. (55), (59) and (60) gives

$$
\begin{aligned}
[\mathbf v\cdot\mathbf t]
&=\langle\mathbf v\rangle\cdot[\mathbf t]
+[\mathbf v]\cdot\langle\mathbf t\rangle\\
&=\mathbf u\cdot[\mathbf t]-V[N]
+2\varepsilon\boldsymbol\ell^\circ\cdot\langle\mathbf t\rangle .
\end{aligned}
$$

Using the zero-thickness jump (57) in (A.7) drops the last term. For general $V$, including the end weights from Eq. (80) gives the exact identity

$$
\begin{aligned}
[G\mathbf v\cdot\mathbf t]
={}&\mathbf u\cdot[G\mathbf t]-V[GN]\\
&+2\varepsilon\boldsymbol\ell^\circ\cdot\langle G\mathbf t\rangle\\
&-2\varepsilon\mathbf n^\circ\cdot\langle G\mathbf F^T\mathbf t\rangle .
\end{aligned}
\qquad(\mathrm{A.7}^*)
$$

If the area terms are kept separate as in (A.8)–(A.9), Eq. (80) fixes the coefficient of $H\langle\mathbf v\cdot\mathbf t\rangle$ at $-4\varepsilon$. The printed Eq. (A.8) and the left-hand side of (A.9) contain $-2\varepsilon$. With the coefficient from Eq. (80) and $\nabla_s V=0$ one obtains

$$
\begin{aligned}
&-4\varepsilon H\langle\mathbf v\cdot\mathbf t\rangle
+4\varepsilon H\mathbf u\cdot\langle\mathbf t\rangle\\
&=4\varepsilon HV\langle N\rangle
-2\varepsilon^2 H\boldsymbol\ell^\circ\cdot[\mathbf t]
\doteq 4\varepsilon HV\langle N\rangle .
\end{aligned}
$$

This recovers the right-hand side of (A.9) and eliminates any common translation.

### 3.3. Lateral power and the velocity difference

The lateral map in Appendix A.3 is $\boldsymbol\Phi=G(\Pi-\zeta\mathbf h)_T^{-1}$. It maps an outward co-normal multiplied by its boundary length. Thus the integrated lateral stress is $\int_{-\varepsilon}^{\varepsilon}\bar{\mathbf P}\boldsymbol\Phi\,d\zeta\doteq\mathbf S$. Applying the surface divergence theorem to the lateral work, adding the body-force power and using Eq. (74) gives

$$
\begin{aligned}
\mathbf D&=\operatorname{div}_s\mathbf S+\mathfrak b_0\doteq-[G\mathbf t],\\
\mathscr W_m&\doteq[G\mathbf v\cdot\mathbf t]
+\mathbf v_*\cdot\mathbf D+\mathbf S:\nabla_s\mathbf v_* .
\end{aligned}
$$

Here $\mathbf D$ abbreviates a force resultant. The ordinary bulk power integrals in Eq. (81) are unchanged and are omitted throughout. The velocity terms in the passage to (A.8) now give

$$
\mathbf u\cdot[G\mathbf t]+\mathbf v_*\cdot\mathbf D
\doteq V\boldsymbol\ell\cdot[G\mathbf t].
\qquad(\mathrm{A.8}^*)
$$

This contribution is lost if the two velocities are identified. Equivalently, when the calculation uses the moving marker, the derivative of its surface gradient satisfies $\mathcal F^\circ\Pi=\nabla_s\mathbf u+V\mathcal F\mathbf h$. Replacing this rate by $\nabla_s\mathbf u$ when cancelling stored power changes the same balance. The two descriptions account for the discrepancy once.

### 3.4. The stress traces after Eq. (A.10)

Traction continuity in Eq. (31) gives $\mathbf P^\pm\mathbf n=\bar{\mathbf P}^\pm\mathbf n$. Consequently both decompositions below are valid.

$$
\begin{aligned}
N^\pm&=\mathbf F^\pm:\mathbf P^\pm
-(\mathbf F^\pm\Pi):(\mathbf P^\pm\Pi)\\
&=\mathbf F^\pm:\bar{\mathbf P}^\pm
-(\mathbf F^\pm\Pi):(\bar{\mathbf P}^\pm\Pi).
\end{aligned}
$$

Equation (A.10) ends with the second line. The first display on p. 28 uses the bulk stress in the full contraction and the layer stress in the tangential contraction. Equation (31) only matches the normal columns. Retaining $N^\pm$ avoids any further assumption on tangential stresses.

### 3.5. The thickness derivative in footnote 9

At fixed $\zeta$, the two tangent maps in Eqs. (49)–(50) give

$$
\begin{aligned}
\bar{\mathbf F}\Pi
&=(\mathcal F+\zeta\nabla_s\boldsymbol\ell)(\Pi-\zeta\mathbf h)_T^{-1},\\
\bar{\mathbf F}\mathbf n&=\boldsymbol\ell,\qquad
\bar{\mathbf F}'_*=\nabla_s\boldsymbol\ell+\mathcal F\mathbf h .
\end{aligned}
$$

A prime denotes the physical $\partial_\zeta$ at fixed mid-surface parameters. Let $\mathbf A=\mathcal F^T\mathcal P\Pi$ and $S_A=\mathbf A:\Pi$. The identity $\mathbf n\cdot\operatorname{div}_s\mathbf A=\mathbf A:\mathbf h$ follows from $\mathbf A^T\mathbf n=0$. Writing $\mathbf Q$ for the derivative used in footnote 9, its split requires

$$
\begin{aligned}
-2H S_A&=\mathcal P:\mathbf Q-\mathbf A:\mathbf h
+2\mathbf A:\widehat{\mathbf h},\\
\mathcal P:\mathbf Q&=-\mathbf A:\mathbf h .
\end{aligned}
$$

The choice $\mathbf Q=-\mathcal F\mathbf h$ on p. 28 meets this algebraic requirement. The chain rule from Eq. (91) to Eq. (93) needs $\bar{\mathbf F}'_*$ instead. If $\mathbf Q$ is an auxiliary extension, the uncancelled term is $\mathcal P:(\mathbf Q-\bar{\mathbf F}'_*)$. If it is intended as the physical derivative, the discrepancy already enters in footnote 9.

### 3.6. Restoring the full material rate in Eq. (81)

Coherence and traction continuity at each end, Eqs. (20) and (31), permit the following symmetric averages.

$$
\begin{aligned}
2\varepsilon\langle G\mathbf t\rangle&\doteq\mathcal P\mathbf n,\\
2\varepsilon\Pi\langle G\mathbf F^T\mathbf t\rangle
&\doteq\mathcal F^T\mathcal P\mathbf n .
\end{aligned}
$$

Use $\dot{\bar{\mathbf F}}_*=(\partial_t\bar{\mathbf F}|_{\mathbf X})_*$. Differentiating $\boldsymbol\ell=\bar{\mathbf F}_*\mathbf n$ along the moving marker and using $\bar{\mathbf F}'_*\mathbf n=0$ yields

$$
\dot{\bar{\mathbf F}}_*\Pi=\nabla_s\mathbf v_*,
\qquad
\dot{\bar{\mathbf F}}_*\mathbf n
=\boldsymbol\ell^\circ-\mathcal F\mathbf n^\circ .
$$

The last two terms in (A.7$^*$) therefore supply the normal-column power. With the tangential power $\mathbf S:\nabla_s\mathbf v_*$ they give the full contraction $\mathcal P:\dot{\bar{\mathbf F}}_*$. The resulting mechanical power is

$$
\mathscr W_m\doteq\mathcal P:\dot{\bar{\mathbf F}}_*
+V\big(\boldsymbol\ell\cdot[G\mathbf t]-[GN]\big).
\qquad(\mathrm{81}^*)
$$

## 4. Combining storage, chemical power and mechanical power

### 4.1. Free-energy rate and transport

For the local constitutive relations (17) and (87), take $\mathfrak f_0=2\varepsilon\bar f_{0*}$, $\mathcal C_i=2\varepsilon\bar C_{i*}$, $\mu_i^{\mathcal S}=\bar\mu_{i*}$ and $\dot{\mathcal C}_i^X=2\varepsilon(\partial_t\bar C_i|_{\mathbf X})_*$. The rate of stored energy from Eqs. (76)–(77) becomes

$$
\begin{aligned}
\mathscr R_f
&\doteq\mathfrak f_0^\circ-2HV\mathfrak f_0-V[Gf_0]\\
&=\mathcal P:\dot{\bar{\mathbf F}}_*+\sum_i\mu_i^{\mathcal S}\dot{\mathcal C}_i^X\\
&\quad+2\varepsilon V\bar f'_{0*}-2HV\mathfrak f_0-V[Gf_0].
\end{aligned}
\qquad(\mathrm{77}^*)
$$

This uses the full dependence on $\bar{\mathbf F}_*=\mathcal F+\boldsymbol\ell\otimes\mathbf n$. At fixed geometry the derivatives with respect to $\mathcal F$ and $\boldsymbol\ell$ are $\mathcal P\Pi$ and $\mathcal P\mathbf n$, respectively. A surface state in Eq. (88) that omits $\boldsymbol\ell$ would require a constraint or a separate elimination step.

Let $B_i=\mathbf j_{i0}\cdot\mathbf n-VC_i$ and use the relative flux of Eq. (100) to first order. With the tangential resultant $\boldsymbol{\mathcal j}_{i0}\doteq2\varepsilon\Pi\bar{\mathbf j}_{i0*}$, define

$$
\begin{aligned}
J_i&=\langle GB_i\rangle\doteq\langle B_i\rangle-\varepsilon H[B_i],\\
S_i&=\dot{\mathcal C}_i^X+2\varepsilon V\bar C'_{i*}-2HV\mathcal C_i.
\end{aligned}
$$

Equation (69) gives $S_i+\operatorname{div}_s\boldsymbol{\mathcal j}_{i0}+[GB_i]\doteq0$. Using $\mu_i^{\mathcal S}\doteq\langle\mu_i\rangle$ from Eq. (82) and the product jump $[G\mu_i B_i]=\langle\mu_i\rangle[GB_i]+[\mu_i]J_i$ in Eq. (83) yields

$$
\begin{aligned}
\mathscr W_c\doteq\sum_i\big\{&
\mu_i^{\mathcal S}S_i-V[G\mu_i C_i]-[\mu_i]J_i\\
&-\boldsymbol{\mathcal j}_{i0}\cdot\nabla_s\mu_i^{\mathcal S}\big\}.
\end{aligned}
\qquad(\mathrm{84}^*)
$$

### 4.2. Reading off the coefficient of migration

Count dissipation positively in each region of Eq. (85), with its sign in the energy balance as in Eq. (32). In $\mathscr W_m+\mathscr W_c-\mathscr R_f$ the complete mechanical rate and the species storage rates cancel. Define the quantities in Eq. (92) by

$$
\begin{aligned}
j_0&=f_0-\sum_i\mu_i C_i,\qquad
\mathfrak j_0=\mathfrak f_0-\sum_i\mu_i^{\mathcal S}\mathcal C_i,\\
\mathbf C&=j_0\mathbf I-\mathbf F^T\mathbf P,\qquad
C_{nn}=\mathbf n\cdot\mathbf C\mathbf n=j_0-N .
\end{aligned}
$$

The surface dissipation in the variables of Eq. (89) is then

$$
\mathfrak d_0\doteq V f_{\mathrm{conf}}^*
-\sum_i[\mu_i]J_i
-\sum_i\boldsymbol{\mathcal j}_{i0}\cdot\nabla_s\mu_i^{\mathcal S}.
$$

Collecting the coefficient of $V$ without dividing by the speed gives

$$
\begin{aligned}
f_{\mathrm{conf}}^*\doteq{}&
[GC_{nn}]+2H\mathfrak j_0+\boldsymbol\ell\cdot[G\mathbf t]\\
&-2\varepsilon\left(\bar f'_{0*}-\sum_i\mu_i^{\mathcal S}\bar C'_{i*}\right).
\end{aligned}
\qquad(\mathrm{91}^*)
$$

With $f'_{\mathrm{exp}}$ the explicit normal derivative at fixed deformation gradient and concentrations (footnote 7, p. 21), the chain rule gives the proposed end-value form

$$
\begin{aligned}
f_{\mathrm{conf}}^*\doteq{}&
[GC_{nn}]+2H\mathfrak j_0+\boldsymbol\ell\cdot[G\mathbf t]\\
&-\mathcal P:\bar{\mathbf F}'_*-2\varepsilon f'_{\mathrm{exp}} .
\end{aligned}
\qquad(\mathrm{93}^*)
$$

### 4.3. Equivalent surface-stress form

Use Eq. (74) and the surface product rule to obtain

$$
\begin{aligned}
&\boldsymbol\ell\cdot[G\mathbf t]-\mathcal P:\bar{\mathbf F}'_*\\
&\doteq-\operatorname{div}_s(\mathbf S^T\boldsymbol\ell)
-\boldsymbol\ell\cdot\mathfrak b_0-\mathbf A:\mathbf h .
\end{aligned}
$$

Keep the tangential part of Eq. (92) and define

$$
\begin{aligned}
\boldsymbol{\mathcal C}_{\mathrm{tan}}&=\mathfrak j_0\Pi-\mathbf A,\qquad
\boldsymbol\tau^*=-\Pi\mathcal P^T\boldsymbol\ell,\\
\boldsymbol{\mathcal C}^*&=\boldsymbol{\mathcal C}_{\mathrm{tan}}
+\mathbf n\otimes\boldsymbol\tau^*.
\end{aligned}
$$

For any tangential edge co-normal $\mathbf m$, the second term transmits $\mathbf n(\boldsymbol\tau^*\cdot\mathbf m)$. A vector $a\mathbf n$ as in Eq. (94) satisfies $\operatorname{div}_s(a\mathbf n)=-2Ha$ using the trace convention, but the corresponding dyad transmits zero edge traction. With the tangential $\boldsymbol\tau^*$, the proposed force becomes

$$
\boxed{\begin{aligned}
f_{\mathrm{conf}}^*\doteq{}&
[C_{nn}]-4\varepsilon H\langle C_{nn}\rangle\\
&+\boldsymbol{\mathcal C}_{\mathrm{tan}}:\mathbf h
+\operatorname{div}_s\boldsymbol\tau^*\\
&-\boldsymbol\ell\cdot\mathfrak b_0-2\varepsilon f'_{\mathrm{exp}} .
\end{aligned}}
\qquad(\mathrm{96}^*)
$$

The material term in Eq. (97) survives under the stated assumption on inhomogeneity. Anisotropic curvature enters through the surface stress. This power calculation supplies no additional independent resistance $2\mathbf A:\widehat{\mathbf h}$. Equation (90) would remain a separate kinetic choice.

**Independent check under the contact conditions.** Equations (31), (43) and (45) imply $C_{nn}^\pm+\boldsymbol\ell\cdot\mathbf t^\pm=\bar j_0^\pm$. Thus the end terms in (91$^*$) combine into $[G\bar j_0]$. Expanding this jump using the regularity assumptions and $\bar j_0=\bar f_0-\sum_i\bar\mu_i\bar C_i$ gives

$$
f_{\mathrm{conf}}^*\doteq-2\varepsilon\sum_i\bar C_{i*}\bar\mu'_{i*}.
$$

The corresponding power cancels the advective part of the relative flux contribution, leaving the integrated bulk diffusion dissipation to this order. This check depends on regularity, the chosen power variables and the absence of additional structural dissipation.

## 5. Locating the discrepancy

Subtracting (93$^*$) from the published Eq. (93) and using $\widehat{\mathbf h}=\mathbf h-H\Pi$ gives

$$
\begin{aligned}
f_{\mathrm{conf}}^{\mathrm{Wu}}-f_{\mathrm{conf}}^*
&\doteq R_v+R_P+R_\zeta,\\
R_v&=-\boldsymbol\ell\cdot[G\mathbf t],\\
R_P&=4\varepsilon H\langle\mathbf F:\mathbf P-N\rangle-2H S_A,\\
R_\zeta&=\mathcal P:\bar{\mathbf F}'_*+\mathbf A:\mathbf h .
\end{aligned}
$$

| Term | Where the comparison enters | Quantity to keep consistent |
|---|---|---|
| $R_v$ | (A.7) to (A.8), with (58), (79)–(80) | Material and marker velocities in the power and storage rates |
| $R_P$ | (A.10) to the first display on p. 28 | The same stress trace in both contractions |
| $R_\zeta$ | Footnote 9 on p. 28 and (91) to (93) | The physical derivative in the energy chain rule |

The director power restored in (A.7$^*$) is already paired with storage. Adding it again to this difference would count it twice. Equations (94)–(97) rearrange a discrepancy already present in Eq. (93).

## 6. Three consistency tests

### 6.1. A homogeneous solid under hydrostatic stress

Take $\mathbf x=\mathbf X$, $\mathbf P=q\mathbf I$, constant $j_0$, zero body force and no explicit inhomogeneity. Use a spatially uniform virtual speed. Then $\boldsymbol\ell=\mathbf n$, $\mathbf u=V\mathbf n$, $\mathbf v_*=\mathbf v^\pm=0$ and $\bar{\mathbf F}'_*=-\mathbf h+\mathbf h=0$. Set $L=4\varepsilon Hq$.

| Step | Coefficient of the difference |
|---|---:|
| (A.7) director rate and the printed factor in (A.8) | $0$ since $\boldsymbol\ell^\circ=0$ and $\mathbf v^\pm=0$ |
| Velocity pairing | $R_v=L$ since $\boldsymbol\ell\cdot[G\mathbf t]=-L$ |
| End contraction | $R_P=0$ since both stress traces agree |
| Footnote 9 and the chain rule | $R_\zeta=L$ since $\mathcal P:(-\mathcal F\mathbf h)=-L$ and $\mathcal P:\bar{\mathbf F}'_*=0$ |

The end contraction in (A.9) is $L=3L-2L$ after (A.10). Footnote 9 splits $-2L$ into $-L-L+0$. Replacing the first $-L$ by the physical derivative contribution, which is zero, accounts for the second difference. Direct substitution confirms

$$
\begin{aligned}
f_{\mathrm{conf}}^{\mathrm{Wu}}
&=4\varepsilon H(j_0-q)-4\varepsilon H(j_0-3q)
=8\varepsilon Hq,\\
f_{\mathrm{conf}}^*&\doteq-4\varepsilon H(j_0-q)+4\varepsilon H(j_0-q)=0 .
\end{aligned}
$$

### 6.2. A common volume-energy increment in distinct phases

Add $q\det\mathbf F$ to the free energy in both phases and in the layer, with one constant $q$. For an orientation-preserving deformation without cavities and prescribed exterior deformation, the added total energy is $q$ times a fixed volume. Exterior reactions may change. The internal variation of that increment is zero.

Write $J_F=\det\mathbf F$. Then $\Delta\mathbf P=q\operatorname{cof}\mathbf F$ and $\mathbf F^T\operatorname{cof}\mathbf F=J_F\mathbf I$, hence $\Delta\mathbf C=0$. The Piola identity preserves bulk equilibrium. At each coherent contact $\operatorname{cof}\mathbf F\,\mathbf n$ is the cross product of the same two deformed tangent vectors on either side, so traction continuity is preserved. At the mid-surface,

$$
\begin{aligned}
\Delta\mathfrak j_0&=2\varepsilon q\bar J_{F*},\qquad
\Delta\mathbf A=2\varepsilon q\bar J_{F*}\Pi,\\
\Delta\boldsymbol{\mathcal C}_{\mathrm{tan}}&=0,\qquad
\Delta\boldsymbol\tau^*=-2\varepsilon q\bar J_{F*}\Pi\mathbf n=0 .
\end{aligned}
$$

All terms in (96$^*$) are invariant. In Eq. (93), $\Delta(j_0-\mathbf F:\mathbf P)=-2qJ_F$ and $\Delta\mathbf A:\widehat{\mathbf h}=0$. The increments are therefore

$$
\Delta f_{\mathrm{conf}}^{\mathrm{Wu}}=8\varepsilon Hq\langle J_F\rangle,
\qquad \Delta f_{\mathrm{conf}}^*\doteq0 .
$$

The original two-phase force may be nonzero. The three differences can also be checked individually by using $\boldsymbol\ell\cdot(\operatorname{cof}\mathbf F^\pm)\mathbf n=\bar J_F^\pm$.

$$
\begin{aligned}
\Delta R_v&\doteq-2\varepsilon q\bar J'_{F*}+4\varepsilon Hq\bar J_{F*},\\
\Delta R_P&\doteq8\varepsilon Hq(\langle J_F\rangle-\bar J_{F*}),\\
\Delta R_\zeta&\doteq2\varepsilon q\bar J'_{F*}+4\varepsilon Hq\bar J_{F*}.
\end{aligned}
$$

### 6.3. Uniform affine deformation on a spherical test surface

Set $\mathbf F=\operatorname{diag}(2,2,1)$ and $\mathbf P=q\mathbf F$ with $q>0$, as obtained from an elastic energy $q\mathbf F:\mathbf F/2$. At the pole $\mathbf n=\mathbf e_3$, $\mathbf h=H\Pi$, $N=q$ and $\mathbf F:\mathbf P=9q$. Here $\boldsymbol\tau^*$ vanishes at the pole, yet its divergence depends on the neighbouring normals. With $\mathbf B=\mathbf F^T\mathbf P$ constant,

$$
\begin{aligned}
\boldsymbol\tau^*&=-2\varepsilon\Pi\mathbf B^T\mathbf n,\\
\operatorname{div}_s\boldsymbol\tau^*
&=2\varepsilon(\mathbf B:\mathbf h-2H\mathbf n\cdot\mathbf B\mathbf n)
=12\varepsilon Hq .
\end{aligned}
$$

| Expression evaluated at the pole | Driving force to first order |
|---|---:|
| Published Eq. (93) | $20\varepsilon Hq$ |
| Replace only $\mathbf F:\mathbf P$ by $N$ in the area term | $-12\varepsilon Hq$ |
| Proposed (96$^*$), including the lateral contribution | $0$ |

The first two tests alone would allow the single replacement in the middle row. The third test distinguishes that replacement from the full power calculation.

## 7. Questions for the authors

1. In Eqs. (58), (79) and (80), which rate of the mid-surface position is intended? Is a correction for the moving surface basis implicit in the cancellation with Eq. (77)?
2. Does the first display on p. 28 assume matching tangential stress power at the contacts in addition to Eq. (31)?
3. Is the derivative in footnote 9 an extension of $\mathcal F$ off the mid-surface? If so, how is it related to the derivative of $\bar{\mathbf F}$ used on p. 21?

Clarifying these points would help determine whether the proposed calculation and the published one use the same kinematic conventions. The comparisons above address the first-order force for a regular layer. A nonzero singular surface limit or a specific migration law requires additional constitutive and scaling information.

The accompanying Python script uses SymPy to check 21 identities and test cases, including the expected nonzero residuals. These are consistency checks on the proposed calculation.
