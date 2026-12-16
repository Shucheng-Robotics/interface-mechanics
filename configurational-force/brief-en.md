# A spherical test of Eq. (93)

::: lead
Moving a fictitious interface in a uniform solid leaves the energy unchanged. I obtain a force of $8\varepsilon Hq$ from Eq. (93). Could you check the two terms below?
:::

::: setup
![Section through a spherical layer of radius R and thickness 2ε with outward normal.](sphere.svg){.sphere}

## Why expect zero force?

Fix the boundary displacement. Mark a spherical layer of mid-surface radius $R$ and thickness $2\varepsilon\ll R$. Material, concentrations and bulk grand potential density $j_0$ are uniform. There are no body forces or extra surface energies.

$$\mathbf F=\mathbf I,\qquad \mathbf P=q\mathbf I,\qquad q\ne 0.$$

Here $q$ is a signed stress component. Varying $R$ changes only the partition. Each material point retains its position and stored energy density.
:::

## Only two terms survive in Eq. (93)

With the outward normal, $H=-1/R$. The bulk states agree, so $[\mathbf C]=0$. The sphere has $\widehat{\mathbf h}=0$. The explicit thickness derivative vanishes by homogeneity. I keep terms through first order.

::: terms
::: term
**Term 2**　Eq. (92) gives $\mathcal C_{\mathrm{tan}}=2\varepsilon(j_0-q)\Pi$. By footnote 6, $\operatorname{div}(\varphi\Pi)\cdot\mathbf n_0=2H\varphi$.

::: line
$\operatorname{div}\mathcal C_{\mathrm{tan}}\cdot\mathbf n_0$ $=4\varepsilon H(j_0-q)$
:::
:::

::: term
**Term 4**　I read $\mathbf F:\mathbf P$ as the full 3D contraction, so $\mathbf I:q\mathbf I=3q$.

::: line
$-4\varepsilon H\langle j_0-\mathbf F:\mathbf P\rangle$ $=-4\varepsilon H(j_0-3q)$
:::
:::
:::

::: result
**Sum**　The $j_0$ terms cancel. The stress terms give $(-4+12)\varepsilon Hq$.

::: total
$f_{\mathrm{conf}}=8\varepsilon Hq$ $=-8\varepsilon q/R\ne 0.$
:::
:::

::: question
**My question**　Under your conventions, which term cancels this first-order residual? Or does an assumption of the model exclude this uniform state?
:::

<details>
<summary>How do Eq. (92) and the force balance reduce?</summary>

Write $\Pi=\mathbf I-\mathbf n_0\otimes\mathbf n_0$. For the identity deformation, Eq. (54) gives $\mathcal F=\Pi$. By the definition after Eq. (63) and by Eq. (71), the surface grand potential density and surface stress are $2\varepsilon j_0$ and $\mathcal P=2\varepsilon q\mathbf I$. In Eq. (92), using $\Pi^2=\Pi$ gives

$$\mathcal C_{\mathrm{tan}}=(2\varepsilon j_0\Pi-\Pi^T\mathcal P)\Pi=2\varepsilon(j_0-q)\Pi.$$

Footnote 6 gives $\operatorname{div}(\varphi\Pi)\cdot\mathbf n_0=2H\varphi$. Setting $\varphi=2\varepsilon(j_0-q)$ gives term 2 above.

**Mechanical equilibrium holds.** With the divergence convention following Eq. (52), $\operatorname{div}(\mathcal P\Pi)=4\varepsilon Hq\mathbf n_0$. This cancels $-4\varepsilon H\langle\mathbf P\rangle\mathbf n_0$ in Eq. (74). Both the traction jump and the body force vanish.

</details>

<details>
<summary>Can the two phases have different elastic moduli?</summary>

Yes. Set all chemical potentials and fluxes to zero and take the free energy density in each region to be

$$f_0^a(\mathbf F)=q\det\mathbf F+\frac{\kappa_a}{4}\lVert\mathbf F^T\mathbf F-\mathbf I\rVert^2.$$

The index $a$ labels the inner phase, the layer or the outer phase. The coefficient $q$ is common to all three, while $\kappa_a>0$ may differ. At $\mathbf F=\mathbf I$ the quadratic term and its first derivative vanish. Hence $j_0=f_0^a=q$ and $\mathbf P=q\mathbf I$ throughout. At fixed identity deformation, the total energy $q|\Omega_0|$ is independent of $R$.

Term 2 now vanishes by itself. Term 4 alone gives $-4\varepsilon H(q-3q)=8\varepsilon Hq$. This test concerns the first-order term in Eq. (93). It cannot determine a general correction on its own.

</details>
