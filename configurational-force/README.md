# Configurational driving force in a moving interphase of finite thickness

Independent technical note for discussion with the authors of [Wu, Wang & Li, JMPS **219**, 106887](https://doi.org/10.1016/j.jmps.2026.106887).

**Read in a browser**　[English](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/) · [中文](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/zh.html)

**Read on GitHub**　[English derivation](index.md) · [中文推导](zh.md)

## Question

For a homogeneous solid at identity deformation under uniform hydrostatic stress, direct substitution in Eq. (93) gives a residual of $8\varepsilon Hq$. What rate and thickness-derivative conventions would remove this residual?

The note follows Appendix A.4 through Eqs. (91)–(97). It separates the material and surface velocities, retains the normal-column work and checks the tangential stress traction. The proposed expression applies to a regular thin layer through first order. Three consistency tests and questions for the authors are included. This is a discussion draft, independent of the authors and journal.

## Reproduction

Download [index.html](index.html) or [zh.html](zh.html) and open the saved file in a browser that supports MathML. Equations and styles are embedded. The two language versions cover the same force calculation.

With Python 3 and SymPy, run the following in this directory.

```sh
python verify.py
```

The [script](verify.py) checks 21 identities or examples. Two lines compare the published expression, a change to the normal contraction alone and the full proposed expression, in units of $\varepsilon Hq$.

| State | Eq. (93) | Normal contraction only | Proposed expression |
|---|---:|---:|---:|
| Uniform hydrostatic state | 8 | 0 | 0 |
| Uniform affine state at a sphere pole | 20 | −12 | 0 |

A separate test adds a common multiple of the deformation Jacobian while preserving distinct phases. Check 21 evaluates a local, non-diagonal example.

The published article is available from its DOI. No publisher PDF or figures are included.
