# Configurational driving force and a first-order correction · 构型驱动力与一阶修正

**Original discussion draft**　[原版讨论稿全文](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/full-zh.html) · [Full English draft](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/full-en.html)

**Revised discussion for the authors**　[中文版](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/zh.html) · [English](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/)

Independent technical note for discussion with the authors of [Wu, Wang & Li, JMPS **219**, 106887](https://doi.org/10.1016/j.jmps.2026.106887).

## Question

At fixed identity deformation, moving a fictitious spherical layer in a uniform solid leaves the total energy unchanged. Reading $\mathbf F:\mathbf P$ as the full three-dimensional contraction, I obtain $8\varepsilon Hq$ from terms 2 and 4 of Eq. (93). Which term cancels this residual, or which assumption excludes the state?

The revised discussion traces the discrepancy to the treatment of velocities and thickness derivatives under a specified material-rate convention. It derives a candidate force from the power balance and tests it in a uniform stress field, under a common volume-energy shift and in affine deformation. Its scope is a regular thin layer through first order. Each section links to the corresponding calculation in the first draft.

The source files are [brief-zh.md](brief-zh.md) and [brief-en.md](brief-en.md) for the revised discussion, and [zh.md](zh.md) and [index.md](index.md) for the original draft.

## Reproduction

Open [index.html](index.html) or [zh.html](zh.html) in a browser with MathML support. Equations, the diagram and styles are embedded. The intermediate calculations can be expanded on demand. To rebuild all four pages from the repository root, use Python 3.10+ and Pandoc 3.

~~~sh
python render.py configurational-force/index.md configurational-force/zh.md
~~~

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
