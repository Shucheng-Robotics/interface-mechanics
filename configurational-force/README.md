# A spherical test of Eq. (93) · 式（93）的球面检验

Independent technical note for discussion with the authors of [Wu, Wang & Li, JMPS **219**, 106887](https://doi.org/10.1016/j.jmps.2026.106887).

**One-page question for the authors**　[中文](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/zh.html) · [English](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/)

**Original discussion and proposed revision**　[中文长版](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/full-zh.html) · [Full English note](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/full-en.html)

## Question

At fixed identity deformation, moving a fictitious spherical layer in a uniform solid leaves the total energy unchanged. Reading $\mathbf F:\mathbf P$ as the full three-dimensional contraction, I obtain $8\varepsilon Hq$ from terms 2 and 4 of Eq. (93). Which term cancels this residual, or which assumption excludes the state?

The short note uses Eqs. (92)–(93) and footnote 6. It checks one first-order prediction. This test alone cannot determine the general correction. The original discussion follows Appendix A.4 through Eqs. (91)–(97) and includes a conditional proposal for a regular thin layer.

The source files are [brief-zh.md](brief-zh.md) and [brief-en.md](brief-en.md) for the short note, and [zh.md](zh.md) and [index.md](index.md) for the full discussion.

## Reproduction

Open [index.html](index.html) or [zh.html](zh.html) in a browser with MathML support. Equations, the diagram and styles are embedded. With the supplementary calculations collapsed, the note prints on one A4 page. To rebuild all four pages from the repository root, use Python 3.10+ and Pandoc 3.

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
