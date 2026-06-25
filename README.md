# snell-gordon-noether

**Snell's Law as a Noether Invariant of the Gordon Optical Spacetime**

Author: Fábio Dayan Soares de Melo  
ORCID: [0009-0006-6475-0187](https://orcid.org/0009-0006-6475-0187)  
E-mail: fdayan.melo@proton.me  

---

## Overview

This repository contains the numerical verification code accompanying the paper:

> **"Snell's Law as a Consequence of Killing Symmetries in the Gordon Optical Metric"**  
> F. D. S. de Melo (2025).

The code demonstrates that the optical invariant **n(x) sin θ = const** (Snell's law) arises naturally as a **Noether conserved charge** from the translational Killing symmetry ∂_z of the Gordon effective spacetime metric.

---

## Physical Setup

Light propagates in a 2D medium with refractive index n = n(x) in the x–z plane.

The **Gordon optical metric** for a static dielectric medium at rest (signature +−−−, c = 1) is:

```
ds² = (1/n²) dt² − dx² − dz²
```

This metric admits two Killing vectors:

| Killing vector | Conserved quantity | Physical meaning |
|:-:|:-:|:-:|
| ∂_t | E = (1/n²) ṫ = const | Optical frequency |
| ∂_z | P = −ż = const | Longitudinal momentum |

Combined with the **null geodesic condition** (ds² = 0):

```
ẋ² + ż² = E² n(x)²
```

one derives:

```
sin θ = |ż| / √(ẋ² + ż²) = P / n(x)
```

Therefore:

```
n(x) sin θ(x) = P = const    ←  Snell's law as Noether invariant
```

---

## Contents

| File | Description |
|---|---|
| `snell_gordon_noether.py` | Main Python script: integrates null geodesics, verifies Snell invariant, produces figures |
| `snell_gordon_noether_verification.pdf` | Output figure (3 panels: n(x), ray trajectory, Snell invariant) |
| `snell_gordon_noether_verification.png` | Same figure in PNG format |
| `README.md` | This file |

---

## Requirements

```
Python >= 3.8
numpy
scipy
matplotlib
```

Install with:

```bash
pip install numpy scipy matplotlib
```

---

## Running

```bash
python snell_gordon_noether.py
```

Expected output:
```
==========================================================
  Snell's Law via Gordon Metric — Numerical Verification  
==========================================================
  n1         = 1.0000
  n2         = 1.5000
  θ₁ (incid.)= 35.00°
  θ₂ (pred.) = 22.52°  [Snell: n1·sinθ1 = n2·sinθ2]
  K = n·sinθ = 0.57358   [must stay constant]

  Numerical verification of n(x)·sinθ(x) = K:
  max |n·sinθ − K| = < 1e-10
  relative error   = < 1e-10
==========================================================
```

---

## Geodesic ODE

The code integrates the following system (with E = c = 1):

```
dx/dλ  = vx
dvx/dλ = n(x) · n'(x)          ← from Euler–Lagrange for x
```

with:
- `vz = −P` (constant by Killing ∂_z)
- Initial condition: `vx₀ = √(n(x₀)² − P²)` (null condition)

The null constraint `vx² = n(x)² − P²` is **exactly preserved** by this system (provable analytically, verified numerically to machine precision).

---

## Figures

**Fig. 1** — Smooth sigmoidal refractive index profile n(x)  
**Fig. 2** — Ray trajectory in the x–z plane (bending toward the normal upon entering denser medium)  
**Fig. 3** — Snell invariant n(x)·sin θ(x) = const along the full trajectory, with relative residual inset  

---

## License

MIT License — see [LICENSE](LICENSE).

---

## Citation

```bibtex
@article{dayan2025snell,
  author  = {de Melo, Fábio Dayan Soares},
  title   = {Snell's Law as a Consequence of Killing Symmetries 
             in the Gordon Optical Metric},
  year    = {2025},
  note    = {Preprint},
  url     = {https://github.com/fdayan588/snell-gordon-noether}
}
```
