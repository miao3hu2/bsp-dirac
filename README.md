# bsp-dirac

This is a reconstruction of the code I wrote in 2024 for solving the radial Dirac equation to get the eigenstate of a lepton (electron or muon) in a spherically-symmetric electric potential well. It can reproduce results in [Z. Sun et al., Phys. Rev. Lett. **135**, 163002 (2025)](https://doi.org/10.1103/h3xz-xdxr) and [K. A. Beyer et al., Commun. Phys. **9**, 286 (2026)](https://doi.org/10.1038/s42005-026-02840-z). Now open to the public.

## Introduction

`bsp-dirac` solves the **radial Dirac equation of a single lepton** bound to an atomic nucleus. It is built for spherically symmetric potentials that come from **point-like** or **finite-sized** nucleus with e.g. Fermi-type, uniform, or Gaussian nuclear charge distribution.

This code is particularly useful for bound states of highly charged ions (HCIs) and muonic atoms, where the point-nucleus approximation is no longer valid, e.g. transition energies of muonic ²⁰⁸Pb (see [P. Bergem et al., Phys. Rev. C **37**, 2821 (1988)](https://doi.org/10.1103/PhysRevC.37.2821) for experimental measurements).

## Method

We combine the following methods to solve the Dirac equation:

1. **B-spline basis.** The building blocks are B-splines $\{B_i(r)\}$, a set of piecewise polynomials on a knot grid inside a spherical cavity $r\in[0, R_{cav}]$. In principle, one can expand the two components of wave functions independently in this basis and solve the resulting matrix eigenvalue problem. However, this has two problems: (i) spurious states appear in the spectrum, and (ii) charge-conjugation symmetry breaks. 
2. **Dual kinetic balance (DKB).** ([V. M. Shabaev et al., Phys. Rev. Lett. **93**, 130405 (2004)](https://doi.org/10.1103/PhysRevLett.93.130405)). To eliminate spurious states and restore charge-conjugation symmetry, we couple the two components instead of using the B-splines directly: every B-spline $B_i(r)$ gives two basis functions, $u_i^{+} = (B_i,\ (\partial_r B_i + \kappa B_i/r)/(2m))$ and $u_i^{-} = ((\partial_r B_i - \kappa B_i/r)/(2m),\ B_i)$, where $\kappa$ is the relativistic angular quantum number. Together they form the DKB B-spline basis.
3. **Rayleigh–Ritz method.** The wave function is expanded in the DKB B-spline basis, $u = \sum_i (c_i^{+} u_i^{+} + c_i^{-} u_i^{-})$, which turns the Dirac equation into a matrix problem. The eigenstates are the states for which the energy functional $E[u] = \langle u|H|u\rangle/\langle u|u\rangle$ is stationary. Following the Rayleigh–Ritz method, this condition becomes the generalised eigenvalue problem $Hc = ECc$, with $H_{ij} = \langle u_i|H|u_j\rangle$ and $C_{ij} = \langle u_i|u_j\rangle$. The code solves this matrix equation and yields the eigenvalues $E$ (the energy levels) and eigenvectors $c$ (the expansion coefficients of the corresponding wave functions) for every state in the discretised spectrum.

## Validation

### The point nucleus

For a point nucleus, the exact solution to the Dirac equation is known and the code is checked against the exact Dirac–Coulomb energies. The test covers 54 levels: six hydrogen-like ions (Z = 1, 10, 26, 54, 82, 92), each with the nine states up to n = 3 (1s1/2, 2s1/2, 2p1/2, 2p3/2, 3s1/2, 3p1/2, 3p3/2, 3d3/2, 3d5/2). The numerical binding energies agree with the exact ones to better than 10⁻⁶ %.

![validation](figures/validation.png)

### Beyond the point nucleus

For a finite-size nucleus there is no exact solution, so the code is checked against the published finite-nuclear-size (FNS) binding energies of two muonic atoms. 

**Muonic ²⁰⁸Pb**, settings from [Z. Sun et al., Phys. Rev. Lett. **135**, 163002 (2025)](https://doi.org/10.1103/h3xz-xdxr), Table I: Z = 82, c = 6.6409 fm, a = 0.5283 fm, where c and a are the two parameters that characterize the Fermi-type nuclear charge distribution.

| state | Sun et al. [keV] | this code [keV] |
|---|---|---|
| 1s1/2 | 10525.905 | 10525.905 |
| 2s1/2 | 3581.659 | 3581.659 |
| 2p1/2 | 4783.784 | 4783.784 |
| 2p3/2 | 4601.766 | 4601.766 |
| 3p1/2 | 2129.324 | 2129.324 |
| 3p3/2 | 2082.436 | 2082.436 |
| 3d3/2 | 2163.565 | 2163.565 |
| 3d5/2 | 2121.477 | 2121.477 |

**Muonic ⁹⁰Zr**, settings from [K. A. Beyer et al., Commun. Phys. **9**, 286 (2026)](https://doi.org/10.1038/s42005-026-02840-z), Table II: Z = 40, c = 4.9057 fm, a = 0.5259 fm.

| state | Beyer et al. [keV] | this code [keV] |
|---|---|---|
| 1s1/2 | 3645.980 | 3645.980 |
| 2s1/2 | 1022.283 | 1022.283 |
| 2p1/2 | 1149.163 | 1149.163 |
| 2p3/2 | 1128.390 | 1128.390 |
| 3p1/2 | 508.623 | 508.624 |
| 3p3/2 | 502.672 | 502.672 |
| 3d3/2 | 503.715 | 503.715 |
| 3d5/2 | 501.316 | 501.316 |


Figures and data can be regenerated in `test.ipynb`. For the usage of the code, please check the notebook as well for references.
