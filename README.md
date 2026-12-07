# Why vacuum electrodynamics is transverse and non-birefringent: a first-order PDE rigidity theorem from Euclidean energy–momentum conservation

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24954994.svg)](https://doi.org/10.5281/zenodo.24954994)

## Abstract

The Faraday and Amp\`ere–Maxwell curl equations $\partial_t E=c^2\nabla\times B$, $\partial_t B=-\nabla\times E$ already define a well-posed $6\times 6$ symmetric hyperbolic system on $\mathbb{R}^{1+3}$ conserving Poynting's energy $\partial_t u+\nabla\cdot S=0$ without the Gauss laws $\nabla\cdot E=0$ and $\nabla\cdot B=0$. Working in Euclidean $\mathbb{R}\times\mathbb{R}^3$—without Lorentz boosts, gauge potentials, spatial parity $O(3)$, or stress symmetry—we classify all non-static constant-coefficient $SO(3)$-covariant homogeneous first-order Cauchy-constrained linear PDE systems on $(E,B)$ whose compactly supported admissible data conserve a positive-definite derivative-free quadratic energy $(u,S)$ and a nontrivial derivative-free quadratic momentum $(g,T)$ of $(E,B)$ alone. We prove: (1) decomposing the space of realized gradients shows that spin-$2$ and spin-$1$ constraints are impossible, while momentum balance forces both Gauss laws $\nabla\cdot E=0$ and $\nabla\cdot B=0$ on admissible data (and algebraically on all smooth fields); (2) an explicit upper-triangular Cholesky matrix $C\in\operatorname{GL}_2(\mathbb{R})$ maps every such system onto the four vacuum Maxwell equations at speed $c=|\sigma|/\sqrt{\det Q}>0$, excluding chiral birefringence; (3) for each fixed momentum scale $g_0\ne 0$, $T$ is unique, symmetric ($T_{ij}=T_{ji}$), satisfies $\operatorname{tr}(T)=\kappa u$, and obeys $|S|\le c\,u$; and (4) $O(3)$ parity kills the chiral cross-term $q_{12}=0$, reducing to SI form once wave speed and flux orientation are fixed. Three fixed-class counterexamples and a second-order Lam\'e comparison delimit the hypotheses.

## What was done

- Classification (Theorem 1) of non-static constant-coefficient SO(3)-covariant homogeneous first-order Cauchy-constrained linear PDEs on (E, B) in R^(1+3) whose compactly supported admissible data conserve a positive-definite derivative-free quadratic energy (u, S) and a nontrivial derivative-free quadratic momentum (g, T) of (E, B) alone, without assuming Lorentz boosts, gauge potentials, spatial parity O(3), or stress symmetry, and with direct comparison to Maxwell conservation-law classifications (Anco-Pohjanpelto) and premetric constitutive electrodynamics.
- Realized-gradient Schur reduction (Lemma 2) on H = {(grad E_0(0), grad B_0(0)) : (E_0, B_0) in D_c} (without assuming SO(3)-covariance of the constraint rows), complete 7-parameter tensor proof excluding alternating-input symmetric-output maps Lambda^2(R^3) -> Sym^2(R^3) (Lemma 1(3)), elimination of spin-2 and spin-1 constraints, and proof that momentum balance forces both Gauss laws div E = 0 and div B = 0 on D_c and algebraically on all smooth fields.
- Symplectic curl identity M^2 = -c^2 I_2 and explicit upper-triangular Cholesky equivalence C in GL_2(R) mapping every chiral SO(3)-covariant conserved two-vector system onto the four vacuum Maxwell equations at speed c > 0 (excluding chiral vacuum birefringence), plus stress uniqueness for fixed momentum scale g_0 != 0, stress symmetry T_ij = T_ji, trace law tr(T) = kappa u, and |S| <= c u.
- Fixed-class sharpness (Proposition 5) dropping momentum conservation, positive-definiteness of u, or non-staticity M(grad)|_{D_c} != 0 (while keeping nontrivial g != 0), paired with a separate comparison to second-order Lame elastodynamics with derivative-dependent currents (Remark 6).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 symbolic polynomial-ring and exact-rank verification suite (standard library only; under a second) checking the 30-variable Korn identity, 14-variable Poincare 1-jet curl formula, rank-18 exclusion of alternating symmetric SO(3) tensors, symbolic M^2 = -c^2 I_2, 26-variable momentum residual and rank-7 solenoidal jet elimination in Cholesky coordinates, and symbolic fixed-class and 41-variable Lame conservation. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026maxwellrigidity,
  author = {Maciejewski, Tom},
  title  = {Why vacuum electrodynamics is transverse and non-birefringent: a first-order {PDE} rigidity theorem from {Euclidean} energy–momentum conservation},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24954994},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
