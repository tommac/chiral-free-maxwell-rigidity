# Why vacuum electrodynamics is transverse and non-birefringent: a first-order PDE rigidity theorem from Euclidean energy–momentum conservation

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902767.svg)](https://doi.org/10.5281/zenodo.24902767)

## Abstract

The Faraday and Amp\`ere–Maxwell curl equations $\partial_t E=c^2\nabla\times B$, $\partial_t B=-\nabla\times E$ already define a well-posed $6\times 6$ symmetric hyperbolic system on $\mathbb{R}^{1+3}$ that conserves Poynting's energy $\partial_t u+\nabla\cdot S=0$ without requiring the Gauss laws $\nabla\cdot E=0$ and $\nabla\cdot B=0$. Working purely in Euclidean $\mathbb{R}\times\mathbb{R}^3$—assuming neither Lorentz boosts, nor gauge potentials, nor spatial parity $O(3)$, nor stress-tensor symmetry, nor any Maxwell equation a priori—we classify all non-static constant-coefficient $SO(3)$-covariant homogeneous first-order Cauchy-constrained linear PDE systems on $(E,B)\in C^\infty(\mathbb{R}\times\mathbb{R}^3;\mathbb{R}^6)$ that conserve a positive-definite quadratic energy $\partial_t u+\nabla\cdot S=0$ and a nontrivial quadratic momentum $\partial_t g+\nabla\cdot T=0$ ($g\not\equiv 0$). We prove four results: (1) all spin-$2$ and spin-$1$ spatial constraints are impossible, whereas both spin-$0$ Gauss laws $\nabla\cdot E=0$ and $\nabla\cdot B=0$ are uniquely forced by momentum conservation; (2) even without parity, an explicit upper-triangular Cholesky matrix $C\in GL_2(\mathbb{R})$ maps every such system onto the exact four vacuum Maxwell equations with wave speed $c=|\sigma|/\sqrt{\det Q}>0$, forbidding chiral vacuum birefringence; (3) stress symmetry $T_{ij}=T_{ji}$, the trace law $\operatorname{tr}(T)=\kappa u$, and the sharp causal bound $|S|\le c\,u$ hold automatically; and (4) $O(3)$ parity diagonalizes $C$ to a pure choice of units $(\varepsilon_0,\mu_0)$. Four counterexamples show that each axiom is sharp.

## What was done

- Complete classification (Theorem 1) of non-static constant-coefficient SO(3)-covariant homogeneous first-order Cauchy-constrained linear PDEs on (E, B) in R^(1+3) conserving a positive-definite quadratic energy density and a nontrivial quadratic momentum density, without assuming Lorentz boosts, gauge potentials, spatial parity O(3), or stress symmetry.
- Elimination of all spin-2 and spin-1 spatial Cauchy constraints via a pointwise Korn-traceless divergence identity and compactly supported divergence-free 1-jet and helicity witnesses, while proving that momentum conservation uniquely forces both spin-0 Gauss laws div E = 0 and div B = 0.
- Symplectic curl identity M^2 = -c^2 I_2 and explicit upper-triangular Cholesky equivalence C in GL_2(R) mapping every chiral SO(3)-covariant conserved two-vector system onto the standard vacuum Maxwell equations at a single isotropic speed c > 0 (forbidding chiral vacuum birefringence), plus automatic stress symmetry T_ij = T_ji, trace law tr(T) = kappa u, and |S| <= c u.
- Four explicit sharpness counterexamples (Theorem 2) dropping momentum conservation, positive definiteness of u, non-triviality of g, or first-order PDE order (isotropic Lame elastodynamics with c_L != c_T).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking the Korn-traceless divergence identity, 1-jet and helicity witnesses, Cholesky curl equivalence, exact rational 1-jet linear-system solves for 0/1/2 divergence constraints, and the sharpness counterexamples. |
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
  doi    = {10.5281/zenodo.24902767},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
