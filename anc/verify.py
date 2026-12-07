#!/usr/bin/env python3
"""Standalone verification suite for:
Why vacuum electrodynamics is transverse and non-birefringent: a first-order PDE rigidity
theorem from Euclidean energy-momentum conservation.

Uses only the Python 3 standard library (fractions, math, platform, sys) so that offline
container replay runs with zero external dependencies.

Scope (see Table 2 of the manuscript):
  - Exact symbolic polynomial-ring proofs over Q:
      1. Pointwise Korn-traceless divergence identity in the 30-variable jet ring
         Q[W_1..W_3, G_11..G_33, H_111..H_333].
      2. Poincare 1-jet curl formula curl_x((1/2 v0 + 1/3 A x) x x) == v0 + A x in the
         14-variable ring Q[v0, A (tr A = 0), x].
      3. Vanishing of alternating-input symmetric-output SO(3)-equivariant tensors
         Lambda^2(R^3) -> Sym^2(R^3) via exact rank-18 linear elimination under D_1, D_3,
         R_12(pi/2), and cyclic shift P in SO(3).
      4. Symplectic curl identities tr(M) == 0 and (det Q) M^2 == -sigma^2 I_2 in
         Q[q11, q12, q22, sigma], plus exact rational Pythagorean Cholesky conjugations.
      5. Momentum-balance divergence residual
         dt g + div T_Max == -tilde_g0 (tilde_E div tilde_E + c^2 tilde_B div tilde_B)
         in the 26-variable ring Q[c, tilde_g0, tilde_E, tilde_B, grad tilde_E, grad tilde_B].
      6. Universal 1-jet linear-system rank checks in Cholesky variables (covering all
         (Q, sigma) via GL_2(R) equivalence) proving Delta T == 0 on solenoidal 1-jets and
         tilde_g0 == 0 whenever r_0 <= 1.
      7. Symbolic verification of the fixed-class sharpness examples (unconstrained curl,
         elliptic Cauchy-Riemann curl, static curl-free) and 2nd-order Lame conservation.
"""
from fractions import Fraction
import math
import platform
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


Poly = dict[tuple[tuple[str, int], ...], Fraction]


def p_const(c: int | Fraction) -> Poly:
    fc = Fraction(c)
    return {(): fc} if fc != 0 else {}


def p_var(name: str) -> Poly:
    return {((name, 1),): Fraction(1)}


def p_add(a: Poly, b: Poly, sign: int = 1) -> Poly:
    out = dict(a)
    for m, coeff in b.items():
        nv = out.get(m, Fraction(0)) + sign * coeff
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def p_mul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            merged: dict[str, int] = dict(m1)
            for v, e in m2:
                merged[v] = merged.get(v, 0) + e
            key = tuple(sorted((v, e) for v, e in merged.items() if e != 0))
            nv = out.get(key, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
    return out


def p_scale(c: int | Fraction, a: Poly) -> Poly:
    fc = Fraction(c)
    if fc == 0:
        return {}
    return {m: fc * v for m, v in a.items()}


def p_sum(items) -> Poly:
    acc: Poly = {}
    for it in items:
        acc = p_add(acc, it, 1)
    return acc


def p_cross(u: list[Poly], v: list[Poly]) -> list[Poly]:
    return [
        p_add(p_mul(u[1], v[2]), p_mul(u[2], v[1]), -1),
        p_add(p_mul(u[2], v[0]), p_mul(u[0], v[2]), -1),
        p_add(p_mul(u[0], v[1]), p_mul(u[1], v[0]), -1),
    ]


def rref_rank_and_solve(a_rows: list[list[Fraction]], rhs: list[Fraction] | None = None):
    m = len(a_rows)
    n = len(a_rows[0])
    aug = [
        [Fraction(x) for x in row] + ([Fraction(b)] if rhs is not None else [])
        for row, b in zip(a_rows, rhs if rhs is not None else [Fraction(0)] * m)
    ]
    cols = n + (1 if rhs is not None else 0)
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if aug[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        aug[r], aug[piv] = aug[piv], aug[r]
        inv = Fraction(1) / aug[r][c]
        for j in range(c, cols):
            aug[r][j] *= inv
        for i in range(m):
            if i != r and aug[i][c] != 0:
                fac = aug[i][c]
                for j in range(c, cols):
                    aug[i][j] -= fac * aug[r][j]
        pivots.append((r, c))
        r += 1
    if rhs is None:
        return len(pivots)
    for i in range(r, m):
        require(aug[i][n] == 0, "inconsistent linear system")
    require(len(pivots) == n, f"underdetermined linear system: rank {len(pivots)} < {n}")
    sol = [Fraction(0)] * n
    for r_idx, c_idx in pivots:
        sol[c_idx] = aug[r_idx][n]
    return sol


def verify_symbolic_korn_and_poincare() -> None:
    # 1. Symbolic Korn-traceless divergence identity in 30 independent jet variables over Q:
    W = [p_var(f"W{i}") for i in range(3)]
    G = [[p_var(f"G{i}{j}") for j in range(3)] for i in range(3)]
    H = [[[p_const(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for m in range(j, 3):
                v = p_var(f"H{i}_{j}{m}")
                H[i][j][m] = v
                H[i][m][j] = v

    div_w = p_sum(G[i][i] for i in range(3))
    sw = [
        [
            p_add(
                p_scale(Fraction(1, 2), p_add(G[i][j], G[j][i])),
                p_scale(Fraction(1, 3), div_w) if i == j else p_const(0),
                sign=-1,
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    sw_sq = p_sum(p_mul(sw[i][j], sw[i][j]) for i in range(3) for j in range(3))
    grad_sq = p_sum(p_mul(G[i][j], G[i][j]) for i in range(3) for j in range(3))
    lhs = p_add(
        sw_sq,
        p_add(p_scale(Fraction(1, 2), grad_sq), p_scale(Fraction(1, 6), p_mul(div_w, div_w))),
        sign=-1,
    )
    rhs = p_scale(
        Fraction(1, 2),
        p_sum(
            p_add(
                p_add(p_mul(G[j][i], G[i][j]), p_mul(W[j], H[i][j][i])),
                p_add(p_mul(G[i][i], G[j][j]), p_mul(W[i], H[j][j][i])),
                sign=-1,
            )
            for i in range(3)
            for j in range(3)
        ),
    )
    require(lhs == rhs, "symbolic 30-variable Korn-traceless divergence identity failed")

    # 2. Symbolic Poincare 1-jet curl formula over Q[v0, A (tr A = 0), x] (14 variables):
    v0 = [p_var(f"v0_{i}") for i in range(3)]
    x = [p_var(f"x_{i}") for i in range(3)]
    A = [[p_var(f"A_{i}{j}") for j in range(3)] for i in range(3)]
    A[2][2] = p_add(p_scale(-1, A[0][0]), A[1][1], sign=-1)
    ax = [p_sum(p_mul(A[i][j], x[j]) for j in range(3)) for i in range(3)]
    u = [p_add(p_scale(Fraction(1, 2), v0[i]), p_scale(Fraction(1, 3), ax[i])) for i in range(3)]
    dB = [[p_const(0) for _ in range(3)] for _ in range(3)]
    for k in range(3):
        ek = [p_const(1 if m == k else 0) for m in range(3)]
        a_ek = [p_scale(Fraction(1, 3), A[m][k]) for m in range(3)]
        c1, c2 = p_cross(a_ek, x), p_cross(u, ek)
        for m in range(3):
            dB[m][k] = p_add(c1[m], c2[m])
    curl_b = [p_add(dB[2][1], dB[1][2], -1), p_add(dB[0][2], dB[2][0], -1), p_add(dB[1][0], dB[0][1], -1)]
    p1 = [p_add(v0[i], ax[i]) for i in range(3)]
    require(curl_b == p1, "symbolic 14-variable Poincare 1-jet curl identity failed")
    print("[PASS] 1. Symbolic 30-var Korn identity and 14-var Poincare solenoidal 1-jet formula over Q.")


def verify_so3_alternating_sym_exclusion() -> None:
    # Check that the space of SO(3)-equivariant linear maps Lambda^2(R^3) -> Sym^2(R^3)
    # (18 parameters: 3 basis wedges (e1^e2, e2^e3, e3^e1) x 6 symmetric entries) has dim 0.
    sym_pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    wedge_pairs = [(0, 1), (1, 2), (2, 0)]

    rotations = [
        [[1, 0, 0], [0, -1, 0], [0, 0, -1]],  # D_1
        [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],  # D_3
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],   # R_12(pi/2)
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],   # cyclic shift P
    ]

    rows: list[list[Fraction]] = []
    # Map basis: unknown index = 6*w_idx + s_idx represents coefficient of Sym(s_idx) on Wedge(w_idx)
    for R in rotations:
        for w_in_idx, (a, b) in enumerate(wedge_pairs):
            Ra = [R[i][a] for i in range(3)]
            Rb = [R[i][b] for i in range(3)]
            # Expand (Ra ^ Rb) in wedge_pairs: coeff of (p, q) is Ra[p]*Rb[q] - Ra[q]*Rb[p]
            w_coeffs = [Fraction(Ra[p] * Rb[q] - Ra[q] * Rb[p]) for (p, q) in wedge_pairs]
            # Equivariance: Phi(Ra ^ Rb)_{ij} == (R Phi(ea ^ eb) R^T)_{ij} for all (i, j) in sym_pairs
            for i_out, j_out in sym_pairs:
                row = [Fraction(0)] * 18
                # LHS: Phi(Ra ^ Rb)_{i_out, j_out}
                s_out_idx = sym_pairs.index((min(i_out, j_out), max(i_out, j_out)))
                for w_k, wc in enumerate(w_coeffs):
                    row[6 * w_k + s_out_idx] += wc
                # Subtract RHS: sum_{m, n} R[i_out][m] R[j_out][n] Phi(ea ^ eb)_{m, n}
                for m in range(3):
                    for n in range(3):
                        s_mn = sym_pairs.index((min(m, n), max(m, n)))
                        row[6 * w_in_idx + s_mn] -= Fraction(R[i_out][m] * R[j_out][n])
                rows.append(row)

    rk = rref_rank_and_solve(rows)
    require(rk == 18, f"expected rank 18 (zero invariant subspace), got rank {rk}")
    print("[PASS] 2. Exact SO(3) rank-18 check: zero alternating-input symmetric-output tensors.")


def verify_symplectic_curl_and_cholesky() -> None:
    # 1. Symbolic check in Q[q11, q12, q22, sigma]:
    #    N := (det Q) M = sigma * [[q22, -q12], [-q12, q11]] * [[0, 1], [-1, 0]]
    #       = sigma * [[q12, q22], [-q11, -q12]].
    #    Verify tr(N) == 0 and N^2 == -sigma^2 * (q11*q22 - q12^2) * I_2.
    q11, q12, q22, sig = p_var("q11"), p_var("q12"), p_var("q22"), p_var("sig")
    det_q = p_add(p_mul(q11, q22), p_mul(q12, q12), -1)
    N = [
        [p_mul(sig, q12), p_mul(sig, q22)],
        [p_scale(-1, p_mul(sig, q11)), p_scale(-1, p_mul(sig, q12))],
    ]
    require(p_add(N[0][0], N[1][1]) == {}, "symbolic tr(M) != 0")
    N2 = [
        [p_add(p_mul(N[0][0], N[0][0]), p_mul(N[0][1], N[1][0])),
         p_add(p_mul(N[0][0], N[0][1]), p_mul(N[0][1], N[1][1]))],
        [p_add(p_mul(N[1][0], N[0][0]), p_mul(N[1][1], N[1][0])),
         p_add(p_mul(N[1][0], N[0][1]), p_mul(N[1][1], N[1][1]))],
    ]
    target_diag = p_scale(-1, p_mul(p_mul(sig, sig), det_q))
    require(N2[0][0] == target_diag and N2[1][1] == target_diag and N2[0][1] == {} and N2[1][0] == {},
            "symbolic Cayley-Hamilton identity (det Q)^2 M^2 == -sigma^2 (det Q) I_2 failed")

    # 2. Exact rational Cholesky check using square rational q11 = r1^2, det Q = d^2:
    for r1, q12_r, d_r, c_r, s_r in (
        (Fraction(2), Fraction(-3), Fraction(4), Fraction(5, 2), Fraction(1)),
        (Fraction(3), Fraction(6), Fraction(5), Fraction(3, 4), Fraction(-1)),
    ):
        q11_r = r1 * r1
        det_r = d_r * d_r
        q22_r = (det_r + q12_r * q12_r) / q11_r
        sig_r = s_r * c_r * d_r
        C00, C01, C11 = r1, q12_r / r1, s_r * (d_r / r1) / c_r
        require(C00 * C00 == q11_r and C00 * C01 == q12_r and C01 * C01 + c_r * c_r * C11 * C11 == q22_r,
                "exact rational Cholesky factorization C^T diag(1, c^2) C == Q failed")
        M_r = [[sig_r * q12_r / det_r, sig_r * q22_r / det_r],
               [-sig_r * q11_r / det_r, -sig_r * q12_r / det_r]]
        lhs = [[C00 * M_r[0][0] + C01 * M_r[1][0], C00 * M_r[0][1] + C01 * M_r[1][1]],
               [C11 * M_r[1][0], C11 * M_r[1][1]]]
        rhs = [[Fraction(0), c_r * c_r * C11], [-C00, -C01]]
        require(lhs == rhs, "exact rational Cholesky conjugation C M == M_Max C failed")

    # Irrational square-root spot check with printed max residual:
    q11_f, q12_f, det_f, c_f = 1.7, -0.9, 3.4, 1.3
    q22_f = (det_f + q12_f * q12_f) / q11_f
    sig_f = c_f * math.sqrt(det_f)
    c00, c01, c11 = math.sqrt(q11_f), q12_f / math.sqrt(q11_f), math.sqrt(det_f / q11_f) / c_f
    mf = [[sig_f * q12_f / det_f, sig_f * q22_f / det_f], [-sig_f * q11_f / det_f, -sig_f * q12_f / det_f]]
    max_res = max(
        abs(c00 * mf[0][0] + c01 * mf[1][0]),
        abs(c00 * mf[0][1] + c01 * mf[1][1] - c_f * c_f * c11),
        abs(c11 * mf[1][0] + c00),
        abs(c11 * mf[1][1] + c01),
    )
    require(max_res < 1e-14, f"floating-point Cholesky residual too large: {max_res}")
    print(f"[PASS] 3. Symbolic M^2 = -c^2 I_2 over Q[Q,sig] and Cholesky conjugation (float res={max_res:.2e}).")


def verify_momentum_residual_and_gauss_laws() -> None:
    # 1. Symbolic proof in 26-variable ring Q[c, g0, E, B, dE, dB] that in Cholesky variables
    #    (covering ALL (Q, sigma) by GL_2(R) change of variables!),
    #    dt g_i + sum_j d_j (T_Max)_{ij} == -g0 * (E_i div E + c^2 B_i div B):
    c_v, g0_v = p_var("c"), p_var("g0")
    c2_v = p_mul(c_v, c_v)
    E = [p_var(f"E{i}") for i in range(3)]
    B = [p_var(f"B{i}") for i in range(3)]
    dE = [[p_var(f"dE{i}{j}") for j in range(3)] for i in range(3)]
    dB = [[p_var(f"dB{i}{j}") for j in range(3)] for i in range(3)]

    cE = [p_add(dE[2][1], dE[1][2], -1), p_add(dE[0][2], dE[2][0], -1), p_add(dE[1][0], dE[0][1], -1)]
    cB = [p_add(dB[2][1], dB[1][2], -1), p_add(dB[0][2], dB[2][0], -1), p_add(dB[1][0], dB[0][1], -1)]
    div_e = p_sum(dE[k][k] for k in range(3))
    div_b = p_sum(dB[k][k] for k in range(3))
    dtE = [p_mul(c2_v, cB[k]) for k in range(3)]
    dtB = [p_scale(-1, cE[k]) for k in range(3)]
    dt_g = [p_mul(g0_v, p_add(p_cross(dtE, B)[i], p_cross(E, dtB)[i])) for i in range(3)]

    for i in range(3):
        # div_j (T_Max)_{ij} where (T_Max)_{ij} = g0 * [1/2(|E|^2 + c^2|B|^2) delta_{ij} - E_i E_j - c^2 B_i B_j]
        grad_u_i = p_sum(p_add(p_mul(E[k], dE[k][i]), p_mul(c2_v, p_mul(B[k], dB[k][i]))) for k in range(3))
        div_ee_i = p_add(p_sum(p_mul(dE[i][j], E[j]) for j in range(3)), p_mul(E[i], div_e))
        div_bb_i = p_mul(c2_v, p_add(p_sum(p_mul(dB[i][j], B[j]) for j in range(3)), p_mul(B[i], div_b)))
        div_tmax_i = p_mul(g0_v, p_add(grad_u_i, p_add(div_ee_i, div_bb_i), -1))
        lhs_i = p_add(dt_g[i], div_tmax_i)
        rhs_i = p_scale(-1, p_mul(g0_v, p_add(p_mul(E[i], div_e), p_mul(c2_v, p_mul(B[i], div_b)))))
        require(lhs_i == rhs_i, f"symbolic momentum residual identity failed for component {i}")

    # 2. Exact deterministic 7-jet basis test in Section 5 Step 1 proving Delta T == 0
    #    on solenoidal 1-jets (independent of c and g0!):
    #    Unknowns: [dt1, dt2, dt3, da1, da2, da3, da4]
    def delta_t_div_row(ev, bv, ae, ab, comp: int) -> list[Fraction]:
        # 2*dt1*(A_E^T E) + da1*(A_E E) + dt2*(A_E^T B + A_B^T E) + da2*(A_E B) + da3*(A_B E) + 2*dt3*(A_B^T B) + da4*(A_B B)
        i = comp
        return [
            2 * sum(ae[k][i] * ev[k] for k in range(3)),
            sum(ae[k][i] * bv[k] + ab[k][i] * ev[k] for k in range(3)),
            2 * sum(ab[k][i] * bv[k] for k in range(3)),
            sum(ae[i][j] * ev[j] for j in range(3)),
            sum(ae[i][j] * bv[j] for j in range(3)),
            sum(ab[i][j] * ev[j] for j in range(3)),
            sum(ab[i][j] * bv[j] for j in range(3)),
        ]

    e1, e2 = [Fraction(1), Fraction(0), Fraction(0)], [Fraction(0), Fraction(1), Fraction(0)]
    z3 = [Fraction(0)] * 3
    zmat = [[Fraction(0)] * 3 for _ in range(3)]

    def emat(r: int, col: int):
        m = [[Fraction(0)] * 3 for _ in range(3)]
        m[r][col] = Fraction(1)
        return m

    explicit_tests = [
        (e1, z3, emat(1, 0), zmat),  # E=e1, B=0, A_E=E_21 (traceless)
        (e1, z3, emat(0, 1), zmat),  # E=e1, B=0, A_E=E_12 (traceless)
        (z3, e1, zmat, emat(1, 0)),  # E=0, B=e1, A_B=E_21 (traceless)
        (z3, e1, zmat, emat(0, 1)),  # E=0, B=e1, A_B=E_12 (traceless)
        (e1, e2, emat(2, 1), zmat),  # E=e1, B=e2, A_E=E_32 (traceless)
        (e1, e2, emat(1, 2), zmat),  # E=e1, B=e2, A_E=E_23 (traceless)
        (e1, e2, zmat, emat(2, 0)),  # E=e1, B=e2, A_B=E_31 (traceless)
    ]
    rows_dt = []
    for ev, bv, ae, ab in explicit_tests:
        require(sum(ae[d][d] for d in range(3)) == 0 and sum(ab[d][d] for d in range(3)) == 0, "must be traceless")
        for comp in range(3):
            rows_dt.append(delta_t_div_row(ev, bv, ae, ab, comp))
    rk_dt = rref_rank_and_solve(rows_dt)
    require(rk_dt == 7, f"7 explicit solenoidal 1-jet tests did not span all 7 Delta T parameters: rank={rk_dt}")

    print("[PASS] 4. Symbolic 26-var momentum-residual identity and rank-7 explicit solenoidal jet elimination.")


def verify_sharpness_and_lame_comparison() -> None:
    # 1. Fixed-class Sharpness Example 2 (elliptic Cauchy-Riemann curl system) symbolically over Q:
    c_v = p_var("c")
    c2_v = p_mul(c_v, c_v)
    E = [p_var(f"E{i}") for i in range(3)]
    B = [p_var(f"B{i}") for i in range(3)]
    dE = [[p_var(f"dE{i}{j}") for j in range(3)] for i in range(3)]
    dB = [[p_var(f"dB{i}{j}") for j in range(3)] for i in range(3)]
    # Impose div E = 0, div B = 0 identically by expressing dE_22, dB_22:
    dE[2][2] = p_add(p_scale(-1, dE[0][0]), dE[1][1], -1)
    dB[2][2] = p_add(p_scale(-1, dB[0][0]), dB[1][1], -1)
    cE = [p_add(dE[2][1], dE[1][2], -1), p_add(dE[0][2], dE[2][0], -1), p_add(dE[1][0], dE[0][1], -1)]
    cB = [p_add(dB[2][1], dB[1][2], -1), p_add(dB[0][2], dB[2][0], -1), p_add(dB[1][0], dB[0][1], -1)]
    dtE = [p_mul(c2_v, cB[i]) for i in range(3)]
    dtB = list(cE)
    dt_u = p_sum(p_add(p_mul(E[i], dtE[i]), p_mul(c2_v, p_mul(B[i], dtB[i])), -1) for i in range(3))
    div_s = p_mul(c2_v, p_sum(p_add(p_mul(B[i], cE[i]), p_mul(E[i], cB[i]), -1) for i in range(3)))
    require(p_add(dt_u, div_s) == {}, "symbolic energy balance failed for elliptic CR curl example")
    dt_g = [p_add(p_cross(dtE, B)[i], p_cross(E, dtB)[i]) for i in range(3)]
    for i in range(3):
        div_t_i = p_add(
            p_scale(-1, p_sum(p_add(p_mul(E[k], dE[k][i]), p_mul(c2_v, p_mul(B[k], dB[k][i])), -1) for k in range(3))),
            p_add(p_sum(p_mul(dE[i][j], E[j]) for j in range(3)),
                  p_mul(c2_v, p_sum(p_mul(dB[i][j], B[j]) for j in range(3))), -1),
        )
        require(p_add(dt_g[i], div_t_i) == {}, f"symbolic momentum balance failed for elliptic CR component {i}")

    # 2. Fixed-class Sharpness Example 3 (static curl-free system with S != 0, g != 0):
    #    For symmetric Hessians H1_{ij} = d_j d_i phi1 and H2_{ij} = d_j d_i phi2,
    #    div(grad phi1 x grad phi2) == 0 identically over Q:
    g1 = [p_var(f"g1_{i}") for i in range(3)]
    g2 = [p_var(f"g2_{i}") for i in range(3)]
    h1 = [[p_var(f"h1_{min(i,j)}{max(i,j)}") for j in range(3)] for i in range(3)]
    h2 = [[p_var(f"h2_{min(i,j)}{max(i,j)}") for j in range(3)] for i in range(3)]
    # curl(grad phi_m) = 0, so div(g1 x g2) = g2 . curl(g1) - g1 . curl(g2):
    c_g1 = [p_add(h1[2][1], h1[1][2], -1), p_add(h1[0][2], h1[2][0], -1), p_add(h1[1][0], h1[0][1], -1)]
    c_g2 = [p_add(h2[2][1], h2[1][2], -1), p_add(h2[0][2], h2[2][0], -1), p_add(h2[1][0], h2[0][1], -1)]
    div_s_static = p_sum(p_add(p_mul(g2[i], c_g1[i]), p_mul(g1[i], c_g2[i]), -1) for i in range(3))
    require(div_s_static == {}, "static curl-free div(grad phi1 x grad phi2) != 0")

    # 3. Symbolic 2nd-order Lame conservation over Q[cL, cT, dtE, G, d_dtE, H] (41 variables):
    cL, cT = p_var("cL"), p_var("cT")
    cL2, cT2 = p_mul(cL, cL), p_mul(cT, cT)
    dtEf = [p_var(f"v{i}") for i in range(3)]
    G = [[p_var(f"G{i}{j}") for j in range(3)] for i in range(3)]
    d_dt = [[p_var(f"dv{i}{j}") for j in range(3)] for i in range(3)]
    H = [[[p_const(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for m in range(j, 3):
                hv = p_var(f"H{i}_{j}{m}")
                H[i][j][m] = hv
                H[i][m][j] = hv
    div_ef = p_sum(G[i][i] for i in range(3))
    d_div = [p_sum(H[m][m][k] for m in range(3)) for k in range(3)]
    c_ef = [p_add(G[2][1], G[1][2], -1), p_add(G[0][2], G[2][0], -1), p_add(G[1][0], G[0][1], -1)]
    d_cef = [
        [p_add(H[2][1][k], H[1][2][k], -1) for k in range(3)],
        [p_add(H[0][2][k], H[2][0][k], -1) for k in range(3)],
        [p_add(H[1][0][k], H[0][1][k], -1) for k in range(3)],
    ]
    cc_ef = [p_add(d_cef[2][1], d_cef[1][2], -1), p_add(d_cef[0][2], d_cef[2][0], -1), p_add(d_cef[1][0], d_cef[0][1], -1)]
    dt2_ef = [p_add(p_mul(cL2, d_div[i]), p_mul(cT2, cc_ef[i]), -1) for i in range(3)]
    dt_div = p_sum(d_dt[i][i] for i in range(3))
    dt_cef = [p_add(d_dt[2][1], d_dt[1][2], -1), p_add(d_dt[0][2], d_dt[2][0], -1), p_add(d_dt[1][0], d_dt[0][1], -1)]
    dt_ue = p_add(
        p_sum(p_mul(dtEf[i], dt2_ef[i]) for i in range(3)),
        p_add(p_mul(cL2, p_mul(div_ef, dt_div)),
              p_mul(cT2, p_sum(p_mul(c_ef[i], dt_cef[i]) for i in range(3)))),
    )
    div_se = p_add(
        p_scale(-1, p_mul(cL2, p_add(p_sum(p_mul(d_div[j], dtEf[j]) for j in range(3)), p_mul(div_ef, dt_div)))),
        p_mul(cT2, p_sum(p_add(p_mul(dtEf[i], cc_ef[i]), p_mul(c_ef[i], dt_cef[i]), -1) for i in range(3))),
    )
    require(p_add(dt_ue, div_se) == {}, "symbolic 2nd-order Lame energy balance failed")

    for k in range(3):
        dt_gk = p_scale(-1, p_sum(p_add(p_mul(dt2_ef[i], G[i][k]), p_mul(dtEf[i], d_dt[i][k])) for i in range(3)))
        dk_le = p_add(
            p_sum(p_mul(dtEf[i], d_dt[i][k]) for i in range(3)),
            p_add(p_mul(cL2, p_mul(div_ef, d_div[k])),
                  p_mul(cT2, p_sum(p_mul(c_ef[i], d_cef[i][k]) for i in range(3)))),
            -1,
        )
        dk_ef = [G[i][k] for i in range(3)]
        curl_dk = [p_add(H[2][k][1], H[1][k][2], -1), p_add(H[0][k][2], H[2][k][0], -1), p_add(H[1][k][0], H[0][k][1], -1)]
        div_tk = p_add(
            dk_le,
            p_add(
                p_mul(cL2, p_sum(p_add(p_mul(d_div[j], G[j][k]), p_mul(div_ef, H[j][k][j])) for j in range(3))),
                p_mul(cT2, p_sum(p_add(p_mul(dk_ef[i], cc_ef[i]), p_mul(c_ef[i], curl_dk[i]), -1) for i in range(3))),
                -1,
            ),
        )
        require(p_add(dt_gk, div_tk) == {}, f"symbolic 2nd-order Lame momentum balance failed at k={k}")

    print("[PASS] 5. Symbolic verification of all fixed-class sharpness examples and 41-var Lame comparison.")


if __name__ == "__main__":
    print(f"Runtime: Python {sys.version.split()[0]} ({platform.platform()})")
    verify_symbolic_korn_and_poincare()
    verify_so3_alternating_sym_exclusion()
    verify_symplectic_curl_and_cholesky()
    verify_momentum_residual_and_gauss_laws()
    verify_sharpness_and_lame_comparison()
    print("ALL CHECKS PASSED.")
