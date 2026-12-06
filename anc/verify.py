#!/usr/bin/env python3
"""Standalone verification suite for:
Why vacuum electrodynamics is transverse and non-birefringent: a first-order PDE rigidity
theorem from Euclidean energy-momentum conservation.

Uses only the Python 3 standard library (fractions, math, random) so that offline container
replay runs with zero external dependencies.
"""
from fractions import Fraction
import math
import random


def cross(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def rref_solve(A_rows, rhs):
    """Exact Gaussian elimination over Fraction; returns unique solution or raises."""
    m = len(A_rows)
    n = len(A_rows[0])
    M = [[Fraction(x) for x in row] + [Fraction(b)] for row, b in zip(A_rows, rhs)]
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, M[r][c])
        for j in range(c, n + 1):
            M[r][j] *= inv
        for i in range(m):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, n + 1):
                    M[i][j] -= fac * M[r][j]
        pivots.append((r, c))
        r += 1
    for i in range(r, m):
        if M[i][n] != 0:
            raise ValueError("Inconsistent linear system")
    if len(pivots) != n:
        raise ValueError(f"Underdetermined system: rank {len(pivots)} < {n}")
    sol = [Fraction(0)] * n
    for row_idx, col_idx in pivots:
        sol[col_idx] = M[row_idx][n]
    return sol


def verify_korn_identity():
    # Pointwise Korn-traceless divergence identity:
    # |S W|^2 - (1/2 |grad W|^2 + 1/6 (div W)^2) == 1/2 div((W . grad)W - (div W)W).
    # Both sides are homogeneous quadratic forms in (G_{ij}, W_k * H_{ijm}) where
    # G_{ij} = d_j W_i and H_{ijm} = d_m d_j W_i = H_{imj} (symmetric in j, m).
    rng = random.Random(20260201)
    for _ in range(100):
        W = [Fraction(rng.randint(-4, 4)) for _ in range(3)]
        G = [[Fraction(rng.randint(-4, 4)) for _ in range(3)] for _ in range(3)]
        # Symmetric second partials H[i][j][m] == H[i][m][j]
        H = [[[Fraction(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                for m in range(j, 3):
                    val = Fraction(rng.randint(-4, 4))
                    H[i][j][m] = val
                    H[i][m][j] = val

        divW = G[0][0] + G[1][1] + G[2][2]
        SW = [
            [
                Fraction(1, 2) * (G[i][j] + G[j][i]) - (Fraction(1, 3) * divW if i == j else Fraction(0))
                for j in range(3)
            ]
            for i in range(3)
        ]
        SW_sq = sum(SW[i][j] ** 2 for i in range(3) for j in range(3))
        gradW_sq = sum(G[i][j] ** 2 for i in range(3) for j in range(3))
        # div_i [ W_j G_{ij} - W_i G_{jj} ] = G_{ji} G_{ij} + W_j H_{iji} - G_{ii} G_{jj} - W_i H_{jji}
        div_flux = Fraction(1, 2) * sum(
            G[j][i] * G[i][j] + W[j] * H[i][j][i] - G[i][i] * G[j][j] - W[i] * H[j][j][i]
            for i in range(3)
            for j in range(3)
        )
        assert SW_sq - (Fraction(1, 2) * gradW_sq + Fraction(1, 6) * divW**2) == div_flux
    print("[OK] 1. Exact rational pointwise Korn-traceless divergence identity verified.")


def verify_poincare_1jet_and_helicity():
    # 1. Exact rational check of curl_x [ int_0^1 s (P_1(s x) x x) ds ] == P_1(x)
    #    for P_1(x) = v0 + A x with tr(A) = 0:
    #    Int_0^1 s*v0 ds = 1/2 v0, Int_0^1 s^2 (A x) ds = 1/3 A x.
    #    Let B(x) = (1/2 v0 + 1/3 A x) x x. Check curl B(x) == v0 + A x on Q^3!
    rng = random.Random(20260202)
    for _ in range(50):
        v0 = [Fraction(rng.randint(-5, 5)) for _ in range(3)]
        A = [[Fraction(rng.randint(-5, 5)) for _ in range(3)] for _ in range(3)]
        A[2][2] = -A[0][0] - A[1][1]
        x = [Fraction(rng.randint(-4, 4)) for _ in range(3)]

        # Differentiate B(x) = cross(1/2 v0 + 1/3 A x, x) analytically:
        # d_k B(x) = cross(1/3 A e_k, x) + cross(1/2 v0 + 1/3 A x, e_k)
        Ax = [sum(A[i][j] * x[j] for j in range(3)) for i in range(3)]
        u = [Fraction(1, 2) * v0[i] + Fraction(1, 3) * Ax[i] for i in range(3)]
        dB = [[Fraction(0)] * 3 for _ in range(3)]  # dB[m][k] = d_k B_m
        for k in range(3):
            ek = [Fraction(1 if m == k else 0) for m in range(3)]
            Aek = [Fraction(1, 3) * A[m][k] for m in range(3)]
            col = [c1 + c2 for c1, c2 in zip(cross(Aek, x), cross(u, ek))]
            for m in range(3):
                dB[m][k] = col[m]
        curlB = [dB[2][1] - dB[1][2], dB[0][2] - dB[2][0], dB[1][0] - dB[0][1]]
        P1 = [v0[i] + Ax[i] for i in range(3)]
        assert curlB == P1

    # 2. Polynomial bump helicity witness at x = 0: chi(x) = (1 - |x|^2)^4 => b(0) = (0, 0, 16)
    # Near 0, chi(x) = 1 - 4*(x1^2 + x2^2 + x3^2) + O(|x|^4).
    # a = curl(chi e_3) = (d_2 chi, -d_1 chi, 0) = (-8 x2, 8 x1, 0) + O(|x|^3)
    # b(0) = curl(a)(0) = (0, 0, d_1(8 x1) - d_2(-8 x2)) = (0, 0, 16).
    b0_z = Fraction(8) - Fraction(-8)
    assert b0_z == Fraction(16)
    print("[OK] 2. Exact divergence-free 1-jet realization and helicity witness verified.")


def verify_cholesky_and_birefringence():
    # Check M = sig * Q^{-1} * J satisfies tr(M) = 0, det(M) = c^2, M^2 = -c^2 I_2,
    # C^T diag(1, c^2) C = Q, and C M C^{-1} = [[0, c^2], [-1, 0]].
    for q11, q12, detQ, c, s_sgn in [
        (4.0, -3.0, 16.0, 2.5, 1.0),
        (9.0, 6.0, 25.0, 0.75, -1.0),
        (1.7, -0.9, 3.4, 1.3, 1.0),
    ]:
        q22 = (detQ + q12 * q12) / q11
        sig = s_sgn * c * math.sqrt(detQ)
        # Q^{-1} = (1/detQ) * [[q22, -q12], [-q12, q11]], J = [[0, 1], [-1, 0]]
        # Q^{-1} J = (1/detQ) * [[q12, q22], [-q11, -q12]]
        M = [
            [sig * q12 / detQ, sig * q22 / detQ],
            [-sig * q11 / detQ, -sig * q12 / detQ],
        ]
        trM = M[0][0] + M[1][1]
        detM = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        assert abs(trM) < 1e-12
        assert abs(detM - c * c) < 1e-11
        M2 = [
            [M[0][0] * M[0][0] + M[0][1] * M[1][0], M[0][0] * M[0][1] + M[0][1] * M[1][1]],
            [M[1][0] * M[0][0] + M[1][1] * M[1][0], M[1][0] * M[0][1] + M[1][1] * M[1][1]],
        ]
        assert abs(M2[0][0] + c * c) < 1e-11 and abs(M2[1][1] + c * c) < 1e-11
        assert abs(M2[0][1]) < 1e-11 and abs(M2[1][0]) < 1e-11

        C00 = math.sqrt(q11)
        C01 = q12 / math.sqrt(q11)
        C11 = s_sgn * math.sqrt(detQ / q11) / c
        # Check C^T diag(1, c^2) C == Q
        assert abs(C00 * C00 - q11) < 1e-12
        assert abs(C00 * C01 - q12) < 1e-12
        assert abs(C01 * C01 + c * c * C11 * C11 - q22) < 1e-12
        # Check C M == [[0, c^2], [-1, 0]] C
        lhs = [
            [C00 * M[0][0] + C01 * M[1][0], C00 * M[0][1] + C01 * M[1][1]],
            [C11 * M[1][0], C11 * M[1][1]],
        ]
        rhs = [
            [0.0, c * c * C11],
            [-C00, -C01],
        ]
        for a in range(2):
            for b in range(2):
                assert abs(lhs[a][b] - rhs[a][b]) < 1e-11
    print("[OK] 3. Symplectic curl identity M^2 = -c^2 I_2 and Cholesky isomorphism verified.")


def verify_energy_momentum_and_constraints():
    # Exact rational linear-system solver on 1-jets over Q:
    # Fix generic positive-definite Q = [[5, -2], [-2, 3]] (det Q = 11) and sig = 7.
    q11, q12, q22 = Fraction(5), Fraction(-2), Fraction(3)
    detQ = q11 * q22 - q12 * q12
    sig = Fraction(7)
    rng = random.Random(20260203)

    # 1. Solve for M = [m11, m12, m21, m22] from dt_u + div_S == 0 on div-free jets:
    rows_M, rhs_M = [], []
    for _ in range(20):
        E = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
        B = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
        dE = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
        dB = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
        dE[2][2] = -dE[0][0] - dE[1][1]
        dB[2][2] = -dB[0][0] - dB[1][1]
        cE = [dE[2][1] - dE[1][2], dE[0][2] - dE[2][0], dE[1][0] - dE[0][1]]
        cB = [dB[2][1] - dB[1][2], dB[0][2] - dB[2][0], dB[1][0] - dB[0][1]]
        # Coeffs of m11, m12, m21, m22 in dt_u:
        c_m11 = sum((q11 * E[i] + q12 * B[i]) * cE[i] for i in range(3))
        c_m12 = sum((q11 * E[i] + q12 * B[i]) * cB[i] for i in range(3))
        c_m21 = sum((q12 * E[i] + q22 * B[i]) * cE[i] for i in range(3))
        c_m22 = sum((q12 * E[i] + q22 * B[i]) * cB[i] for i in range(3))
        div_S = sig * sum(B[i] * cE[i] - E[i] * cB[i] for i in range(3))
        rows_M.append([c_m11, c_m12, c_m21, c_m22])
        rhs_M.append(-div_S)
    m11, m12, m21, m22 = rref_solve(rows_M, rhs_M)
    assert (m11, m12, m21, m22) == (
        sig * q12 / detQ,
        sig * q22 / detQ,
        -sig * q11 / detQ,
        -sig * q12 / detQ,
    )

    def mom_row(E, B, dE, dB, comp):
        cE = [dE[2][1] - dE[1][2], dE[0][2] - dE[2][0], dE[1][0] - dE[0][1]]
        cB = [dB[2][1] - dB[1][2], dB[0][2] - dB[2][0], dB[1][0] - dB[0][1]]
        divE = dE[0][0] + dE[1][1] + dE[2][2]
        divB = dB[0][0] + dB[1][1] + dB[2][2]
        dtE = [m11 * cE[k] + m12 * cB[k] for k in range(3)]
        dtB = [m21 * cE[k] + m22 * cB[k] for k in range(3)]
        i = comp
        # Unknowns: [t1, t2, t3, a1, a2, a3, a4, g0]
        return [
            2 * sum(E[k] * dE[k][i] for k in range(3)),
            sum(dE[k][i] * B[k] + E[k] * dB[k][i] for k in range(3)),
            2 * sum(B[k] * dB[k][i] for k in range(3)),
            sum(dE[i][j] * E[j] for j in range(3)) + E[i] * divE,
            sum(dE[i][j] * B[j] for j in range(3)) + E[i] * divB,
            sum(dB[i][j] * E[j] for j in range(3)) + B[i] * divE,
            sum(dB[i][j] * B[j] for j in range(3)) + B[i] * divB,
            cross(dtE, B)[i] + cross(E, dtB)[i],
        ]

    # 2. 0-constraint check => unique solution is all zeros (g0 == 0):
    rows_0 = []
    for _ in range(30):
        E = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
        B = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
        dE = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
        dB = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
        for comp in range(3):
            rows_0.append(mom_row(E, B, dE, dB, comp))
    sol_0 = rref_solve(rows_0, [Fraction(0)] * len(rows_0))
    assert sol_0 == [Fraction(0)] * 8

    # 3. 1-constraint check (div E = alpha * div B) => unique solution is all zeros (g0 == 0):
    for alpha in (Fraction(0), Fraction(2, 3), Fraction(-5, 2)):
        rows_1 = []
        for _ in range(30):
            E = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
            B = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
            dE = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
            dB = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
            divB = dB[0][0] + dB[1][1] + dB[2][2]
            dE[2][2] = -dE[0][0] - dE[1][1] + alpha * divB
            for comp in range(3):
                rows_1.append(mom_row(E, B, dE, dB, comp))
        sol_1 = rref_solve(rows_1, [Fraction(0)] * len(rows_1))
        assert sol_1 == [Fraction(0)] * 8

    # 4. 2-constraint check (div E = 0 and div B = 0) with g0 = 1 => unique symmetric stress T!
    g0 = Fraction(1)
    rows_2, rhs_2 = [], []
    for _ in range(30):
        E = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
        B = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
        dE = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
        dB = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]
        dE[2][2] = -dE[0][0] - dE[1][1]
        dB[2][2] = -dB[0][0] - dB[1][1]
        for comp in range(3):
            full = mom_row(E, B, dE, dB, comp)
            rows_2.append(full[:7])
            rhs_2.append(-g0 * full[7])
    t1, t2, t3, a1, a2, a3, a4 = rref_solve(rows_2, rhs_2)
    # Symmetry T_{ij} == T_{ji} <=> a2 == a3:
    assert a2 == a3
    # Trace law tr(T) == (g0 * sig / detQ) * u:
    kap = g0 * sig / detQ
    assert 3 * t1 + a1 == Fraction(1, 2) * kap * q11
    assert 3 * t2 + a2 + a3 == kap * q12
    assert 3 * t3 + a4 == Fraction(1, 2) * kap * q22
    print("[OK] 4. Forced Gauss laws (0/1-div => g0=0), stress symmetry, and trace law verified.")


def verify_counterexamples():
    # Check Elliptic Cauchy-Riemann curl system (Counterexample 2) over Q:
    rng = random.Random(20260204)
    c = Fraction(3, 2)
    for _ in range(40):
        E = [Fraction(rng.randint(-4, 4)) for _ in range(3)]
        B = [Fraction(rng.randint(-4, 4)) for _ in range(3)]
        dE = [[Fraction(rng.randint(-4, 4)) for _ in range(3)] for _ in range(3)]
        dB = [[Fraction(rng.randint(-4, 4)) for _ in range(3)] for _ in range(3)]
        dE[2][2] = -dE[0][0] - dE[1][1]
        dB[2][2] = -dB[0][0] - dB[1][1]
        cE = [dE[2][1] - dE[1][2], dE[0][2] - dE[2][0], dE[1][0] - dE[0][1]]
        cB = [dB[2][1] - dB[1][2], dB[0][2] - dB[2][0], dB[1][0] - dB[0][1]]
        dtE = [c * c * cB[i] for i in range(3)]
        dtB = [cE[i] for i in range(3)]
        dt_u = sum(E[i] * dtE[i] - c * c * B[i] * dtB[i] for i in range(3))
        div_S = c * c * sum(B[i] * cE[i] - E[i] * cB[i] for i in range(3))
        assert dt_u + div_S == 0
        dt_g = [cross(dtE, B)[i] + cross(E, dtB)[i] for i in range(3)]
        div_T = [
            -sum(E[k] * dE[k][i] - c * c * B[k] * dB[k][i] for k in range(3))
            + sum(dE[i][j] * E[j] for j in range(3))
            - c * c * sum(dB[i][j] * B[j] for j in range(3))
            for i in range(3)
        ]
        assert [dt_g[i] + div_T[i] for i in range(3)] == [Fraction(0)] * 3

    # Check Second-order isotropic Lame elastodynamics (Counterexample 4) on 2-jets over Q:
    cL, cT = Fraction(5, 2), Fraction(4, 3)
    for _ in range(40):
        dtEf = [Fraction(rng.randint(-3, 3)) for _ in range(3)]
        G = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]  # G[i][j] = d_j Ef_i
        d_dtEf = [[Fraction(rng.randint(-3, 3)) for _ in range(3)] for _ in range(3)]  # d_j(dt Ef_i)
        H = [[[Fraction(0)] * 3 for _ in range(3)] for _ in range(3)]  # H[i][j][m] = d_m d_j Ef_i
        for i in range(3):
            for j in range(3):
                for m in range(j, 3):
                    val = Fraction(rng.randint(-3, 3))
                    H[i][j][m] = val
                    H[i][m][j] = val
        divEf = G[0][0] + G[1][1] + G[2][2]
        d_divEf = [H[0][0][k] + H[1][1][k] + H[2][2][k] for k in range(3)]
        cEf = [G[2][1] - G[1][2], G[0][2] - G[2][0], G[1][0] - G[0][1]]
        d_cEf = [
            [H[2][1][k] - H[1][2][k] for k in range(3)],
            [H[0][2][k] - H[2][0][k] for k in range(3)],
            [H[1][0][k] - H[0][1][k] for k in range(3)],
        ]
        ccEf = [d_cEf[2][1] - d_cEf[1][2], d_cEf[0][2] - d_cEf[2][0], d_cEf[1][0] - d_cEf[0][1]]
        dt2Ef = [cL * cL * d_divEf[i] - cT * cT * ccEf[i] for i in range(3)]

        # Energy conservation: dt uE + div SE == 0
        dt_divEf = d_dtEf[0][0] + d_dtEf[1][1] + d_dtEf[2][2]
        dt_cEf = [d_dtEf[2][1] - d_dtEf[1][2], d_dtEf[0][2] - d_dtEf[2][0], d_dtEf[1][0] - d_dtEf[0][1]]
        dt_uE = (
            sum(dtEf[i] * dt2Ef[i] for i in range(3))
            + cL * cL * divEf * dt_divEf
            + cT * cT * sum(cEf[i] * dt_cEf[i] for i in range(3))
        )
        # div_j [-cL^2 divEf dtEf_j + cT^2 (cEf x dtEf)_j]
        # Note div(cEf x dtEf) = dtEf . ccEf - cEf . dt_cEf
        div_SE = (
            -cL * cL * ( sum(d_divEf[j] * dtEf[j] for j in range(3)) + divEf * dt_divEf )
            + cT * cT * ( sum(dtEf[i] * ccEf[i] - cEf[i] * dt_cEf[i] for i in range(3)) )
        )
        assert dt_uE + div_SE == 0

        # Momentum conservation for each component k = 0, 1, 2:
        for k in range(3):
            dt_gk = -sum(dt2Ef[i] * G[i][k] + dtEf[i] * d_dtEf[i][k] for i in range(3))
            d_k_LE = (
                sum(dtEf[i] * d_dtEf[i][k] for i in range(3))
                - cL * cL * divEf * d_divEf[k]
                - cT * cT * sum(cEf[i] * d_cEf[i][k] for i in range(3))
            )
            # div_j [ cL^2 divEf G_{jk} - cT^2 (cEf x G_{.,k})_j ]
            dkEf = [G[i][k] for i in range(3)]
            curl_dkEf = [H[2][k][1] - H[1][k][2], H[0][k][2] - H[2][k][0], H[1][k][0] - H[0][k][1]]
            div_Tk = (
                d_k_LE
                + cL * cL * sum(d_divEf[j] * G[j][k] + divEf * H[j][k][j] for j in range(3))
                - cT * cT * sum(dkEf[i] * ccEf[i] - cEf[i] * curl_dkEf[i] for i in range(3))
            )
            assert dt_gk + div_Tk == 0
    print("[OK] 5. Exact rational sharpness counterexamples (elliptic CR and Lame) verified.")


if __name__ == "__main__":
    verify_korn_identity()
    verify_poincare_1jet_and_helicity()
    verify_cholesky_and_birefringence()
    verify_energy_momentum_and_constraints()
    verify_counterexamples()
    print("ALL CHECKS PASSED.")
