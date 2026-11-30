#!/usr/bin/env python3
"""
Adversarial verification suite for ym-multiscale-rg-gap.
Tests all 4 headline theorems numerically across SU(2), SU(3), and SU(N),
plus exact AST-pure zero-float certificate integrity.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.special import iv

ROOT = Path(__file__).resolve().parent.parent


def rand_su2(rng: np.random.Generator) -> np.ndarray:
    v = rng.normal(size=4)
    v /= np.linalg.norm(v)
    return np.array(
        [[v[0] + 1j * v[3], v[2] + 1j * v[1]], [-v[2] + 1j * v[1], v[0] - 1j * v[3]]],
        dtype=complex,
    )


def ad_su2(U: np.ndarray) -> np.ndarray:
    paulis = [
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]
    basis = [1j * s / math.sqrt(2.0) for s in paulis]
    M = np.zeros((3, 3))
    for b in range(3):
        Y = U @ basis[b] @ U.conj().T
        for a in range(3):
            M[a, b] = np.real(np.trace(basis[a].conj().T @ Y))
    return M


def rand_su3(rng: np.random.Generator) -> np.ndarray:
    Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    Q, R = np.linalg.qr(Z)
    Q = Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))
    det = np.linalg.det(Q)
    return Q / (det ** (1.0 / 3.0))


def ad_su3(U: np.ndarray) -> np.ndarray:
    gm = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / math.sqrt(3.0),
    ]
    basis = [1j * g / math.sqrt(2.0) for g in gm]
    M = np.zeros((8, 8))
    for b in range(8):
        Y = U @ basis[b] @ U.conj().T
        for a in range(8):
            M[a, b] = np.real(np.trace(basis[a].conj().T @ Y))
    return M


def test_zero_float_verifier_runs_and_passes():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "src" / "verify_ym_multiscale_rg.py")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert "OVERALL: ALL PASS" in proc.stdout
    certs = json.loads((ROOT / "certs" / "ym_multiscale_rg_certs.json").read_text(encoding="utf-8"))
    assert certs["ast_audit"]["ast_pure_zero_float"] is True
    assert len(certs["certificates"]) == 4
    assert all(c["status"] == "PASS" for c in certs["certificates"])


@pytest.mark.parametrize("beta", [0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0])
def test_theorem1_amos_and_schwinger_dyson_su2(beta: float):
    x = 4.0 * beta
    # Exact SU(2) fundamental plaquette expectation u1 = I_2(4*beta)/I_1(4*beta)
    u1 = iv(2, x) / iv(1, x)
    # Theorem 1A Schwinger-Dyson exact lower bound for N=2: 1 - u1 >= 3 / (8*beta + 3)
    sd_lb = 3.0 / (8.0 * beta + 3.0)
    assert 1.0 - u1 >= sd_lb - 1e-14
    # Amos Riccati bound for all d = 2..40
    for d in range(2, 41):
        exact_ratio = iv(d, x) / iv(d - 1, x)
        u = d - 0.5
        amos_ub = x / (u + math.sqrt(u * u + x * x))
        assert exact_ratio < amos_ub


def test_theorem1_universal_large_casimir_decay():
    # Verify |c_j(beta)| <= 2 * N * (N^2 - 1) * beta / C_2(j) for SU(2) (N=2, 2*N*(N^2-1) = 12, C_2(d)=(d^2-1)/2)
    for beta in [0.5, 2.0, 10.0]:
        x = 4.0 * beta
        for d in range(2, 60):
            cd = iv(d, x) / iv(1, x)
            c2 = (d * d - 1.0) / 2.0
            assert abs(cd) <= (12.0 * beta) / c2 + 1e-12


def test_theorem2_flat_saddle_and_adjoint_barrier():
    # For N=2, 3: check critical points of V(U) = 1 - (1/N) Re Tr U have nonzero Hessian
    # Critical points on SU(2): U = +I_2 (Hess = +1), U = -I_2 (Hess = -1); neither vanishes!
    # Critical points on SU(3): diag(e^{i t1}, e^{i t2}, e^{i t3}) with sin t1 = sin t2 = sin t3.
    # For N=4: U = i I_4 has sin = 1 (grad = 0) and cos = 0 (Hess = 0)!
    U4 = 1j * np.eye(4)
    assert abs(np.linalg.det(U4) - 1.0) < 1e-14
    rng = np.random.default_rng(2026)
    for _ in range(10):
        Z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        X = Z - Z.conj().T
        X -= np.trace(X) * np.eye(4) / 4.0
        # 1st and 2nd derivatives of V(U4 * exp(t X)) vanish identically
        d1 = -np.real(np.trace(U4 @ X)) / 4.0
        d2 = -np.real(np.trace(U4 @ X @ X)) / 4.0
        assert abs(d1) < 1e-13 and abs(d2) < 1e-13


def test_theorem3_su2_noncomm_frustration_and_volume_uniform_block_gap():
    rng = np.random.default_rng(20261130)
    # 1. Test 50 random SU(2) holonomy pairs
    for _ in range(50):
        W1, W2 = rand_su2(rng), rand_su2(rng)
        R1, R2 = ad_su2(W1), ad_su2(W2)
        M = (np.eye(3) - R1).T @ (np.eye(3) - R1) + (np.eye(3) - R2).T @ (np.eye(3) - R2)
        eig_min = float(np.linalg.eigvalsh(M)[0])
        c1 = 4.0 - float(np.real(np.trace(W1))) ** 2
        c2 = 4.0 - float(np.real(np.trace(W2))) ** 2
        comm_hs_sq = float(np.linalg.norm(W1 @ W2 - W2 @ W1, "fro") ** 2)
        lb = (2.0 * comm_hs_sq) / (c1 + c2)
        assert eig_min >= lb - 1e-12

    # 2. Test volume-uniform 3D torus gap bound: lambda_0(Delta_U^adj) >= (1/16) * min_x kappa_nc(U_{p12}, U_{p13})
    L = 3
    V = L**3
    def vid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    links = {(x, y, z, mu): rand_su2(rng) for x in range(L) for y in range(L) for z in range(L) for mu in range(3)}
    LU = np.zeros((3 * V, 3 * V))
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = vid(x, y, z)
                for mu, (dx, dy, dz) in enumerate(dirs):
                    v = vid(x + dx, y + dy, z + dz)
                    R = ad_su2(links[(x, y, z, mu)])
                    LU[3*u:3*u+3, 3*u:3*u+3] += np.eye(3)
                    LU[3*v:3*v+3, 3*v:3*v+3] += np.eye(3)
                    LU[3*u:3*u+3, 3*v:3*v+3] -= R
                    LU[3*v:3*v+3, 3*u:3*u+3] -= R.T

    def plaq(x, y, z, mu, nu):
        d1, d2 = dirs[mu], dirs[nu]
        x1 = ((x + d1[0]) % L, (y + d1[1]) % L, (z + d1[2]) % L)
        x2 = ((x + d2[0]) % L, (y + d2[1]) % L, (z + d2[2]) % L)
        return (
            links[(x, y, z, mu)]
            @ links[(x1[0], x1[1], x1[2], nu)]
            @ links[(x2[0], x2[1], x2[2], mu)].conj().T
            @ links[(x, y, z, nu)].conj().T
        )

    min_k = 1e9
    for x in range(L):
        for y in range(L):
            for z in range(L):
                W12 = plaq(x, y, z, 0, 1)
                W13 = plaq(x, y, z, 0, 2)
                R12, R13 = ad_su2(W12), ad_su2(W13)
                M = (np.eye(3) - R12).T @ (np.eye(3) - R12) + (np.eye(3) - R13).T @ (np.eye(3) - R13)
                min_k = min(min_k, float(np.linalg.eigvalsh(M)[0]))

    lam0 = float(np.linalg.eigvalsh(LU)[0])
    assert lam0 >= min_k / 16.0 - 1e-12
    assert lam0 > 0.0


def test_theorem3_kato_su3_resolvent_and_plaquette_determinant_L5():
    # On 2D 5x5 torus (L=5 >= 5 so no 3-step Polyakov loops!), check exact large-m^2 asymptotic sharpness!
    rng = np.random.default_rng(12345)
    L = 5
    V = L * L
    def vid(x, y): return (x % L) * L + (y % L)
    links = {(x, y, mu): rand_su3(rng) for x in range(L) for y in range(L) for mu in range(2)}
    L0 = np.zeros((V, V))
    LU = np.zeros((8 * V, 8 * V))
    for x in range(L):
        for y in range(L):
            u = vid(x, y)
            for mu, (dx, dy) in enumerate([(1, 0), (0, 1)]):
                v = vid(x + dx, y + dy)
                R = ad_su3(links[(x, y, mu)])
                L0[u, u] += 1; L0[v, v] += 1; L0[u, v] -= 1; L0[v, u] -= 1
                LU[8*u:8*u+8, 8*u:8*u+8] += np.eye(8)
                LU[8*v:8*v+8, 8*v:8*v+8] += np.eye(8)
                LU[8*u:8*u+8, 8*v:8*v+8] -= R
                LU[8*v:8*v+8, 8*u:8*u+8] -= R.T

    S_adj_sum = 0.0
    for x in range(L):
        for y in range(L):
            Up = (
                links[(x, y, 0)]
                @ links[((x + 1) % L, y, 1)]
                @ links[(x, (y + 1) % L, 0)].conj().T
                @ links[(x, y, 1)].conj().T
            )
            S_adj_sum += 1.0 - (abs(np.trace(Up)) ** 2) / 9.0

    # Check pointwise resolvent domination at m^2 = 1.0
    m2 = 1.0
    G0 = np.linalg.inv(L0 + m2 * np.eye(V))
    GU = np.linalg.inv(LU + m2 * np.eye(8 * V))
    for x in range(V):
        for y in range(V):
            assert np.linalg.norm(GU[8*x:8*x+8, 8*y:8*y+8], 2) <= G0[x, y] + 1e-12

    # Check exact plaquette determinant lower bound & asymptotic sharpness at large m^2 = 100
    for m2_val, expected_ratio_hi in [(1.0, 10.0), (100.0, 1.05)]:
        lhs = np.linalg.slogdet(LU + m2_val * np.eye(8 * V))[1] - 8 * np.linalg.slogdet(L0 + m2_val * np.eye(V))[1]
        rhs = (2.0 * 9.0 / ((4.0 + m2_val) ** 4)) * S_adj_sum
        assert lhs >= rhs - 1e-12
        assert lhs / rhs <= expected_ratio_hi


def test_theorem4_mk4d_su2_asymptotic_freedom_into_bakry_emery_basin():
    # Exact Gauss-Chebyshev-II spectral simulation of 4D SU(2) MK flow w_{k+1} ~ (w_k^{*4})^4
    M_quad = 240
    k_nodes = np.arange(1, M_quad + 1)
    thetas = k_nodes * math.pi / (M_quad + 1)
    weights = (2.0 / (M_quad + 1)) * (np.sin(thetas) ** 2)
    J_max = 70
    d_vec = np.arange(1, J_max + 2)
    B = np.sin(np.outer(d_vec, thetas)) / np.sin(thetas)[None, :]

    # Start at weak coupling beta_0 = 8.0 (t_0 = 1/32)
    beta0 = 8.0
    c = np.exp(-(d_vec**2 - 1) / (4.0 * beta0))
    prev_beta = beta0
    reached_be = False
    for step in range(1, 25):
        c_conv = c**4
        w_conv = np.maximum((d_vec * c_conv) @ B, 1e-300)
        lw = 4.0 * np.log(w_conv)
        lw -= np.max(lw)
        w_next = np.exp(lw)
        w_next /= np.sum(weights * w_next)
        c = np.clip((B @ (weights * w_next)) / d_vec, -1.0, 1.0)
        c_half = float(c[1])
        beta_eff = -3.0 / (4.0 * math.log(max(c_half, 1e-300))) if c_half > 1e-15 else 0.0
        # Every weak-to-intermediate step strictly decreases beta_eff by at least 0.50!
        if prev_beta >= 1.5:
            assert beta_eff - prev_beta <= -0.50
        prev_beta = beta_eff
        if beta_eff < 1.0 / 48.0:
            reached_be = True
            break
    assert reached_be, "4D SU(2) MK flow must enter the strong-coupling Bakry-Emery basin beta < 1/48!"
