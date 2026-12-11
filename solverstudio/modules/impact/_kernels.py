"""numba kernels for explicit.py (same mathematics as the numpy reference path in explicit.internal_numpy)."""
import math

import numpy as np
from numba import njit, prange


@njit(cache=True, inline="always")
def _inv3(a, out):
    det = (a[0, 0] * (a[1, 1] * a[2, 2] - a[1, 2] * a[2, 1]) - a[0, 1] * (a[1, 0] * a[2, 2] - a[1, 2] * a[2, 0])
           + a[0, 2] * (a[1, 0] * a[2, 1] - a[1, 1] * a[2, 0]))
    out[0, 0] = (a[1, 1] * a[2, 2] - a[1, 2] * a[2, 1]) / det
    out[0, 1] = (a[0, 2] * a[2, 1] - a[0, 1] * a[2, 2]) / det
    out[0, 2] = (a[0, 1] * a[1, 2] - a[0, 2] * a[1, 1]) / det
    out[1, 0] = (a[1, 2] * a[2, 0] - a[1, 0] * a[2, 2]) / det
    out[1, 1] = (a[0, 0] * a[2, 2] - a[0, 2] * a[2, 0]) / det
    out[1, 2] = (a[0, 2] * a[1, 0] - a[0, 0] * a[1, 2]) / det
    out[2, 0] = (a[1, 0] * a[2, 1] - a[1, 1] * a[2, 0]) / det
    out[2, 1] = (a[0, 1] * a[2, 0] - a[0, 0] * a[2, 1]) / det
    out[2, 2] = (a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0]) / det
    return det


@njit(parallel=True, cache=True)
def strain(x, T, B0, R_out, eps_out, th_out):
    ne = T.shape[0]
    for e in prange(ne):
        F = np.zeros((3, 3))
        for a in range(4):
            n = T[e, a]
            for i in range(3):
                for j in range(3):
                    F[i, j] += x[n, i] * B0[e, a, j]
        # polar decomposition, Higham iteration R <- (R + R^-T) / 2
        R = F.copy()
        Ri = np.zeros((3, 3))
        for it in range(30):
            _inv3(R, Ri)
            diff = 0.0
            for i in range(3):
                for j in range(3):
                    v = 0.5 * (R[i, j] + Ri[j, i])
                    diff = max(diff, abs(v - R[i, j]))
                    R[i, j] = v
            if diff < 1e-13:
                break
        tr = 0.0
        for i in range(3):
            for j in range(3):
                u = 0.0
                ut = 0.0
                for k in range(3):
                    u += R[k, i] * F[k, j]
                    ut += R[k, j] * F[k, i]
                eps_out[e, i, j] = 0.5 * (u + ut) - (1.0 if i == j else 0.0)
            tr += eps_out[e, i, i]
        R_out[e] = R
        th_out[e] = tr


@njit(parallel=True, cache=True)
def stress(eps, dth, eps_p, peeq, R, B0, V0, G, K, A, B, nh, plastic, sig_out, fe_out, vm_out):
    ne = eps.shape[0]
    for e in prange(ne):
        ee = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                ee[i, j] = eps[e, i, j] + (dth[e] / 3.0 if i == j else 0.0) - eps_p[e, i, j]
        tre = ee[0, 0] + ee[1, 1] + ee[2, 2]
        s = np.zeros((3, 3))
        q2 = 0.0
        for i in range(3):
            for j in range(3):
                s[i, j] = 2 * G * (ee[i, j] - (tre / 3.0 if i == j else 0.0))
                q2 += s[i, j] * s[i, j]
        q = math.sqrt(1.5 * q2)
        if plastic:
            p0 = peeq[e]
            sy = A + B * max(p0, 1e-12) ** nh
            if q > sy:
                dg = 0.0
                for it in range(40):
                    pe = max(p0 + dg, 1e-12)
                    r = q - 3 * G * dg - (A + B * pe ** nh)
                    dr = -3 * G - B * nh * pe ** (nh - 1)
                    st = r / dr
                    dg = max(dg - st, 0.0)
                    if abs(st) < 1e-14:
                        break
                for i in range(3):
                    for j in range(3):
                        eps_p[e, i, j] += 1.5 * dg * s[i, j] / q
                peeq[e] = p0 + dg
                f = (q - 3 * G * dg) / q
                for i in range(3):
                    for j in range(3):
                        s[i, j] *= f
                q = q - 3 * G * dg
        vm_out[e] = q
        for i in range(3):
            for j in range(3):
                sig_out[e, i, j] = s[i, j] + (K * tre if i == j else 0.0)
        # P = R sig ; f_a = V0 P B0_a
        for a in range(4):
            for i in range(3):
                acc = 0.0
                for j in range(3):
                    pij = 0.0
                    for k in range(3):
                        pij += R[e, i, k] * sig_out[e, k, j]
                    acc += pij * B0[e, a, j]
                fe_out[e, a, i] = V0[e] * acc
