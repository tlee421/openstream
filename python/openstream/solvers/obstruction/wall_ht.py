"""Port of ``+Solvers/+Obstruction/+WallHT/ftoglass_ann_optim.m``.

2-D conduction in a half wall (symmetric about the obstruction centerline)
with convective boundary conditions to the wake/free-stream on the wetted
side and to ambient air on the outer side.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


class _Assembler:
    """Reproduces MATLAB ``C = C + sparse(...)`` (accumulate) vs ``C(i,j) = v`` (overwrite)."""

    def __init__(self, n):
        self.n = n
        self.d = {}

    def add(self, rows, cols, val):
        rows = np.atleast_1d(np.asarray(rows, dtype=int))
        cols = np.atleast_1d(np.asarray(cols, dtype=int))
        if rows.size == 0:
            return
        v = np.broadcast_to(np.asarray(val, dtype=float), rows.shape)
        for r, c, x in zip(rows, cols, v):
            key = (int(r) - 1, int(c) - 1)
            self.d[key] = self.d.get(key, 0.0) + float(x)

    def set(self, r, c, val):
        self.d[(int(r) - 1, int(c) - 1)] = float(val)

    def matrix(self):
        if not self.d:
            return sp.csc_matrix((self.n, self.n))
        keys = np.array(list(self.d.keys()))
        vals = np.array(list(self.d.values()))
        return sp.csc_matrix((vals, (keys[:, 0], keys[:, 1])), shape=(self.n, self.n))


def ftoglass_ann_optim(M, N, W, H, k, lh, q_flux, w_free, htc_wake, htc_free, htc_amb, T_inf, T_amb):
    M = int(M)
    N = int(N)
    dx = W / (M - 1)
    dy = H / (N - 1)
    x = (np.arange(1, M + 1) - 1) * dx
    y = (np.arange(1, N + 1) - 1) * dy
    M2 = int(np.argmin(np.abs(w_free / 2 - x))) + 1  # 1-based
    C = _Assembler(M * N)
    d = np.zeros(M * N)
    htc_avg = ((x[M2 - 1] - w_free / 2 + dx / 2) / dx * htc_wake
               + abs((x[M2 - 1] - w_free / 2 - dx / 2) / dx * htc_free))

    def setd(i, v):
        d[np.atleast_1d(np.asarray(i, dtype=int)) - 1] = v

    # bottom left node
    C.set(1, 1, -(htc_amb * dx / 2 + k * dy / (2 * dx) + k * dx / (2 * dy)))
    C.set(1, 2, k * dy / (2 * dx))
    C.set(1, M + 1, k * dx / (2 * dy))
    setd(1, -htc_amb * dx / 2 * T_amb)
    # bottom boundary
    i = np.arange(2, M)
    C.add(i, i, -(htc_amb * dx + k * dy / dx + k * dx / dy))
    C.add(i, i + 1, k * dy / (2 * dx))
    C.add(i, M + i, k * dx / dy)
    C.add(i, i - 1, k * dy / (2 * dx))
    setd(i, -htc_amb * dx * T_amb)
    # bottom right corner
    C.set(M, M, -(htc_amb * dx / 2 + k * dx / (2 * dy) + k * dy / (2 * dx)))
    C.set(M, M + M, k * dx / (2 * dy))
    C.set(M, M - 1, k * dy / (2 * dx))
    setd(M, -htc_amb * dx / 2 * T_amb)
    # internal nodes (NOTE: MATLAB builds j from 2:(M-1) as well)
    ii = np.tile(np.arange(2, M), N - 2)
    jj = np.sort(np.tile(np.arange(2, M), N - 2))
    C.add(M * (jj - 1) + ii, M * (jj - 1) + ii, -(2 * k * dx / dy + 2 * k * dy / dx))
    C.add(M * (jj - 1) + ii, M * (jj - 2) + ii, k * dx / dy)
    C.add(M * (jj - 1) + ii, M * (jj - 1) + ii + 1, k * dy / dx)
    C.add(M * (jj - 1) + ii, M * jj + ii, k * dx / dy)
    C.add(M * (jj - 1) + ii, M * (jj - 1) + ii - 1, k * dy / dx)
    setd(M * (jj - 1) + ii, 0)
    # left side nodes
    j = np.arange(2, N)
    C.add(M * (j - 1) + 1, M * (j - 1) + 1, -(k * dx / dy + k * dy / dx))
    C.add(M * (j - 1) + 1, M * (j - 2) + 1, k * dx / (2 * dy))
    C.add(M * (j - 1) + 1, M * (j - 1) + 2, k * dy / dx)
    C.add(M * (j - 1) + 1, M * j + 1, k * dx / (2 * dy))
    setd(M * (j - 1) + 1, 0)
    # right side nodes
    C.add(M * (j - 1) + M, M * (j - 1) + M, -(k * dx / dy + k * dy / dx))
    C.add(M * (j - 1) + M, M * j + M, k * dx / (2 * dy))
    C.add(M * (j - 1) + M, M * (j - 1) + M - 1, k * dy / dx)
    C.add(M * (j - 1) + M, M * (j - 2) + M, k * dx / (2 * dy))
    setd(M * (j - 1) + M, 0)
    # top left corner
    r = M * (N - 1) + 1
    htc_c = htc_free if M2 > 2 else htc_wake
    C.set(r, r, -(k * dx / (2 * dy) + k * dy / (2 * dx) + htc_c * dx / 2))
    C.set(r, M * (N - 2) + 1, k * dx / (2 * dy))
    C.set(r, M * (N - 1) + 2, k * dy / (2 * dx))
    setd(r, -(htc_c * dx / 2 * T_inf + q_flux * dx / 2))
    # top free stream nodes
    i = np.arange(2, M2)
    C.add(M * (N - 1) + i, M * (N - 1) + i, -(k * dx / dy + k * dy / dx + htc_free * dx))
    C.add(M * (N - 1) + i, M * (N - 2) + i, k * dx / dy)
    C.add(M * (N - 1) + i, M * (N - 1) + i + 1, k * dy / (2 * dx))
    C.add(M * (N - 1) + i, M * (N - 1) + i - 1, k * dy / (2 * dx))
    setd(M * (N - 1) + i, -(htc_free * dx * T_inf + q_flux * dx))
    # top wake nodes
    i = np.arange(M2 + 1, M)
    C.add(M * (N - 1) + i, M * (N - 1) + i, -(k * dx / dy + k * dy / dx + htc_wake * dx))
    C.add(M * (N - 1) + i, M * (N - 2) + i, k * dx / dy)
    C.add(M * (N - 1) + i, M * (N - 1) + i + 1, k * dy / (2 * dx))
    C.add(M * (N - 1) + i, M * (N - 1) + i - 1, k * dy / (2 * dx))
    setd(M * (N - 1) + i, -(htc_wake * dx * T_inf + q_flux * dx))
    # wake-freestream interface node
    if M2 < M:
        r = M * (N - 1) + M2
        C.set(r, r, -(k * dx / dy + k * dy / dx + htc_avg * dx))
        C.set(r, M * (N - 2) + M2, k * dx / dy)
        C.set(r, r + 1, k * dy / (2 * dx))
        C.set(r, r - 1, k * dy / (2 * dx))
        setd(r, -(htc_avg * dx * T_inf + q_flux * dx))
    # top right corner
    r = M * N
    htc_c = htc_free if M2 > (M - 2) else htc_wake
    C.set(r, r, -(k * dx / (2 * dy) + k * dy / (2 * dx) + htc_c * dx / 2))
    C.set(r, M * (N - 2) + M, k * dx / (2 * dy))
    C.set(r, M * (N - 1) + M - 1, k * dy / (2 * dx))
    setd(r, -(htc_c * dx / 2 * T_inf + q_flux * dx / 2))

    S = spla.spsolve(C.matrix(), d)
    T = S.reshape((M, N), order="F") - 273.15
    x_left = W - x[::-1]
    x_right = W + x
    x_full = np.concatenate([x_left, x_right])
    T_full = np.vstack([T, T[::-1, :]])
    T_center = T[M - 1, 0]

    q_bot = htc_amb * (T_amb - (T[:, 0] + 273.15))
    q_bot_full = np.abs(np.concatenate([q_bot, q_bot[::-1]]))
    q_bot_total = np.sum(q_bot_full) * lh
    q_top = np.empty(M)
    q_top[0] = htc_free * (T_inf - (T[0, N - 1] + 273.15))
    q_top[M - 1] = htc_wake * (T_inf - (T[M - 1, N - 1] + 273.15))
    q_top[1:M2] = htc_free * (T_inf - (T[1:M2, N - 1] + 273.15))
    q_top[M2:M - 1] = htc_wake * (T_inf - (T[M2:M - 1, N - 1] + 273.15))
    q_top_full = np.abs(np.concatenate([q_top, q_top[::-1]]))
    q_top_total = np.sum(q_top_full) * lh
    return x_full, y, T_full, T_center, q_bot_full, q_bot_total, q_top_full, q_top_total, x, M2
