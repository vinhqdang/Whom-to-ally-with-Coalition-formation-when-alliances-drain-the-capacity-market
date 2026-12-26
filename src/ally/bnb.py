"""Python interface to bnb.cpp, compiled on first use."""
from __future__ import annotations

import ctypes
import os
import subprocess
from pathlib import Path

import numpy as np

SRC = Path(__file__).with_name("bnb.cpp")
_lib = None
_D, _I = ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)


def _load():
    global _lib
    if _lib is None:
        so = SRC.with_name("_bnb.so")
        if not so.exists() or so.stat().st_mtime < SRC.stat().st_mtime:
            tmp = so.with_name(f"_bnb.{os.getpid()}.so")
            subprocess.check_call(["g++", "-O3", "-march=native", "-ffast-math", "-shared",
                                   "-fPIC", "-o", str(tmp), str(SRC)])
            os.replace(tmp, so)
        _lib = ctypes.CDLL(str(so))
    return _lib


def solve_bnb(inst, S, delta: float, gap: float | None = None, starts=()) -> dict:
    """V_S(delta) by the specialised branch-and-bound; same keys as CoalitionModel.solve."""
    c, T, S = inst.cfg, inst.T, sorted(int(i) for i in S)
    n = len(S)
    s, t = np.arange(T)[:, None], np.arange(T)[None]
    arr = [np.ascontiguousarray(a, dtype=float) for a in (
        inst.D[S], inst.tau[S], inst.K[S], inst.f[S],
        np.where(t >= s, c.h * (t - s), c.b * (s - t)) + c.v,
        c.b * (T - 1 - np.arange(T)) + c.bT)]
    st = [[sum(int(y[a * T + q]) << q for q in range(T)) for a in range(n)] for y in starts]
    st = np.array(st if st else [[0] * n], dtype=np.int32)
    out, y = np.zeros(6), np.zeros(n, dtype=np.int32)
    gap = c.mip_gap if gap is None else gap
    rc = _load().ally_solve(
        n, T, inst.W, *[a.ctypes.data_as(_D) for a in arr], ctypes.c_double(c.lam),
        ctypes.c_double(delta), ctypes.c_double(gap), ctypes.c_double(c.time_limit),
        st.ctypes.data_as(_I), len(starts), out.ctypes.data_as(_D), y.ctypes.data_as(_I))
    if rc < 0:
        raise ValueError("problem too large for the specialised solver")
    value, bound, Q = map(float, out[:3])
    return dict(S=S, value=value, bound=bound, C=value - delta * Q, Q=Q,
                y=[int(v) >> q & 1 for v in y for q in range(T)],
                status="Optimal" if rc == 0 else "Time limit reached", optimal=rc == 0,
                gap=(value - bound) / abs(value), nodes=int(out[3]), time=float(out[5]))
