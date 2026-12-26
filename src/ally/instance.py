"""Synthetic instances (experiments/protocol_v1.md, section 2).

Standard uniforms and normals are drawn first, in a fixed order, and only then
scaled by config parameters, so that configs share random numbers (CRN).
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import numpy as np

GRID = (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0)


@dataclass(frozen=True)
class Config:
    name: str = "base"
    N: int = 10
    T: int = 6
    W: int = 20
    mu_lo: float = 50.0
    mu_hi: float = 150.0
    s_lo: float = 0.7
    s_hi: float = 1.3
    noise_sd: float = 0.3
    tau_frac: float = 0.1
    cap_lo: float = 0.8
    cap_hi: float = 1.1
    tbo_lo: float = 1.0
    tbo_hi: float = 3.0
    f_holding: float = 1.0      # h used in the setup-cost formula, all configs
    v: float = 5.0
    h: float = 1.0              # holding cost in the model
    b: float = 4.0
    bT: float = 50.0
    lam: float = 10.0
    c0: float = 0.5
    dmax: float = 5.0
    grid: tuple = GRID
    kappa_factors: tuple = (0.01, 0.025, 0.05, 0.1, 0.2, 0.4)
    n_phi: int = 40
    phi_lo: float = 0.005
    phi_hi: float = 1.0
    n_ctrl: int = 200
    mip_gap: float = 1e-4
    time_limit: float = 120.0

    def to_dict(self) -> dict:
        d = asdict(self)
        d["grid"] = list(self.grid)
        d["kappa_factors"] = list(self.kappa_factors)
        return d


FINE = tuple(sorted(set(GRID) | {round(0.56 + 0.06 * k, 2) for k in range(24)}
                    | {round(2.12 + 0.12 * k, 2) for k in range(24)}))

CONFIGS = {
    "base": Config(),
    "fine": Config(name="fine", grid=FINE),
    "h3": Config(name="h3", h=3.0, grid=FINE),
    "cv5": Config(name="cv5", noise_sd=0.5, grid=FINE),
    "tbo": Config(name="tbo", tbo_lo=0.5, tbo_hi=1.5, grid=FINE),
    "dmax8": Config(name="dmax8", dmax=8.0, grid=FINE + tuple(5.25 + 0.25 * k for k in range(12))),
}


# Protocol v2: larger coordination costs, fresh seeds.
HARM_K = (0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.4)
for _n, _src in (("harm_base", "fine"), ("harm_h3", "h3"), ("harm_cv5", "cv5"),
                 ("harm_tbo", "tbo"), ("harm_dmax8", "dmax8")):
    CONFIGS[_n] = replace(CONFIGS[_src], name=_n, kappa_factors=HARM_K)
CONFIGS["harm_n14"] = replace(CONFIGS["harm_base"], name="harm_n14", N=14)


@dataclass
class Instance:
    D: np.ndarray    # (N, T, W) demand
    tau: np.ndarray  # (N,) setup hours
    K: np.ndarray    # (N,) capacity hours per period
    f: np.ndarray    # (N,) setup cost
    cfg: Config
    seed: int

    @property
    def N(self) -> int:
        return self.D.shape[0]

    @property
    def T(self) -> int:
        return self.D.shape[1]

    @property
    def W(self) -> int:
        return self.D.shape[2]


def generate(cfg: Config, seed: int) -> Instance:
    r = np.random.default_rng(seed)
    u_mu = r.uniform(0.0, 1.0, cfg.N)
    u_s = r.uniform(0.0, 1.0, (cfg.N, cfg.T))
    eps = r.standard_normal((cfg.N, cfg.T, cfg.W))
    u_k = r.uniform(0.0, 1.0, cfg.N)
    u_f = r.uniform(0.0, 1.0, cfg.N)

    mu = cfg.mu_lo + (cfg.mu_hi - cfg.mu_lo) * u_mu
    s = cfg.s_lo + (cfg.s_hi - cfg.s_lo) * u_s
    D = np.maximum(0.0, mu[:, None, None] * s[:, :, None] * (1.0 + cfg.noise_sd * eps))
    tau = cfg.tau_frac * mu
    K = (mu + tau) / (cfg.cap_lo + (cfg.cap_hi - cfg.cap_lo) * u_k)
    tbo = cfg.tbo_lo + (cfg.tbo_hi - cfg.tbo_lo) * u_f
    f = tbo ** 2 * cfg.f_holding * mu / 2.0
    return Instance(D=D, tau=tau, K=K, f=f, cfg=cfg, seed=seed)
