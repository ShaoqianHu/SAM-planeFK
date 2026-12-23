from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import special

from .sac import read_sac_like, write_time_sac_like


FLOAT_TOL = 1e-12


@dataclass(frozen=True)
class Parameters:
    sigma: float
    nfft: int
    dt: float
    taper: float
    tb: float
    smth: float
    f1: float
    f2: float
    pmin: float
    pmax: float
    dk: float
    kc: float
    zsrc: float
    src_region: float
    md_type: int
    stype: int


@dataclass(frozen=True)
class TravelInfo:
    t0: float
    td: float
    p0: float
    pd: float


@dataclass(frozen=True)
class RunSummary:
    source_type: str
    depth: float
    output_dir: Path
    reference_dir: Path | None
    verified: bool


def normalize_source_type(source_type: str) -> str:
    value = source_type.lower()
    if value not in {"sf", "ex", "dc"}:
        raise ValueError("source_type must be one of: sf, ex, dc")
    return value


def component_count(source_type: str) -> int:
    return {"sf": 6, "ex": 3, "dc": 9}[normalize_source_type(source_type)]


def load_parameters(path: str | Path, *, depth: float | None = None) -> Parameters:
    values: list[float] = []
    number = re.compile(r"^\s*([-+]?(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?)")
    for line in Path(path).read_text().splitlines():
        match = number.match(line)
        if match:
            values.append(float(match.group(1)))
    if len(values) < 16:
        raise ValueError(f"Expected at least 16 parameter values in {path}")
    if depth is not None:
        values[12] = depth
    return Parameters(
        sigma=values[0],
        nfft=int(values[1]),
        dt=values[2],
        taper=values[3],
        tb=values[4],
        smth=values[5],
        f1=values[6],
        f2=values[7],
        pmin=values[8],
        pmax=values[9],
        dk=values[10],
        kc=values[11],
        zsrc=values[12],
        src_region=values[13],
        md_type=int(values[14]),
        stype=int(values[15]),
    )


def read_model(path: str | Path, md_type: int) -> tuple[np.ndarray, ...]:
    mdl = np.loadtxt(path, dtype=float)
    thick = mdl[:, 0]
    vs = mdl[:, 1]
    if md_type == 2:
        vp = mdl[:, 1] * mdl[:, 2]
        rho = 0.32 * vp + 0.77
        qs = mdl[:, 3]
        qp = mdl[:, 3] * 2.0
    else:
        vp = mdl[:, 2]
        rho = mdl[:, 3]
        qs = mdl[:, 4]
        qp = mdl[:, 5]
    return thick, vs, vp, rho, qs, qp


def insert_source_layer(
    thick: np.ndarray,
    vp0: np.ndarray,
    vs0: np.ndarray,
    rho0: np.ndarray,
    qp: np.ndarray,
    qs: np.ndarray,
    zsrc: float,
) -> tuple[np.ndarray, ...]:
    nlay0 = len(vs0)
    h0 = np.zeros(nlay0, dtype=float)
    for index in range(1, nlay0):
        h0[index] = np.sum(thick[:index])

    if not np.any(h0 == zsrc):
        candidates = np.where(h0 < zsrc)[0]
        src0 = int(np.max(candidates))
        thicki = np.concatenate(
            [
                thick[:src0],
                [zsrc - h0[src0], h0[src0 + 1] - zsrc],
                thick[src0 + 1 :],
            ]
        )
        vpi = np.concatenate([vp0[: src0 + 1], vp0[src0:]])
        vsi = np.concatenate([vs0[: src0 + 1], vs0[src0:]])
        rhoi = np.concatenate([rho0[: src0 + 1], rho0[src0:]])
        qpi = np.concatenate([qp[: src0 + 1], qp[src0:]])
        qsi = np.concatenate([qs[: src0 + 1], qs[src0:]])
        src = src0 + 1
    elif abs(zsrc) < FLOAT_TOL:
        thicki = thick.copy()
        vpi = vp0.copy()
        vsi = vs0.copy()
        rhoi = rho0.copy()
        qpi = qp.copy()
        qsi = qs.copy()
        src = 0
    else:
        raise ValueError("Source cannot be located at interface")

    thicki = thicki.copy()
    thicki[-1] = 0.0
    return thicki, vpi, vsi, rhoi, qpi, qsi, src


def source(vp: float, vs: float, rho: float, source_type: str) -> np.ndarray:
    source_type = normalize_source_type(source_type)
    s = np.zeros((3, 6), dtype=complex)
    if source_type == "sf":
        s[0, 2] = -1.0
        s[1, 3] = -1.0
        s[1, 5] = 1.0
        return s

    xi = vs * vs / (vp * vp)
    mu = rho * vs * vs
    if source_type == "ex":
        s[0, 1] = xi / mu
        s[0, 3] = 2.0 * xi
        return s

    s[0, 1] = 2.0 * xi / mu
    s[0, 3] = 4.0 * xi - 3.0
    s[1, 0] = 1.0 / mu
    s[1, 4] = -1.0 / mu
    s[2, 3] = 1.0
    s[2, 5] = -1.0
    return s


def compute_bessel(z: float) -> tuple[complex, complex, complex]:
    return special.jv(0, z), special.jv(1, z), special.jv(2, z)


def sh_ch(a: complex, kd: float) -> tuple[complex, complex, complex, float]:
    y = a * kd
    r = y.real
    imag = y.imag
    ex = math.exp(-r)
    y0 = 0.5 * complex(math.cos(imag), math.sin(imag))
    x = ex * ex * np.conj(y0)
    c = y0 + x
    x = y0 - x
    y = x / a
    x = x * a
    return c, x, y, ex


def a_matrix(alpha: complex, beta: complex, mui: float, d: float, k: float, w: complex) -> np.ndarray:
    nua = np.sqrt(1.0 - w * w / (alpha * alpha * k * k))
    nub = np.sqrt(1.0 - w * w / (beta * beta * k * k))
    r = 2.0 * k * k * beta * beta / (w * w)
    r1 = 1.0 - 1.0 / r
    mu2 = 2.0 * mui
    ca, xa, ya, exa = sh_ch(nua, k * d)
    cb, xb, yb, exb = sh_ch(nub, k * d)
    ca *= exb
    xa *= exb
    ya *= exb
    cb *= exa
    xb *= exa
    yb *= exa
    out = np.zeros((5, 5), dtype=complex)
    out[0, 0] = r * (ca - r1 * cb)
    out[0, 1] = r * (r1 * ya - xb)
    out[0, 2] = (cb - ca) * r / mu2
    out[0, 3] = (xb - ya) * r / mu2
    out[1, 0] = r * (r1 * yb - xa)
    out[1, 1] = r * (cb - r1 * ca)
    out[1, 2] = (xa - yb) * r / mu2
    out[1, 3] = -out[0, 2]
    out[2, 0] = mu2 * r * r1 * (ca - cb)
    out[2, 1] = mu2 * r * (r1 * r1 * ya - xb)
    out[2, 2] = out[1, 1]
    out[2, 3] = -out[0, 1]
    out[3, 0] = mu2 * r * (r1 * r1 * yb - xa)
    out[3, 1] = -out[2, 0]
    out[3, 2] = -out[1, 0]
    out[3, 3] = out[0, 0]
    out[4, 4] = exb
    return out


def compound_matrix(alpha: complex, beta: complex, mui: float, d: float, k: float, w: complex) -> np.ndarray:
    nua = np.sqrt(1.0 - w * w / (alpha * alpha * k * k))
    nub = np.sqrt(1.0 - w * w / (beta * beta * k * k))
    r = 2.0 * k * k * beta * beta / (w * w)
    r1 = 1.0 - 1.0 / r
    mu2 = 2.0 * mui
    ca, xa, ya, exa = sh_ch(nua, k * d)
    cb, xb, yb, exb = sh_ch(nub, k * d)
    ca_cb = ca * cb
    ca_yb = ca * yb
    ca_xb = ca * xb
    xa_cb = xa * cb
    xa_xb = xa * xb
    ya_cb = ya * cb
    ya_yb = ya * yb
    ex = exa * exb
    r2 = r * r
    r3 = r1 * r1
    out = np.zeros((7, 7), dtype=complex)
    out[0, 0] = ((1.0 + r3) * ca_cb - xa_xb - r3 * ya_yb - 2.0 * r1 * ex) * r2
    out[0, 1] = (xa_cb - ca_yb) * r / mu2
    out[0, 2] = ((1.0 + r1) * (ca_cb - ex) - xa_xb - r1 * ya_yb) * r2 / mu2
    out[0, 3] = (ya_cb - ca_xb) * r / mu2
    out[0, 4] = (2.0 * (ca_cb - ex) - xa_xb - ya_yb) * r2 / (mu2 * mu2)
    out[1, 0] = (r3 * ya_cb - ca_xb) * r * mu2
    out[1, 1] = ca_cb
    out[1, 2] = (r1 * ya_cb - ca_xb) * r
    out[1, 3] = -ya * xb
    out[1, 4] = out[0, 3]
    out[2, 0] = 2.0 * mu2 * r2 * (r1 * r3 * ya_yb - (ca_cb - ex) * (r3 + r1) + xa_xb)
    out[2, 1] = 2.0 * r * (r1 * ca_yb - xa_cb)
    out[2, 2] = 2.0 * (ca_cb - out[0, 0]) + ex
    out[2, 3] = -2.0 * out[1, 2]
    out[2, 4] = -2.0 * out[0, 2]
    out[3, 0] = mu2 * r * (xa_cb - r3 * ca_yb)
    out[3, 1] = -xa * yb
    out[3, 2] = -out[2, 1] / 2.0
    out[3, 3] = out[1, 1]
    out[3, 4] = out[0, 1]
    out[4, 0] = mu2 * mu2 * r2 * (2.0 * (ca_cb - ex) * r3 - xa_xb - r3 * r3 * ya_yb)
    out[4, 1] = out[3, 0]
    out[4, 2] = -out[2, 0] / 2.0
    out[4, 3] = out[1, 0]
    out[4, 4] = out[0, 0]
    out[5, 5] = cb
    out[5, 6] = -2.0 * yb / mu2
    out[6, 5] = -mu2 * xb / 2.0
    out[6, 6] = cb
    return out


def e_vector(alpha: complex, beta: complex, mui: float, k: float, w: complex) -> np.ndarray:
    k2 = k * k
    kka = (w / alpha) ** 2 / k2
    kkb = (w / beta) ** 2 / k2
    r = 2.0 / kkb
    r1 = 1.0 - 1.0 / r
    mu2 = 2.0 * mui
    ra = np.sqrt(1.0 - kka)
    rb = np.sqrt(1.0 - kkb)
    out = np.zeros(7, dtype=complex)
    out[0] = ra * rb - 1.0
    out[1] = mu2 * rb * (1.0 - r1)
    out[2] = mu2 * (r1 - ra * rb)
    out[3] = mu2 * ra * (r1 - 1.0)
    out[4] = mu2 * mu2 * (ra * rb - r1 * r1)
    out[5] = -1.0
    out[6] = mu2 * rb / 2.0
    return out


def initial_g(alpha: complex, beta: complex, mui: float, k: float, w: complex) -> np.ndarray:
    k2 = k * k
    kka = (w / alpha) ** 2 / k2
    kkb = (w / beta) ** 2 / k2
    ra = np.sqrt(1.0 - kka)
    rb = np.sqrt(1.0 - kkb)
    r = 2.0 / kkb
    r1 = 1.0 - 1.0 / r
    mu2 = 2.0 * mui
    delta = r * (1.0 - ra * rb) - 1.0
    out = np.zeros(7, dtype=complex)
    out[0] = mu2 * (delta - r1)
    out[1] = ra
    out[2] = delta
    out[3] = -rb
    out[4] = (1.0 + delta) / mu2
    out[5] = -1.0
    out[6] = 2.0 / (rb * mu2)
    return out


def initial_z(s: np.ndarray, g: np.ndarray) -> np.ndarray:
    z = np.zeros((3, 5), dtype=complex)
    for i in range(3):
        z[i, 0] = -s[i, 1] * g[0] - s[i, 2] * g[1] + s[i, 3] * g[2]
        z[i, 1] = s[i, 0] * g[0] - s[i, 2] * g[2] - s[i, 3] * g[3]
        z[i, 2] = s[i, 0] * g[1] + s[i, 1] * g[2] - s[i, 3] * g[4]
        z[i, 3] = -s[i, 0] * g[2] + s[i, 1] * g[3] + s[i, 2] * g[4]
        z[i, 4] = s[i, 4] * g[5] + s[i, 5] * g[6]
    return z


def kernel(
    thick: np.ndarray,
    alpha: np.ndarray,
    beta: np.ndarray,
    mui: np.ndarray,
    k: float,
    w: complex,
    s: np.ndarray,
    src: int,
    *,
    scale_by_k: bool,
) -> np.ndarray:
    u = np.zeros((3, 3), dtype=complex)
    mb = len(alpha)
    b = np.eye(7, dtype=complex)
    e = np.zeros(7, dtype=complex)
    e[0] = 1.0
    e[5] = 1.0
    g = np.zeros(7, dtype=complex)
    g[4] = 1.0
    g[6] = 1.0
    z = None
    for j in range(mb - 1, -1, -1):
        if j == mb - 1 and thick[j] < 1e-4:
            g = initial_g(alpha[j], beta[j], mui[j], k, w)
        elif j == 0 and thick[0] < 1e-4:
            e = e_vector(alpha[j], beta[j], mui[j], k, w)
            break
        else:
            g = g @ compound_matrix(alpha[j], beta[j], mui[j], thick[j], k, w)
        if j == src:
            z = initial_z(s, g)
        if j < src:
            z = z @ a_matrix(alpha[j], beta[j], mui[j], thick[j], k, w)
    if z is None:
        raise RuntimeError("Source coupling matrix was not initialized")
    e[2] *= 2.0
    rayl = g[0] * e[0] + g[1] * e[1] + g[2] * e[2] + g[3] * e[3] + g[4] * e[4]
    love = g[5] * e[5] + g[6] * e[6]
    gtmp = g.copy()
    for i in range(4):
        gtmp[i] = 0.0
        for j in range(5):
            gtmp[i] += b[i, j] * e[j]
    gtmp[2] /= 2.0
    gtmp[5] = b[5, 5] * e[5] + b[5, 6] * e[6]
    for i in range(3):
        dum = z[i, 1] * gtmp[0] + z[i, 2] * gtmp[1] - z[i, 3] * gtmp[2]
        z[i, 1] = -z[i, 0] * gtmp[0] + z[i, 2] * gtmp[2] + z[i, 3] * gtmp[3]
        z[i, 0] = dum
        z[i, 4] = z[i, 4] * gtmp[5]
    for i in range(3):
        scale = k if scale_by_k else 1.0
        u[i, 0] = scale * z[i, 1] / rayl
        u[i, 1] = scale * z[i, 0] / rayl
        u[i, 2] = scale * z[i, 4] / love
    return u


def st_initial_g(alpha: complex, beta: complex, mui: float) -> np.ndarray:
    y = beta * beta / (alpha * alpha)
    y1 = 1.0 - y
    mu2 = 2.0 * mui
    out = np.zeros(7, dtype=complex)
    out[0] = -mu2 * y1
    out[1] = 1.0
    out[2] = y
    out[3] = -1.0
    out[4] = (1.0 + y) / mu2
    out[5] = -1.0
    out[6] = 2.0 / mu2
    return out


def st_compound_matrix_as0(alpha: complex, beta: complex, mui: float) -> np.ndarray:
    y = beta * beta / (alpha * alpha)
    y1 = 1.0 - y
    mu2 = 2.0 * mui
    out = np.zeros((7, 7), dtype=complex)
    out[0, 0] = y1 * (1.0 + y) * 0.25
    out[0, 1] = (-(1.0 + y) / 4.0) / mu2
    out[0, 2] = (-(y * (1.0 + y) * 0.25)) / mu2
    out[0, 3] = ((1.0 + y) / 4.0) / mu2
    out[0, 4] = (-(1.0 + y) * (1.0 + y) * 0.25) / (mu2 * mu2)
    out[1, 0] = (-y1 / 4.0) * mu2
    out[1, 1] = 0.25
    out[1, 2] = y / 4.0
    out[1, 3] = -0.25
    out[1, 4] = out[0, 3]
    out[2, 0] = -2.0 * mu2 * (y * y1 * 0.25)
    out[2, 1] = 2.0 * (y / 4.0)
    out[2, 2] = 2.0 * (y * y * 0.25)
    out[2, 3] = -2.0 * out[1, 2]
    out[2, 4] = -2.0 * out[0, 2]
    out[3, 0] = mu2 * (y1 / 4.0)
    out[3, 1] = out[1, 3]
    out[3, 2] = -out[2, 1] / 2.0
    out[3, 3] = out[1, 1]
    out[3, 4] = out[0, 1]
    out[4, 0] = mu2 * mu2 * (-(y1 * y1 * 0.25))
    out[4, 1] = out[3, 0]
    out[4, 2] = -out[2, 0] / 2.0
    out[4, 3] = out[1, 0]
    out[4, 4] = out[0, 0]
    out[5, 5] = 0.5
    out[5, 6] = -1.0 / mu2
    out[6, 5] = -mu2 / 4.0
    out[6, 6] = 0.5
    return out


def st_a_matrix0_surface(alpha: complex, beta: complex, mui: float, d: float) -> np.ndarray:
    y = beta * beta / (alpha * alpha)
    y1 = 1.0 - y
    mu2 = 2.0 * mui
    exb = math.exp(-d)
    exa = exb * exb
    c = exb * (1.0 + exa) / 2.0
    s = exb * (1.0 - exa) / 2.0
    y2 = 1.0 + y
    x = d * y1
    out = np.zeros((5, 5), dtype=complex)
    out[0, 0] = c + s * x
    out[0, 1] = c * x + s * y
    out[0, 2] = -s * x / mu2
    out[0, 3] = -(s * y2 + c * x) / mu2
    out[1, 0] = s * y - c * x
    out[1, 1] = c - s * x
    out[1, 2] = (c * x - s * y2) / mu2
    out[1, 3] = -out[0, 2]
    out[2, 0] = mu2 * s * x
    out[2, 1] = mu2 * (c * x - s * y1)
    out[2, 2] = out[1, 1]
    out[2, 3] = -out[0, 1]
    out[3, 0] = -mu2 * (c * x + s * y1)
    out[3, 1] = -out[2, 0]
    out[3, 2] = -out[1, 0]
    out[3, 3] = out[0, 0]
    out[4, 4] = exb
    return out


def st_a_matrix0_buried(alpha: complex, beta: complex, mui: float, d: float) -> np.ndarray:
    y = beta * beta / (alpha * alpha)
    y1 = 1.0 - y
    mu2 = 2.0 * mui
    c = 0.5
    s = 0.5
    x = d * y1
    out = np.zeros((5, 5), dtype=complex)
    out[0, 0] = s * x
    out[0, 1] = c * x
    out[0, 2] = -s * x / mu2
    out[0, 3] = -(c * x) / mu2
    out[1, 0] = -c * x
    out[1, 1] = -s * x
    out[1, 2] = (c * x) / mu2
    out[1, 3] = -out[0, 2]
    out[2, 0] = mu2 * s * x
    out[2, 1] = mu2 * c * x
    out[2, 2] = out[1, 1]
    out[2, 3] = -out[0, 1]
    out[3, 0] = -mu2 * c * x
    out[3, 1] = -out[2, 0]
    out[3, 2] = -out[1, 0]
    out[3, 3] = out[0, 0]
    return out


def st_a_matrix1(alpha: complex, beta: complex, mui: float, _d: float) -> np.ndarray:
    y = beta * beta / (alpha * alpha)
    y1 = 1.0 - y
    mu2 = 2.0 * mui
    s = 0.5
    c = 0.5
    y2 = 1.0 + y
    out = np.zeros((5, 5), dtype=complex)
    out[0, 0] = c
    out[0, 1] = s * y
    out[0, 3] = -(s * y2) / mu2
    out[1, 0] = s * y
    out[1, 1] = c
    out[1, 2] = -(s * y2) / mu2
    out[2, 1] = -mu2 * s * y1
    out[2, 2] = out[1, 1]
    out[2, 3] = -out[0, 1]
    out[3, 0] = -mu2 * s * y1
    out[3, 2] = -out[1, 0]
    out[3, 3] = out[0, 0]
    out[4, 4] = 1.0
    return out


def st_kernel(thick: np.ndarray, alpha: np.ndarray, beta: np.ndarray, mui: np.ndarray, s: np.ndarray, src: int, *, a_matrix_func) -> np.ndarray:
    mb = len(alpha)
    b = np.eye(7, dtype=complex)
    e = np.zeros(7, dtype=complex)
    e[0] = 1.0
    e[5] = 1.0
    g = np.zeros(7, dtype=complex)
    g[4] = 1.0
    g[6] = 1.0
    z = None
    for j in range(mb - 1, -1, -1):
        if j == mb - 1 and thick[j] < 1e-4:
            g = st_initial_g(alpha[j], beta[j], mui[j])
        else:
            g = g @ st_compound_matrix_as0(alpha[j], beta[j], mui[j])
        if j == src:
            z = initial_z(s, g)
        if j < src:
            z = z @ a_matrix_func(alpha[j], beta[j], mui[j], thick[j])
    if z is None:
        raise RuntimeError("Static source coupling matrix was not initialized")
    e[2] *= 2.0
    rayl = g[0] * e[0] + g[1] * e[1] + g[2] * e[2] + g[3] * e[3] + g[4] * e[4]
    love = g[5] * e[5] + g[6] * e[6]
    gtmp = g.copy()
    for i in range(4):
        gtmp[i] = 0.0
        for j in range(5):
            gtmp[i] += b[i, j] * e[j]
    gtmp[2] /= 2.0
    gtmp[5] = b[5, 5] * e[5] + b[5, 6] * e[6]
    for i in range(3):
        dum = z[i, 1] * gtmp[0] + z[i, 2] * gtmp[1] - z[i, 3] * gtmp[2]
        z[i, 1] = -z[i, 0] * gtmp[0] + z[i, 2] * gtmp[2] + z[i, 3] * gtmp[3]
        z[i, 0] = dum
        z[i, 4] = z[i, 4] * gtmp[5]
    u = np.zeros((3, 3), dtype=complex)
    for i in range(3):
        u[i, 0] = z[i, 1] / rayl
        u[i, 1] = z[i, 0] / rayl
        u[i, 2] = z[i, 4] / love
    return u


def fft_zhu(data: np.ndarray, n: int, dt: float) -> np.ndarray:
    pi_value = math.pi if dt < 0 else -math.pi
    a = np.array(data, dtype=complex, copy=True)
    m = n // 2
    j = 0
    for i in range(1, n - 1):
        k = m
        while k <= j:
            j -= k
            k //= 2
        j += k
        if i < j:
            a[i], a[j] = a[j], a[i]
    m = 1
    step = 2
    while m < n:
        u = 1.0 + 0.0j
        w = complex(math.cos(pi_value / m), math.sin(pi_value / m))
        for j in range(0, m):
            for i in range(j, n, step):
                k = i + m
                t = a[k] * u
                a[k] = a[i] - t
                a[i] = a[i] + t
            u = u * w
        m = step
        step *= 2
    scale = -1.0 / (n * dt) if dt < 0 else dt
    for i in range(0, n):
        a[i] = scale * a[i]
    return a


def fftr_zhu(data: np.ndarray, n: int, dt: float) -> np.ndarray:
    n2 = n // 2
    delw = math.pi / n
    isg = 1j
    out = np.zeros_like(data, dtype=complex)
    work = np.array(data, dtype=complex, copy=True)
    if dt > 0:
        delw = -delw
        isg = -1j
        out = fft_zhu(work, n, dt)
    x = work[0].real
    y = work[0].imag
    work[0] = complex(x + y, x - y)
    w = delw
    for i in range(1, n2):
        j = n - i
        t = np.conj(work[j])
        g = work[i] + t
        h = work[i] - t
        h = complex(math.cos(w), math.sin(w)) * h
        work[i] = 0.5 * (g + isg * h)
        work[j] = 0.5 * (np.conj(g) + isg * np.conj(h))
        w += delw
    work[n2] = np.conj(work[n2])
    if dt < 0:
        work[0] = 0.5 * work[0]
        out = fft_zhu(work, n, dt)
    return out


def taup(ray_len: np.ndarray, topp: int, bttm: int, vps: np.ndarray, p: complex, x: float) -> complex:
    output = p * x
    pp = p * p
    for i in range(topp, bttm + 1):
        output += np.sqrt(vps[0, i] - pp) * ray_len[0, i] + np.sqrt(vps[1, i] - pp) * ray_len[1, i]
    return output


def dtdp(ray_len: np.ndarray, topp: int, bttm: int, vps: np.ndarray, p: complex, x: float) -> complex:
    pp = p * p
    output = 0.0 + 0.0j
    for j in range(topp, bttm + 1):
        output = output - ray_len[0, j] / np.sqrt(vps[0, j] - pp)
    return x + p * output


def findp0(ray_len: np.ndarray, topp: int, bttm: int, vps: np.ndarray, x: float, p0: complex) -> complex:
    p1 = complex(0.0, p0.imag)
    while p1 != p0:
        p2 = p0
        p0 = 0.5 * (p1 + p2)
        dtdp0 = dtdp(ray_len, topp, bttm, vps, p0, x)
        if abs(dtdp0) < 1e-7 or p0 == p1 or p0 == p2:
            return p0
        if dtdp0.real > 0:
            p1 = p0
            p0 = p2
    return p0


def trav(thk0: np.ndarray, vs0: np.ndarray, x: float, sdep: float) -> TravelInfo:
    nlay0 = len(vs0)
    h0 = np.zeros(nlay0, dtype=float)
    for i in range(1, nlay0):
        h0[i] = np.sum(thk0[:i])
    if not np.any(h0 == sdep):
        src_lay = int(np.max(np.where(h0 < sdep)[0]))
        thk = np.concatenate([thk0[:src_lay], [sdep - h0[src_lay], h0[src_lay + 1] - sdep], thk0[src_lay + 1 :]])
        vs = np.concatenate([vs0[: src_lay + 1], vs0[src_lay:]])
    else:
        src_lay = 0
        sdep = 1e-10
        thk = np.concatenate([thk0[:src_lay], [sdep - h0[src_lay], h0[src_lay + 1] - sdep], thk0[src_lay + 1 :]])
        vs = np.concatenate([vs0[: src_lay + 1], vs0[src_lay:]])
    num_lay = len(vs)
    ray_len = np.zeros((2, num_lay), dtype=float)
    vps = np.zeros((2, num_lay), dtype=float)
    vps[0, :] = 1.0 / (vs * vs)
    vps[1, :] = vs
    topp = 0
    bttm = src_lay
    aa = 1e20
    for k in range(topp, bttm + 1):
        ray_len[0, k] = thk[k]
        aa = min(aa, vps[0, k])
    pd = findp0(ray_len, topp, bttm, vps, x, complex(math.sqrt(aa), 1e-20))
    td = taup(ray_len, topp, bttm, vps, pd, x)
    t0 = td
    p0 = pd
    for bttm in range(src_lay + 1, num_lay - 1):
        ray_len[0, bttm] = 2.0 * thk[bttm]
        aa = min(aa, vps[0, bttm])
        p = findp0(ray_len, topp, bttm, vps, x, complex(math.sqrt(aa), 1e-20))
        aa = min(aa, vps[0, bttm + 1])
        pc = complex(math.sqrt(aa), 1e-20)
        if p.real > pc.real:
            p = pc
        t = taup(ray_len, topp, bttm, vps, p, x)
        if t.real < t0.real:
            t0 = t
            p0 = p
    return TravelInfo(t0=float(t0.real), td=float(td.real), p0=float(p0.real), pd=float(pd.real))


def write_travel_table(path: Path, xrec: np.ndarray, table: list[TravelInfo]) -> None:
    with path.open("w") as fp:
        for x, info in zip(xrec, table, strict=True):
            fp.write(f"{x:8.2f}{info.t0:8.2f}{info.td:8.2f}{info.p0:8.4f}{info.pd:8.4f}\n")


def _reference_dir(reference_root: Path, source_type: str, depth: float) -> Path | None:
    source_type = normalize_source_type(source_type)
    depth_dir = f"planeFK_{depth:0.3f}"
    if source_type == "sf":
        candidates = [
            reference_root / "sf" / "planeFK_sf" / "results" / depth_dir,
            reference_root / "planeFK_sf" / "results" / depth_dir,
            reference_root / depth_dir,
        ]
    else:
        prefix = f"planeFK_{source_type}"
        branch0 = f"{prefix}0"
        branch1 = f"{prefix}1"
        if depth <= FLOAT_TOL:
            candidates = [
                reference_root / source_type / branch0 / "planeFK",
                reference_root / branch0 / "planeFK",
            ]
        else:
            candidates = [
                reference_root / source_type / branch1 / depth_dir,
                reference_root / branch1 / depth_dir,
            ]
    for path in candidates:
        if path.is_dir():
            return path
    return None


def compare_output_dirs(reference_dir: Path, output_dir: Path, atol: float = 1e-5, rtol: float = 1e-5) -> None:
    ref_files = sorted(reference_dir.glob("rt.hk.100.*"))
    out_files = sorted(output_dir.glob("rt.hk.100.*"))
    if [p.name for p in ref_files] != [p.name for p in out_files]:
        raise AssertionError("Output file names do not match reference set")
    for ref_path, out_path in zip(ref_files, out_files, strict=True):
        ref = read_sac_like(ref_path)
        out = read_sac_like(out_path)
        if ref.npts != out.npts or ref.iftype != out.iftype or ref.leven != out.leven:
            raise AssertionError(f"Header mismatch for {out_path.name}")
        for label, left, right in (
            ("delta", ref.delta, out.delta),
            ("begin", ref.begin, out.begin),
            ("end", ref.end, out.end),
            ("t1", ref.t1, out.t1),
            ("t2", ref.t2, out.t2),
        ):
            if not (math.isnan(left) and math.isnan(right)) and not math.isclose(left, right, rel_tol=rtol, abs_tol=atol):
                raise AssertionError(f"{label} mismatch for {out_path.name}")
        if not np.allclose(ref.data, out.data, atol=atol, rtol=rtol):
            raise AssertionError(f"Waveform mismatch for {out_path.name}")
        if ref.indep is not None and out.indep is not None and not np.allclose(ref.indep, out.indep, atol=atol, rtol=rtol):
            raise AssertionError(f"Time-axis mismatch for {out_path.name}")


def solve_depth(
    depth: float,
    *,
    source_type: str,
    parameters_file: str | Path,
    model_file: str | Path,
    output_root: str | Path,
    reference_root: str | Path | None = None,
) -> RunSummary:
    source_type = normalize_source_type(source_type)
    params = load_parameters(parameters_file, depth=depth)
    thick, vs, vp, rho, qs, qp = read_model(model_file, params.md_type)
    vp0 = vp.copy()
    vs0 = vs.copy()
    rho0 = rho.copy()
    thicki, vpi, vsi, rhoi, qpi, qsi, src = insert_source_layer(thick, vp0, vs0, rho0, qp, qs, params.zsrc)
    src_vp = vpi[src]
    src_vs = vsi[src]
    src_rho = rhoi[src]
    xrec = np.array([100.0], dtype=float)
    p_travel = [trav(thick, vp0, x, params.zsrc) for x in xrec]
    s_travel = [trav(thick, vs0, x, params.zsrc) for x in xrec]
    t0 = np.array([item.t0 for item in p_travel], dtype=float)
    tp = t0.copy()
    for idx in range(len(t0)):
        t0[idx] -= params.tb * params.dt
    output_dir = Path(output_root) / f"planeFK_{depth:0.3f}"
    output_dir.mkdir(parents=True, exist_ok=True)
    write_travel_table(output_dir / "junk.p", xrec, p_travel)
    write_travel_table(output_dir / "junk.s", xrec, s_travel)

    nfft2 = params.nfft // 2
    dw = 2.0 * math.pi / (params.nfft * params.dt)
    sigma = params.sigma * dw / (2.0 * math.pi)
    wc1 = math.floor(params.f1 * params.nfft * params.dt) + 1
    wc2 = math.floor(params.f2 * params.nfft * params.dt) + 1
    wc = max(1.0, nfft2 * (1.0 - params.taper))
    taper = math.pi / (nfft2 - wc + 1.0)
    wc2 = min(wc2, wc)
    wc1 = min(wc1, wc2)
    pmin = params.pmin / src_vs
    pmax = params.pmax / src_vs
    mui = rhoi * (vsi * vsi)
    if depth <= FLOAT_TOL:
        shallow_threshold = 0.1 if source_type == "sf" else 0.3
        dk = 0.01 if params.zsrc <= shallow_threshold else params.dk * math.pi / max(float(np.max(xrec)), params.zsrc)
        kc = 10.0 if params.zsrc <= shallow_threshold else params.kc / params.zsrc
    else:
        dk = 0.01 if params.zsrc <= 0.3 else params.dk * math.pi / max(float(np.max(xrec)), params.zsrc) * 0.2
        kc = 10.0 if params.zsrc <= 0.3 else params.kc / params.zsrc
    const = dk / (2.0 * math.pi)
    kc = kc * kc
    s = source(src_vp, src_vs, src_rho, source_type)
    n_components = component_count(source_type)
    dsum = np.zeros((len(xrec), n_components, nfft2), dtype=complex)
    u0 = st_kernel(thicki, vpi, vsi, mui, s, src, a_matrix_func=st_a_matrix0_surface if depth <= FLOAT_TOL else st_a_matrix0_buried)
    u1 = None if depth <= FLOAT_TOL else st_kernel(thicki, vpi, vsi, mui, s, src, a_matrix_func=st_a_matrix1)
    alpha = np.zeros_like(vpi, dtype=complex)
    beta = np.zeros_like(vsi, dtype=complex)
    for j in range(int(wc1), nfft2 + 1):
        omega = (j - 1) * dw
        w = complex(omega, -sigma)
        for i in range(len(vsi)):
            att = np.log(w / (2.0 * math.pi)) / math.pi + 0.5j
            alpha[i] = vpi[i] * (1.0 + att / qpi[i])
            beta[i] = vsi[i] * (1.0 + att / qsi[i])
            mui[i] = rhoi[i] * vsi[i] * vsi[i]
        k = omega * pmin + 0.5 * dk
        inside = kc + ((25.0 if depth <= FLOAT_TOL else 1.0) * (pmax * omega) ** 2)
        n = max(math.floor((math.sqrt(inside) - k) / dk), 0)
        for _ in range(n):
            u = kernel(thicki, alpha, beta, mui, k, w, s, src, scale_by_k=source_type != "sf")
            for ix in range(len(xrec)):
                aj0, aj1, _aj2 = compute_bessel(k * xrec[ix])
                if source_type == "sf":
                    approx = u0 if depth <= FLOAT_TOL else math.exp(-k * params.zsrc) * (u0 * k + u1)
                else:
                    approx = u0 * k if depth <= FLOAT_TOL else math.exp(-k * params.zsrc) * (u0 * k * k + u1 * k)
                dsum[ix, 0, j - 1] += (u[0, 0] - approx[0, 0]) * aj0
                dsum[ix, 1, j - 1] -= (u[0, 1] - approx[0, 1]) * aj1
                dsum[ix, 2, j - 1] -= (u[0, 2] - approx[0, 2]) * aj1
                if source_type == "ex":
                    continue
                z = k * xrec[ix]
                nf = (u[1, 1] + u[1, 2] - approx[1, 1] - approx[1, 2]) * aj1 / z
                dsum[ix, 3, j - 1] += (u[1, 0] - approx[1, 0]) * aj1
                dsum[ix, 4, j - 1] += (u[1, 1] - approx[1, 1]) * aj0 - nf
                dsum[ix, 5, j - 1] += (u[1, 2] - approx[1, 2]) * aj0 - nf
                if source_type == "sf":
                    continue
                nf = 2.0 * (u[2, 1] + u[2, 2] - approx[2, 1] - approx[2, 2]) * _aj2 / z
                dsum[ix, 6, j - 1] += (u[2, 0] - approx[2, 0]) * _aj2
                dsum[ix, 7, j - 1] += (u[2, 1] - approx[2, 1]) * aj1 - nf
                dsum[ix, 8, j - 1] += (u[2, 2] - approx[2, 2]) * aj1 - nf
            k += dk
        for ix in range(len(xrec)):
            if depth <= FLOAT_TOL:
                if source_type == "sf":
                    dsum[ix, 0, j - 1] += u0[0, 0] / xrec[ix] / dk
                    dsum[ix, 1, j - 1] -= u0[0, 1] / xrec[ix] / dk
                    dsum[ix, 2, j - 1] -= u0[0, 2] / xrec[ix] / dk
                    nf_cor = (u0[1, 1] + u0[1, 2]) / xrec[ix] / dk
                    dsum[ix, 3, j - 1] += u0[1, 0] / xrec[ix] / dk
                    dsum[ix, 4, j - 1] += u0[1, 1] / xrec[ix] / dk - nf_cor
                    dsum[ix, 5, j - 1] += u0[1, 2] / xrec[ix] / dk - nf_cor
                else:
                    dsum[ix, 1, j - 1] -= u0[0, 1] / (xrec[ix] * xrec[ix] * dk)
                    dsum[ix, 2, j - 1] -= u0[0, 2] / (xrec[ix] * xrec[ix] * dk)
                    if source_type == "dc":
                        nf_cor = (u0[1, 1] + u0[1, 2]) / (xrec[ix] * xrec[ix] * dk)
                        dsum[ix, 3, j - 1] += u0[1, 0] / (xrec[ix] * xrec[ix] * dk)
                        dsum[ix, 4, j - 1] -= nf_cor
                        dsum[ix, 5, j - 1] -= nf_cor
                        nf_cor = 2.0 * (u0[2, 1] + u0[2, 2]) / (xrec[ix] * xrec[ix] * dk)
                        dsum[ix, 6, j - 1] += 2.0 * u0[2, 0] / (xrec[ix] * xrec[ix] * dk)
                        dsum[ix, 7, j - 1] += u0[2, 1] / (xrec[ix] * xrec[ix] * dk) - nf_cor
                        dsum[ix, 8, j - 1] += u0[2, 2] / (xrec[ix] * xrec[ix] * dk) - nf_cor
            else:
                r = math.sqrt(xrec[ix] * xrec[ix] + params.zsrc * params.zsrc)
                if source_type == "sf":
                    i00 = 1.0 / r
                    i10 = params.zsrc / (r**3)
                    in11 = xrec[ix] / (r + params.zsrc)
                    i01 = xrec[ix] / r / (r + params.zsrc)
                    i11 = xrec[ix] / (r**3)
                    dsum[ix, 0, j - 1] += (u0[0, 0] * i10 + u1[0, 0] * i00) / dk
                    dsum[ix, 1, j - 1] -= (u0[0, 1] * i11 + u1[0, 1] * i01) / dk
                    dsum[ix, 2, j - 1] -= (u0[0, 2] * i11 + u1[0, 2] * i01) / dk
                    nf_cor = (
                        u0[1, 1] / xrec[ix] * i01
                        + u1[1, 1] / xrec[ix] * in11
                        + u0[1, 2] / xrec[ix] * i01
                        + u1[1, 2] / xrec[ix] * in11
                    ) / dk
                    dsum[ix, 3, j - 1] += (u0[1, 0] * i11 + u1[1, 0] * i01) / dk
                    dsum[ix, 4, j - 1] += (u0[1, 1] * i10 + u1[1, 1] * i00) / dk - nf_cor
                    dsum[ix, 5, j - 1] += (u0[1, 2] * i10 + u1[1, 2] * i00) / dk - nf_cor
                else:
                    i10 = params.zsrc / (r**3)
                    i20 = (3.0 * params.zsrc * params.zsrc / (r * r) - 1.0) / (r**3)
                    i21 = 3.0 * xrec[ix] * params.zsrc / (r**5)
                    i11 = xrec[ix] / (r**3)
                    dsum[ix, 0, j - 1] += (u0[0, 0] * i20 + u1[0, 0] * i10) / dk
                    dsum[ix, 1, j - 1] -= (u0[0, 1] * i21 + u1[0, 1] * i11) / dk
                    dsum[ix, 2, j - 1] -= (u0[0, 2] * i21 + u1[0, 2] * i11) / dk
                    if source_type == "dc":
                        i01 = xrec[ix] / r / (r + params.zsrc)
                        i02 = 2.0 / (r + params.zsrc) - 1.0 / r
                        i12 = 2.0 / r / (r + params.zsrc) - params.zsrc / (r**3)
                        i22 = 3.0 * xrec[ix] * xrec[ix] / (r**5)
                        nf_cor = (
                            u0[1, 1] * i11
                            + u1[1, 1] * i01
                            + u0[1, 2] * i11
                            + u1[1, 2] * i01
                        ) / xrec[ix] / dk
                        dsum[ix, 3, j - 1] += (u0[1, 0] * i21 + u1[1, 0] * i11) / dk
                        dsum[ix, 4, j - 1] += (u0[1, 1] * i20 + u1[1, 1] * i10) / dk - nf_cor
                        dsum[ix, 5, j - 1] += (u0[1, 2] * i20 + u1[1, 2] * i10) / dk - nf_cor
                        nf_cor = 2.0 * (
                            u0[2, 1] * i12
                            + u1[2, 1] * i02
                            + u0[2, 2] * i12
                            + u1[2, 2] * i02
                        ) / xrec[ix] / dk
                        dsum[ix, 6, j - 1] += (u0[2, 0] * i22 + u1[2, 0] * i12) / dk
                        dsum[ix, 7, j - 1] += (u0[2, 1] * i21 + u1[2, 1] * i11) / dk - nf_cor
                        dsum[ix, 8, j - 1] += (u0[2, 2] * i21 + u1[2, 2] * i11) / dk - nf_cor
        filter_value = const
        if j > wc:
            filter_value *= 0.5 * (1.0 + math.cos((j - wc) * taper))
        if j < wc2:
            filter_value *= 0.5 * (1.0 + math.cos((wc2 - j) * math.pi / (wc2 - wc1)))
        for ix in range(len(xrec)):
            dsum[ix, :, j - 1] *= filter_value * complex(math.cos(omega * t0[ix]), math.sin(omega * t0[ix]))
    dt_out = params.dt / params.smth
    nfft_out = int(params.smth * params.nfft)
    nfft3 = nfft_out // 2
    dfac = math.exp(sigma * dt_out)
    for ix in range(len(xrec)):
        for il in range(n_components):
            data = np.zeros(nfft_out, dtype=complex)
            data[:nfft2] = dsum[ix, il, :]
            t0data = fftr_zhu(data, nfft3, -dt_out)
            tdata = np.zeros(nfft_out, dtype=np.float32)
            zfac = math.exp(sigma * t0[ix])
            for j in range(nfft3):
                tdata[2 * j] = np.float32(t0data[j].real * zfac)
                zfac *= dfac
                tdata[2 * j + 1] = np.float32(t0data[j].imag * zfac)
                zfac *= dfac
            tout = (np.arange(nfft_out, dtype=np.float64) * dt_out + t0[ix]).astype(np.float32)
            write_time_sac_like(
                output_dir / f"rt.hk.{xrec[ix]:.0f}.{il}",
                tout,
                tdata,
                t1=tp[ix],
                t2=s_travel[ix].t0,
                delta=dt_out,
                begin=t0[ix],
                end=t0[ix] + (nfft_out - 1) * dt_out,
            )
    verified = False
    reference_dir = _reference_dir(Path(reference_root), source_type, depth) if reference_root is not None else None
    if reference_dir is not None:
        compare_output_dirs(reference_dir, output_dir)
        verified = True
    return RunSummary(source_type=source_type, depth=depth, output_dir=output_dir, reference_dir=reference_dir, verified=verified)
