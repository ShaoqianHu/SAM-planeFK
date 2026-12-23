from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


UNDEFINED_FLOAT = np.float32(-12345.0)
UNDEFINED_INT = np.int32(-12345)


@dataclass
class SacLikeTrace:
    delta: float
    begin: float
    end: float
    t1: float
    t2: float
    npts: int
    iftype: int
    leven: int
    data: np.ndarray
    indep: np.ndarray | None


def _pack_strings(strings: list[str]) -> bytes:
    return b"".join(((value if value.strip() else "-12345")[:8].ljust(8)).encode("ascii") for value in strings)


def write_time_sac_like(
    path: str | Path,
    time: np.ndarray,
    data: np.ndarray,
    *,
    t1: float | None = None,
    t2: float | None = None,
    delta: float | None = None,
    begin: float | None = None,
    end: float | None = None,
) -> None:
    file_path = Path(path)
    file_path.parent.mkdir(parents=True, exist_ok=True)

    time = np.asarray(time, dtype=np.float32)
    data = np.asarray(data, dtype=np.float32)
    if time.ndim != 1 or data.ndim != 1 or len(time) != len(data):
        raise ValueError("time and data must be 1-D arrays with the same length")

    floats = np.full(70, UNDEFINED_FLOAT, dtype="<f4")
    ints = np.full(40, UNDEFINED_INT, dtype="<i4")
    strings = [""] * 24

    floats[0] = np.float32(delta if delta is not None else (time[1] - time[0] if len(time) > 1 else 0.0))
    floats[5] = np.float32(begin if begin is not None else time[0])
    floats[6] = np.float32(end if end is not None else time[-1])
    if t1 is not None:
        floats[11] = np.float32(t1)
    if t2 is not None:
        floats[12] = np.float32(t2)

    ints[6] = np.int32(6)
    ints[9] = np.int32(len(data))
    ints[15] = np.int32(1)
    ints[35] = np.int32(1)

    raw = bytearray()
    raw.extend(floats.tobytes())
    raw.extend(ints.tobytes())
    raw.extend(_pack_strings(strings))
    raw.extend(data.astype("<f4", copy=False).tobytes())
    raw.extend(time.astype("<f4", copy=False).tobytes())
    file_path.write_bytes(raw)


def read_sac_like(path: str | Path) -> SacLikeTrace:
    raw = Path(path).read_bytes()
    header_end = 70 * 4 + 40 * 4 + 192
    floats = np.frombuffer(raw[: 70 * 4], dtype="<f4").copy()
    ints = np.frombuffer(raw[70 * 4 : 70 * 4 + 40 * 4], dtype="<i4").copy()
    payload = np.frombuffer(raw[header_end:], dtype="<f4").copy()

    npts = int(ints[9])
    data = payload[:npts]
    indep = payload[npts : 2 * npts] if payload.size >= 2 * npts else None
    t1 = float(floats[11])
    if t1 == float(UNDEFINED_FLOAT):
        t1 = float("nan")
    t2 = float(floats[12])
    if t2 == float(UNDEFINED_FLOAT):
        t2 = float("nan")

    return SacLikeTrace(
        delta=float(floats[0]),
        begin=float(floats[5]),
        end=float(floats[6]),
        t1=t1,
        t2=t2,
        npts=npts,
        iftype=int(ints[15]),
        leven=int(ints[35]),
        data=data,
        indep=indep,
    )
