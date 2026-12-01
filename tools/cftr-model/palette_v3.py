"""Verified v3 color-vision palette for CFTR structures and web visualizers.

Values come from the CFTR gallery look council (films/measured-shapes-cftr/palette_cvd_v3.py):
- Linear RGB values are shader/Cycles base colors.
- sRGB hex and unit triples are Gamma-encoded for CSS :root tokens and WebGL2 RGBA8 textures.
Standard library only.
"""
from __future__ import annotations

import itertools
import math

V3_LINEAR_RGB: dict[str, tuple[float, float, float]] = {
    "TMD1": (0.24, 0.31, 0.75),
    "NBD1": (0.06, 0.44, 0.32),
    "R region": (0.33, 0.28, 0.41),
    "TMD2": (0.92, 0.78, 0.36),
    "NBD2": (0.85, 0.48, 0.62),
    "other CFTR": (0.90, 0.88, 0.84),
    "medicine": (1.00, 0.42, 0.05),
    "ATP": (0.67, 0.84, 1.00),
    "PKA": (0.04, 0.16, 0.20),
    "unassigned": (0.12, 0.18, 0.12),
    "low-res": (0.63, 0.50, 0.94),
}

CVD_MATRICES = {
    "protan": (
        (0.152286, 1.052583, -0.204868),
        (0.114503, 0.786281, 0.099216),
        (-0.003882, -0.048116, 1.051998),
    ),
    "deutan": (
        (0.367322, 0.860646, -0.227968),
        (0.280085, 0.672501, 0.047413),
        (-0.011820, 0.042940, 0.968881),
    ),
    "tritan": (
        (1.255528, -0.076749, -0.178779),
        (-0.078411, 0.930809, 0.147602),
        (0.004733, 0.691367, 0.303900),
    ),
}


def linear_to_srgb_unit(rgb: tuple[float, float, float]) -> tuple[float, float, float]:
    def enc(c: float) -> float:
        c = min(1.0, max(0.0, c))
        return round(12.92 * c if c <= 0.0031308 else 1.055 * (c ** (1.0 / 2.4)) - 0.055, 4)

    return tuple(enc(c) for c in rgb)  # type: ignore[return-value]


def linear_to_srgb_hex(rgb: tuple[float, float, float]) -> str:
    u = linear_to_srgb_unit(rgb)
    return "#{:02X}{:02X}{:02X}".format(*(round(255 * c) for c in u))


V3_SRGB_UNIT: dict[str, tuple[float, float, float]] = {k: linear_to_srgb_unit(v) for k, v in V3_LINEAR_RGB.items()}
V3_SRGB_HEX: dict[str, str] = {k: linear_to_srgb_hex(v) for k, v in V3_LINEAR_RGB.items()}


def _to_lab(rgb: tuple[float, float, float]) -> tuple[float, float, float]:
    r, g, b = (min(max(c, 0.0), 1.0) for c in rgb)
    x = 0.4124 * r + 0.3576 * g + 0.1805 * b
    y = 0.2126 * r + 0.7152 * g + 0.0722 * b
    z = 0.0193 * r + 0.1192 * g + 0.9505 * b
    f = lambda t: t ** (1.0 / 3.0) if t > 0.008856 else 7.787 * t + 16.0 / 116.0
    fx, fy, fz = f(x / 0.95047), f(y), f(z / 1.08883)
    return 116.0 * fy - 16.0, 500.0 * (fx - fy), 200.0 * (fy - fz)


def ciede2000(l1: tuple[float, float, float], l2: tuple[float, float, float]) -> float:
    L1, a1, b1 = l1
    L2, a2, b2 = l2
    C1, C2 = math.hypot(a1, b1), math.hypot(a2, b2)
    Cb = (C1 + C2) / 2.0
    G = 0.5 * (1.0 - math.sqrt(Cb ** 7 / (Cb ** 7 + 25.0 ** 7)))
    a1p, a2p = (1.0 + G) * a1, (1.0 + G) * a2
    C1p, C2p = math.hypot(a1p, b1), math.hypot(a2p, b2)
    h1p = math.degrees(math.atan2(b1, a1p)) % 360.0
    h2p = math.degrees(math.atan2(b2, a2p)) % 360.0
    dLp, dCp = L2 - L1, C2p - C1p
    if C1p * C2p == 0.0:
        dhp = 0.0
    elif abs(h2p - h1p) <= 180.0:
        dhp = h2p - h1p
    elif h2p > h1p:
        dhp = h2p - h1p - 360.0
    else:
        dhp = h2p - h1p + 360.0
    dHp = 2.0 * math.sqrt(C1p * C2p) * math.sin(math.radians(dhp / 2.0))
    Lbp, Cbp = (L1 + L2) / 2.0, (C1p + C2p) / 2.0
    if C1p * C2p == 0.0:
        hbp = h1p + h2p
    elif abs(h1p - h2p) <= 180.0:
        hbp = (h1p + h2p) / 2.0
    elif (h1p + h2p) < 360.0:
        hbp = (h1p + h2p + 360.0) / 2.0
    else:
        hbp = (h1p + h2p - 360.0) / 2.0
    T = (
        1.0
        - 0.17 * math.cos(math.radians(hbp - 30.0))
        + 0.24 * math.cos(math.radians(2.0 * hbp))
        + 0.32 * math.cos(math.radians(3.0 * hbp + 6.0))
        - 0.20 * math.cos(math.radians(4.0 * hbp - 63.0))
    )
    Sl = 1.0 + 0.015 * (Lbp - 50.0) ** 2 / math.sqrt(20.0 + (Lbp - 50.0) ** 2)
    Sc, Sh = 1.0 + 0.045 * Cbp, 1.0 + 0.015 * Cbp * T
    Rt = -2.0 * math.sin(math.radians(60.0 * math.exp(-(((hbp - 275.0) / 25.0) ** 2)))) * math.sqrt(
        Cbp ** 7 / (Cbp ** 7 + 25.0 ** 7)
    )
    return math.sqrt((dLp / Sl) ** 2 + (dCp / Sc) ** 2 + (dHp / Sh) ** 2 + Rt * (dCp / Sc) * (dHp / Sh))


def check_palette_cvd(jobs_linear: dict[str, tuple[float, float, float]] = V3_LINEAR_RGB, min_de2000: float = 9.5) -> dict[str, float]:
    """Return minimum pairwise CIEDE2000 across normal, protan, deutan, tritan; raise ValueError if below threshold."""
    mins: dict[str, float] = {}
    for mode in ("normal", "protan", "deutan", "tritan"):
        if mode == "normal":
            sim = jobs_linear
        else:
            m = CVD_MATRICES[mode]
            sim = {k: tuple(sum(m[i][j] * v[j] for j in range(3)) for i in range(3)) for k, v in jobs_linear.items()}  # type: ignore[misc]
        labs = {k: _to_lab(v) for k, v in sim.items()}
        pair_min = min(ciede2000(labs[a], labs[b]) for a, b in itertools.combinations(jobs_linear, 2))
        mins[mode] = round(pair_min, 2)
        if pair_min < min_de2000:
            raise ValueError(f"Palette {mode} minimum CIEDE2000 {pair_min:.2f} < {min_de2000}")
    return mins
