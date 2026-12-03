"""
Isoline construction and lane label placement (future work, see README.md in this folder)
=========================================================================================

Stand-alone reference implementation. It imports thermoplot's modules from src/ but does NOT change them.
Run from the repository root:

    python future_improvements/isoline_label_placement/lane_labels.py               # all four example configs
    python future_improvements/isoline_label_placement/lane_labels.py examples/config/CO2_TS.ini
    python future_improvements/isoline_label_placement/lane_labels.py --debug       # draw the lanes used for label placement
    python future_improvements/isoline_label_placement/lane_labels.py --show        # also open the figures
    python future_improvements/isoline_label_placement/lane_labels.py --old-values  # keep the current (non-round) iso-values

The number of isolines per family comes from the config (n_quality_isolines, n_isobars, ...; defaults in config.py).
With round iso-values the count is the one closest to that number; with --old-values it is exactly that number.

Per config, one PNG is written to output/<config>.png in this folder: robust isolines (see "ISOLINE TRACING"),
labels on a rectangle inset from the frame ("lane"), one lane depth per family; each line is labelled where it
crosses the lane, on the side the family mostly exits.

All geometry is done in normalised axes coordinates (u, v) in [0, 1]^2, with log10 for a log y-axis, so the
same code works for T-s and p-h diagrams.
"""
###########################################
# Imports
###########################################
import argparse
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import matplotlib
from matplotlib import ticker

ROOT = Path(__file__).resolve().parents[2]       # repository root
sys.path.insert(0, str(ROOT / "src"))

from thermoplot.config import Config                                                   # noqa: E402
from thermoplot.coolprop_interface import CoolPropAbstractState                        # noqa: E402
from thermoplot.isolines import construct_saturation_dome, construct_critical_isoline  # noqa: E402
from thermoplot.utils import extract_critical_point                                    # noqa: E402

OUT_DIR = Path(__file__).resolve().parent / "output"
EXAMPLE_CONFIGS = ["CO2_TS", "CO2_PH", "R1234ze(E)_TS", "R1234ze(E)_PH"]

FIGSIZE = (10, 7)     # as in thermoplot
DPI = 110
FONT = 9

QUALITY_COLOR = '#1a3a6b'
ISO2_COLOR = '#6ab0de'    # isobars (TS) / isentropes (PH)
ISO3_COLOR = '#e07b20'    # isenthalps (TS) / isotherms (PH)





###########################################
# Normalised plot box
###########################################
class Box:
    """Maps data coordinates to normalised axes coordinates (u, v) in [0, 1]^2 and back. Log-aware in y."""
    def __init__(self, xlim, ylim, ylog):
        self.x0, self.x1 = map(float, xlim)
        self.y0, self.y1 = map(float, ylim)
        self.ylog = ylog

    def to_uv(self, x, y):
        x = np.asarray(x, float)
        y = np.asarray(y, float)
        u = (x - self.x0) / (self.x1 - self.x0)
        if self.ylog:
            with np.errstate(divide='ignore', invalid='ignore'):
                v = (np.log10(y) - np.log10(self.y0)) / (np.log10(self.y1) - np.log10(self.y0))
        else:
            v = (y - self.y0) / (self.y1 - self.y0)
        return u, v

    def from_uv(self, u, v):
        x = self.x0 + np.asarray(u) * (self.x1 - self.x0)
        if self.ylog:
            y = 10 ** (np.log10(self.y0) + np.asarray(v) * (np.log10(self.y1) - np.log10(self.y0)))
        else:
            y = self.y0 + np.asarray(v) * (self.y1 - self.y0)
        return x, y

    def grid(self, n=25):
        xs = np.linspace(self.x0, self.x1, n)
        ys = np.geomspace(self.y0, self.y1, n) if self.ylog else np.linspace(self.y0, self.y1, n)
        X, Y = np.meshgrid(xs, ys)
        return X.ravel(), Y.ravel()





###########################################
# ISOLINE TRACING (the proposed robust routine)
###########################################
# The routine has four ingredients, each fixing one cause of lines stopping short:
#   1. Sweep range from the plot box: the sweep variable w (monotone along the isoline) is swept over the range that
#      w takes on the WHOLE box (sampled on a grid) plus a margin. Exception, by choice: isenthalps (T-s) have their
#      upper end on the highest isobar drawn (3*p_crit in thermoplot), so they deliberately stop there.
#   2. Adaptive refinement: wherever two consecutive points are further apart than `tol` (in axes units) and near the
#      box, a midpoint in w is inserted. This makes the choice of sweep variable uncritical (a near-vertical isobar
#      swept in T or a near-horizontal one both end up evenly resolved on screen).
#   3. Validity-edge bisection: where a finite point neighbours a NaN (property call failed: EOS limit, triple point,
#      ...), the interval is bisected so the line runs right up to where the library stops giving answers.
#   4. No range mask. NaN gaps split the line into pieces, and every piece is clipped EXACTLY to the box
#      (Liang-Barsky), so a piece ends on the frame, and a line leaving and re-entering becomes two pieces instead of
#      being joined by a straight chord.
# Any other piece that still ends inside the box is reported (see report_terminations).

def trace(f: Callable, w_lo: float, w_hi: float, box: Box, wlog=False, n0=80, tol=0.006,
          max_iter=14, margin=0.15, max_pts=8000):
    """Adaptive sampling of x(w), y(w) = f(w) for w in [w_lo, w_hi]. Returns data-coordinate arrays (with NaNs)."""
    if not (np.isfinite(w_lo) and np.isfinite(w_hi)) or w_hi <= w_lo:
        return np.array([]), np.array([])
    W = np.geomspace(w_lo, w_hi, n0) if wlog else np.linspace(w_lo, w_hi, n0)
    X, Y = f(W)
    for _ in range(max_iter):
        U, V = box.to_uv(X, Y)
        fin = np.isfinite(U) & np.isfinite(V)
        near = fin & (U > -margin) & (U < 1 + margin) & (V > -margin) & (V < 1 + margin)
        step = np.hypot(np.diff(U), np.diff(V))
        both = fin[:-1] & fin[1:]
        near_pair = near[:-1] | near[1:]
        with np.errstate(invalid='ignore'):
            refine = both & ((near_pair & (step > tol)) | (step > 0.5))
        rel_gap = np.abs(np.diff(W)) / (np.abs(W[1:]) + 1e-300)
        edge = (fin[:-1] ^ fin[1:]) & near_pair & (rel_gap > 1e-7)
        mask = refine | edge
        if not mask.any() or len(W) > max_pts:
            break
        i = np.nonzero(mask)[0]
        Wm = np.sqrt(W[i] * W[i + 1]) if wlog else 0.5 * (W[i] + W[i + 1])
        Xm, Ym = f(Wm)
        W = np.concatenate([W, Wm]); X = np.concatenate([X, Xm]); Y = np.concatenate([Y, Ym])
        order = np.argsort(W)
        W, X, Y = W[order], X[order], Y[order]
    return X, Y


def _liang_barsky(x0, y0, x1, y1):
    """Clip segment to the unit square. Returns (p_in, p_out, exits) or None."""
    dx, dy = x1 - x0, y1 - y0
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x0), (dx, 1 - x0), (-dy, y0), (dy, 1 - y0)):
        if p == 0:
            if q < 0:
                return None
        else:
            r = q / p
            if p < 0:
                t0 = max(t0, r)
            else:
                t1 = min(t1, r)
    if t0 > t1:
        return None
    return (x0 + t0 * dx, y0 + t0 * dy), (x0 + t1 * dx, y0 + t1 * dy), t1 < 1.0


def clip_to_box(U, V) -> list[np.ndarray]:
    """Split at NaN and clip to [0,1]^2. Returns a list of (n, 2) arrays in uv, each a visible piece."""
    pieces, cur = [], []
    for k in range(len(U) - 1):
        if not (np.isfinite(U[k]) and np.isfinite(V[k]) and np.isfinite(U[k + 1]) and np.isfinite(V[k + 1])):
            if len(cur) >= 2:
                pieces.append(cur)
            cur = []
            continue
        c = _liang_barsky(U[k], V[k], U[k + 1], V[k + 1])
        if c is None:
            if len(cur) >= 2:
                pieces.append(cur)
            cur = []
            continue
        a, b, exits = c
        if cur and np.hypot(cur[-1][0] - a[0], cur[-1][1] - a[1]) > 1e-12:
            if len(cur) >= 2:
                pieces.append(cur)
            cur = []
        if not cur:
            cur = [a]
        cur.append(b)
        if exits:
            if len(cur) >= 2:
                pieces.append(cur)
            cur = []
    if len(cur) >= 2:
        pieces.append(cur)
    out = [np.array(p) for p in pieces]
    return [p for p in out if arclen(p)[-1] > 1e-3]


def arclen(piece):
    return np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(piece, axis=0).T))])


def on_frame(p, eps=1e-6):
    return p[0] < eps or p[0] > 1 - eps or p[1] < eps or p[1] > 1 - eps





###########################################
# Iso-value selection
###########################################
# The number of isolines per family is taken from the config (n_quality_isolines, n_isobars, ...; defaults in
# config.py). Round values cannot always give exactly n lines over a given range, so of all round spacings the one
# whose number of lines is closest to n is taken; on a tie, the roundest spacing (earliest in the candidate list).
# Use --old-values for exactly n lines.

def _closest(candidates, n):
    """candidates: list of value arrays, roundest first. Returns the one whose length is closest to n."""
    return min(enumerate(candidates), key=lambda ic: (abs(len(ic[1]) - n), ic[0]))[1]


# step mantissas for linear families, roundest first; sorted, neighbouring steps differ by at most a factor 4/3, so
# the number of lines can always be brought to within about 15 % of n
LIN_MANTISSAS = (1, 2, 5, 2.5, 4, 3, 1.5, 6, 8, 1.2)
# values per decade for logarithmic families, sparsest first
LOG_MANTISSAS = ([1], [1, 2, 5], [1, 2, 3, 5], [1, 1.5, 2, 3, 5], [1, 1.5, 2, 3, 5, 7], [1, 1.5, 2, 3, 4, 5, 7],
                 [1, 1.5, 2, 2.5, 3, 4, 5, 7], [1, 1.5, 2, 2.5, 3, 4, 5, 6, 8], [1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8],
                 [1, 1.2, 1.4, 1.6, 1.8, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8],
                 [1, 1.2, 1.4, 1.6, 1.8, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 9])


def nice_linear(lo, hi, n):
    """Multiples of a round step (mantissa from LIN_MANTISSAS) strictly inside (lo, hi), about n of them."""
    k0 = int(np.floor(np.log10((hi - lo) / max(n, 1))))
    cands = []
    for m in LIN_MANTISSAS:
        for k in range(k0 - 1, k0 + 2):
            step = m * 10.0 ** k
            vals = np.arange(np.floor(lo / step), np.ceil(hi / step) + 1) * step
            vals = np.round(vals, max(0, 2 - k))                     # remove float noise (0.30000000000000004)
            cands.append(vals[(vals > lo) & (vals < hi)])
    return _closest(cands, n)


def nice_log(lo, hi, n):
    """Round values (fixed mantissas per decade, from LOG_MANTISSAS) strictly inside (lo, hi), about n of them."""
    decades = range(int(np.floor(np.log10(lo))) - 1, int(np.ceil(np.log10(hi))) + 1)
    cands = []
    for mant in LOG_MANTISSAS:
        vals = np.unique([m * 10.0 ** k for k in decades for m in mant])
        cands.append(vals[(vals > lo) & (vals < hi)])
    return _closest(cands, n)


def nice_quality(n):
    """Qualities 0, 1/k, ..., 1 with a round step 1/k, n of them as closely as possible (n counts 0 and 1, as in
    np.linspace(0, 1, n) in thermoplot)."""
    return _closest([np.round(np.linspace(0, 1, k + 1), 2) for k in (2, 4, 5, 10, 20)], n)


def range_over_box(AS, prop, box, xname, yname):
    X, Y = box.grid(25)
    Z = AS.PropsSI(prop, yname, Y, xname, X)
    Z = Z[np.isfinite(Z)]
    return (Z.min(), Z.max()) if Z.size else (np.nan, np.nan)





###########################################
# Families of isolines
###########################################
@dataclass
class Family:
    name: str
    color: str
    fmt_short: Callable
    fmt_named: Callable
    lines: list = field(default_factory=list)          # list of dict(value=..., pieces=[uv arrays])


def _pieces(box, X, Y):
    U, V = box.to_uv(X, Y)
    return clip_to_box(U, V)


def build_robust_families(cfg, AS, box, nice_values=True):
    st = cfg.thermoplot_settings
    dt = st["diagram_type"]
    fams = []
    m = 0.15  # sweep margin as a fraction of the axis span

    if dt == "TS":
        s_lo, s_hi = st["S_range"]; T_lo, T_hi = st["T_range"]
        T_crit, p_crit = AS.PropsSI("Tcrit"), AS.PropsSI("Pcrit")
        T_trip = AS._abstract_state.Ttriple()
        T_a = max(T_trip * 1.0001, T_lo - m * (T_hi - T_lo)); T_b = T_hi + m * (T_hi - T_lo)

        # quality
        q_vals = nice_quality(st["n_quality_isolines"]) if nice_values else np.linspace(0, 1, st["n_quality_isolines"])
        fam = Family("quality", QUALITY_COLOR, lambda v: f"{v:.2f}", lambda v: f"x = {v:.2f}")
        s_c = extract_critical_point(cfg, AS)[0, 0]
        for q in q_vals:
            X, Y = trace(lambda T: (AS.PropsSI("S", "T", T, "Q", np.full_like(T, q)), T),
                         T_a, T_crit * (1 - 1e-6), box)
            X, Y = np.append(X, s_c), np.append(Y, T_crit)
            fam.lines.append(dict(value=q, pieces=_pieces(box, X, Y)))
        fams.append(fam)

        # isobars: liquid branch + two-phase bridge + vapour branch, each traced adaptively
        p_min, p_max = range_over_box(AS, "P", box, "S", "T")
        if nice_values:
            p_vals = nice_log(p_min, min(p_max, 3 * p_crit), st["n_isobars"])
        else:
            p_vals = np.geomspace(max(AS.PropsSI("P", "T", T_trip * 1.001, "Q", 0) * 1.1, 1e3), 3 * p_crit, st["n_isobars"])
        fam = Family("isobar", ISO2_COLOR, lambda v: f"{v/1e3:g}", lambda v: f"p = {v/1e3:g} kPa")
        for p in p_vals:
            f = lambda T, p=p: (AS.PropsSI("S", "P", np.full_like(T, p), "T", T), T)
            # no saturation crossing above p_crit, and none below the triple-point pressure (vapour only): one branch
            T_sat = AS.PropsSI("T", "P", p, "Q", 0) if p < p_crit else np.nan
            if np.isfinite(T_sat):
                s_l, s_v = AS.PropsSI("S", "P", p, "Q", 0), AS.PropsSI("S", "P", p, "Q", 1)
                X1, Y1 = trace(f, T_a, T_sat * (1 - 1e-7), box)
                X2, Y2 = trace(f, T_sat * (1 + 1e-7), T_b, box)
                X = np.concatenate([X1, [s_l, s_v], X2]); Y = np.concatenate([Y1, [T_sat, T_sat], Y2])
            else:
                X, Y = trace(f, T_a, T_b, box)
            fam.lines.append(dict(value=p, pieces=_pieces(box, X, Y)))
        fams.append(fam)

        # isenthalps: swept in log(p). Upper end deliberately capped at the HIGHEST ISOBAR DRAWN (a design choice: the
        # isenthalps end exactly on that isobar, inside the frame; as in thermoplot, where the highest isobar is
        # 3*p_crit). The lower end follows the sweep-range rule, so they reach the frame on the low-pressure side.
        # Iso-values are taken from the part of the box below the cap only, so no isenthalp is drawn that would only
        # appear as a sliver next to the cap.
        p_cap = float(np.max(p_vals))
        Xg, Yg = box.grid(25)
        Pg = AS.PropsSI("P", "T", Yg, "S", Xg)
        Hg = AS.PropsSI("H", "T", Yg, "S", Xg)
        Hg = Hg[np.isfinite(Hg) & np.isfinite(Pg) & (Pg <= p_cap)]
        h_min, h_max = Hg.min(), Hg.max()
        n_h = st["n_isenthalps"]
        h_vals = nice_linear(h_min, h_max, n_h) if nice_values else np.linspace(h_min * 0.95, h_max * 1.05, n_h)
        pw_lo, pw_hi = min(1e3, p_min / 3), p_cap
        fam = Family("isenthalp", ISO3_COLOR, lambda v: f"{v/1e3:g}", lambda v: f"h = {v/1e3:g} kJ/kg")
        for h in h_vals:
            def f(P, h=h):
                H = np.full_like(P, h)
                return AS.PropsSI("S", "P", P, "H", H), AS.PropsSI("T", "P", P, "H", H)
            X, Y = trace(f, pw_lo, pw_hi, box, wlog=True)
            cap_uv = np.array(box.to_uv(X[-1], Y[-1]), float) if len(X) else None   # the intended 3*p_crit end
            fam.lines.append(dict(value=h, pieces=_pieces(box, X, Y), cap_uv=cap_uv))
        fams.append(fam)

    else:  # PH
        h_lo, h_hi = st["H_range"]; p_lo, p_hi = st["P_range"]
        T_crit, p_crit = AS.PropsSI("Tcrit"), AS.PropsSI("Pcrit")
        T_trip = AS._abstract_state.Ttriple()
        pw_lo, pw_hi = p_lo / 10 ** (m * np.log10(p_hi / p_lo)), p_hi * 10 ** (m * np.log10(p_hi / p_lo))

        # quality
        q_vals = nice_quality(st["n_quality_isolines"]) if nice_values else np.linspace(0, 1, st["n_quality_isolines"])
        fam = Family("quality", QUALITY_COLOR, lambda v: f"{v:.2f}", lambda v: f"x = {v:.2f}")
        h_c = extract_critical_point(cfg, AS)[0, 0]
        p_trip = AS.PropsSI("P", "T", T_trip * 1.0001, "Q", 0)
        for q in q_vals:
            X, Y = trace(lambda P: (AS.PropsSI("H", "P", P, "Q", np.full_like(P, q)), P),
                         max(pw_lo, p_trip), p_crit * (1 - 1e-6), box, wlog=True)
            X, Y = np.append(X, h_c), np.append(Y, p_crit)
            fam.lines.append(dict(value=q, pieces=_pieces(box, X, Y)))
        fams.append(fam)

        # isentropes (iso2 colour in thermoplot.py)
        s_min, s_max = range_over_box(AS, "S", box, "H", "P")
        s_vals = nice_linear(s_min, s_max, st["n_isentropes"]) if nice_values else np.linspace(s_min, s_max, st["n_isentropes"])
        dec = next((d for d in range(5) if np.allclose(np.round(s_vals / 1e3, d), s_vals / 1e3, atol=1e-9)), 2)
        fam = Family("isentrope", ISO2_COLOR, lambda v: f"{v/1e3:.{dec}f}", lambda v: f"s = {v/1e3:.{dec}f} kJ/kg/K")
        for s in s_vals:
            X, Y = trace(lambda P, s=s: (AS.PropsSI("H", "P", P, "S", np.full_like(P, s)), P),
                         pw_lo, pw_hi, box, wlog=True)
            fam.lines.append(dict(value=s, pieces=_pieces(box, X, Y)))
        fams.append(fam)

        # isotherms: vapour branch + two-phase bridge + liquid branch
        T_min, T_max = range_over_box(AS, "T", box, "H", "P")
        n_T = st["n_isotherms"]
        T_vals = nice_linear(T_min, T_max, n_T) if nice_values else np.linspace(T_trip * 1.05, T_crit * 1.5, n_T)
        fam = Family("isotherm", ISO3_COLOR, lambda v: f"{v:g}", lambda v: f"T = {v:g} K")
        for T in T_vals:
            f = lambda P, T=T: (AS.PropsSI("H", "P", P, "T", np.full_like(P, T)), P)
            p_sat = AS.PropsSI("P", "T", T, "Q", 0) if T < T_crit else np.nan
            if np.isfinite(p_sat):
                h_l, h_v = AS.PropsSI("H", "T", T, "Q", 0), AS.PropsSI("H", "T", T, "Q", 1)
                X1, Y1 = trace(f, pw_lo, p_sat * (1 - 1e-7), box, wlog=True)
                X2, Y2 = trace(f, p_sat * (1 + 1e-7), pw_hi, box, wlog=True)
                X = np.concatenate([X1, [h_v, h_l], X2]); Y = np.concatenate([Y1, [p_sat, p_sat], Y2])
            else:
                X, Y = trace(f, pw_lo, pw_hi, box, wlog=True)
            fam.lines.append(dict(value=T, pieces=_pieces(box, X, Y)))
        fams.append(fam)

    for fam in fams:
        fam.lines = [ln for ln in fam.lines if ln["pieces"]]
    return fams


def report_terminations(fams, label):
    """Print every piece end that lies inside the box (i.e. not on the frame), except the intended ones: quality lines
    ending in the critical point and isenthalps ending on the highest isobar."""
    print(f"  [{label}] unintended piece ends inside the frame:")
    any_ = False
    for fam in fams:
        for ln in fam.lines:
            cap = ln.get("cap_uv")
            for pc in ln["pieces"]:
                for end in (pc[0], pc[-1]):
                    d = min(end[0], 1 - end[0], end[1], 1 - end[1])
                    at_cap = cap is not None and np.all(np.isfinite(cap)) and np.hypot(*(end - cap)) < 1e-6
                    if d > 0.01 and fam.name != "quality" and not at_cap:
                        any_ = True
                        print(f"      {fam.name:<10} {ln['value']:<10.4g} ends at u={end[0]:.2f}, v={end[1]:.2f}")
    if not any_:
        print("      none")





###########################################
# Figure scaffolding
###########################################
def new_axes(cfg, AS, box):
    """Figure as in thermoplot: same size, axes filling it through tight_layout. The layout is fixed here, BEFORE the
    labels are placed, since their angles and lane insets are computed in pixels of the final axes."""
    import matplotlib.pyplot as plt
    st = cfg.thermoplot_settings
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    if box.ylog:
        ax.set_yscale('log')
    ax.set_xlim(box.x0, box.x1); ax.set_ylim(box.y0, box.y1)
    crit = extract_critical_point(cfg, AS)
    ax.plot(crit[:, 0], crit[:, 1], marker='o', mfc='yellow', ms=5, mec='black', zorder=9)
    dome = construct_saturation_dome(cfg, AS)
    ax.plot(dome[:, 0], dome[:, 1], color='black', lw=1.0, zorder=3)
    ci = construct_critical_isoline(cfg, AS, n_pts=400)
    ax.plot(ci[:, 0], ci[:, 1], color='black', lw=1.0, ls=':', zorder=2)
    if st["diagram_type"] == "TS":
        ax.set_xlabel(r"$s$ [J/kg/K]"); ax.set_ylabel(r"$T$ [K]")
    else:
        ax.set_xlabel(r"$h$ [kJ/kg]"); ax.set_ylabel(r"$p$ [Pa]")
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{x/1e3:.0f}"))
    fig.tight_layout()
    return fig, ax


def draw_lines(ax, box, fams):
    for fam in fams:
        for ln in fam.lines:
            for pc in ln["pieces"]:
                x, y = box.from_uv(pc[:, 0], pc[:, 1])
                ax.plot(x, y, color=fam.color, lw=0.6, zorder=2)


def ax_px(ax):
    bb = ax.get_window_extent()
    return bb.width, bb.height


def rotation_deg(ax, du, dv):
    """Right-reading text angle for a tangent (du, dv) in axes units, measured on screen."""
    w, h = ax_px(ax)
    ang = np.degrees(np.arctan2(dv * h, du * w))
    return ((ang + 90) % 180) - 90


def label_text(fam, i):
    return fam.fmt_named(fam.lines[i]["value"]) if i == len(fam.lines) // 2 else fam.fmt_short(fam.lines[i]["value"])


def thin_overlaps(fig, ax, placed):
    """Greedy collision removal. `placed` = list of (priority, Text). Lower priority value wins."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    axbb = ax.get_window_extent(r)
    kept, removed = [], 0
    for _, t in sorted(placed, key=lambda pt: pt[0]):
        patch = t.get_bbox_patch()
        bb = patch.get_window_extent(r) if patch is not None else t.get_window_extent(r)
        out = not (axbb.x0 - 1 <= bb.x0 and bb.x1 <= axbb.x1 + 1 and axbb.y0 - 1 <= bb.y0 and bb.y1 <= axbb.y1 + 1)
        if out or any(bb.overlaps(k) for k in kept):
            t.remove(); removed += 1
            continue
        kept.append(bb)
    return removed





###########################################
# Label placement: lanes (option D)
###########################################
def _rail_hits(piece, orient, c, ax, min_angle=25.0):
    """Crossings of a piece with the rail v=c (orient 'h') or u=c (orient 'v'). Returns list of (point, tangent)."""
    a = piece[:, 1] if orient == 'h' else piece[:, 0]
    s = a - c
    w, h = ax_px(ax)
    hits = []
    for k in np.nonzero(s[:-1] * s[1:] <= 0)[0]:
        if s[k] == s[k + 1]:
            continue
        t = s[k] / (s[k] - s[k + 1])
        d = piece[k + 1] - piece[k]
        p = piece[k] + t * d
        along, across = (abs(d[0]) * w, abs(d[1]) * h) if orient == 'h' else (abs(d[1]) * h, abs(d[0]) * w)
        if np.degrees(np.arctan2(across, along)) < min_angle:     # line runs (nearly) along the rail: no clear crossing
            continue
        hits.append((p, d))
    return hits


SIDES = ('top', 'right', 'bottom', 'left')
INWARD = dict(top=(0, -1), bottom=(0, 1), left=(1, 0), right=(-1, 0))


def _side_rail(side, du, dv, eu=0.0, ev=0.0):
    """Lane edge of a side as (orient, position, extent-along) for an inset of du (horizontal) / dv (vertical).
    The edge runs over the full frame minus a small end-inset (eu, ev), not only between the other lanes, so lines
    close to the frame are not missed."""
    return dict(bottom=('h', dv, (eu, 1 - eu)), top=('h', 1 - dv, (eu, 1 - eu)),
                left=('v', du, (ev, 1 - ev)), right=('v', 1 - du, (ev, 1 - ev)))[side]


def _side_hits(piece, side, du, dv, ax, eu=0.01, ev=0.01):
    o, c, (a, b) = _side_rail(side, du, dv, eu, ev)
    hits = [hh for hh in _rail_hits(piece, o, c, ax, min_angle=12)
            if a - 1e-9 <= (hh[0][0] if o == 'h' else hh[0][1]) <= b + 1e-9]
    if not hits:
        return None
    # several crossings of one piece with this edge: take the one nearest to an end of the piece (= nearest the frame)
    return min(hits, key=lambda hh: min(np.hypot(*(hh[0] - piece[0])), np.hypot(*(hh[0] - piece[-1]))))


def _spaced_count(pos_px, gap_px):
    n, last = 0, -np.inf
    for p in np.sort(pos_px):
        if p - last >= gap_px:
            n, last = n + 1, p
    return n


def put_label_inward(ax, p, d, side, text, color):
    """Label whose START sits on the lane and which extends into the plot along the isoline. Labels on one side are
    therefore flush against a common straight line, and never stick out of the frame."""
    rot = rotation_deg(ax, *d)
    read = np.array([np.cos(np.radians(rot)), np.sin(np.radians(rot))])
    ha = 'left' if read @ np.array(INWARD[side]) > 0 else 'right'
    return ax.text(p[0], p[1], text, transform=ax.transAxes, color=color, fontsize=FONT, rotation=rot,
                   rotation_mode='anchor', ha=ha, va='center',
                   bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=0.2), zorder=6, clip_on=False)


def place_labels_on_lanes(fig, ax, fams, debug=False, d0_px=9, lane_px=60, gap_px=16, min_len=0.08):
    """Labels on lanes: edges of a rectangle inset from the frame. Each family ranks the four sides by how many
    well-spaced labels fit on that side (minus a penalty if an earlier family already uses it), and every visible
    piece is labelled where it crosses the best-ranked side it reaches. Labels of one family therefore line up along
    one straight edge, with a perpendicular edge for lines that exit the other way (the L-shape). A side already used
    by an earlier family gets a deeper lane (lane_px further in) so the families do not overlap. A piece that leaves
    and re-enters the plot is simply a second piece and gets its own label."""
    w, h = ax_px(ax)
    claims = dict.fromkeys(SIDES, 0)
    placed = []
    for fi, fam in enumerate(fams):
        pieces = [(i, pc) for i, ln in enumerate(fam.lines) for pc in ln["pieces"] if arclen(pc)[-1] > min_len]
        if not pieces:
            continue
        inset = {s: (d0_px + lane_px * claims[s]) for s in SIDES}                 # px, per side
        hits = {s: [(i, pc, _side_hits(pc, s, inset[s] / w, inset[s] / h, ax)) for i, pc in pieces] for s in SIDES}
        quality = {}
        for s in SIDES:
            pos = [(hh[0][0] * w if s in ('top', 'bottom') else hh[0][1] * h) for _, _, hh in hits[s] if hh]
            quality[s] = _spaced_count(pos, gap_px) - 1.5 * claims[s]
        prio = sorted(SIDES, key=lambda s: -quality[s])
        used = set()
        for k, (i, pc) in enumerate(pieces):
            side = next((s for s in prio if hits[s][k][2] is not None), None)
            if side is None:
                continue
            p, d = hits[side][k][2]
            used.add(side)
            placed.append(((0 if i == len(fam.lines) // 2 else 1 + prio.index(side), fi, i),
                           put_label_inward(ax, p, d, side, label_text(fam, i), fam.color)))
        if debug:
            for s in used:
                o, c, (a, b) = _side_rail(s, inset[s] / w, inset[s] / h, 0.01, 0.01)
                xy = ([a, b], [c, c]) if o == 'h' else ([c, c], [a, b])
                ax.plot(*xy, transform=ax.transAxes, color=fam.color, lw=1.0, ls='--', alpha=0.8, zorder=1)
        for s in used:
            claims[s] += 1
    return thin_overlaps(fig, ax, placed)





###########################################
# Driver
###########################################
def run(cfg_path: Path, args):
    import matplotlib.pyplot as plt

    tag = cfg_path.stem
    print(f"== {tag}")

    cfg = Config(config_file=str(cfg_path)); cfg.get_thermoplot_settings()
    st = cfg.thermoplot_settings
    AS = CoolPropAbstractState("REFPROP", st["fluid_name"])
    if st["diagram_type"] == "TS":
        box = Box(st["S_range"], st["T_range"], ylog=False)
    else:
        box = Box(st["H_range"], st["P_range"], ylog=True)

    t0 = time.time()
    fams = build_robust_families(cfg, AS, box, nice_values=not args.old_values)
    print(f"  robust isolines  {time.time() - t0:5.1f} s  "
          f"({sum(len(ln['pieces']) for f in fams for ln in f.lines)} pieces in {sum(len(f.lines) for f in fams)} lines)")
    n_key = dict(quality="n_quality_isolines", isobar="n_isobars", isenthalp="n_isenthalps",
                 isotherm="n_isotherms", isentrope="n_isentropes")
    print("  lines per family (config value in brackets): "
          + ", ".join(f"{f.name} {len(f.lines)} ({st[n_key[f.name]]})" for f in fams))
    report_terminations(fams, "robust")

    fig, ax = new_axes(cfg, AS, box)
    draw_lines(ax, box, fams)
    removed = place_labels_on_lanes(fig, ax, fams, debug=args.debug)
    fig.savefig(OUT_DIR / f"{tag}.png", dpi=DPI)
    print(f"  figure           written ({removed} labels dropped for overlap)")

    if not args.show:
        plt.close('all')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("configs", nargs="*", help="config .ini files (default: the four in examples/config)")
    ap.add_argument("--show", action="store_true", help="open the figures after writing them")
    ap.add_argument("--debug", action="store_true", help="draw the lanes used for label placement")
    ap.add_argument("--old-values", action="store_true", help="use the current iso-values instead of round ones")
    args = ap.parse_args()

    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cfgs = [Path(c).resolve() for c in args.configs] or [ROOT / "examples" / "config" / f"{c}.ini" for c in EXAMPLE_CONFIGS]
    for c in cfgs:
        run(c, args)
    print(f"\nImages in {OUT_DIR}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
