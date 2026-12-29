"""
coho/tidal/harmonic.py
======================
Harmonic analysis of water level (or any scalar) for many series at once:
ordinary least squares with nodal corrections and astronomical arguments
from UTide (Codiga 2011; the corrections are evaluated at every time), so
amplitudes and Greenwich phase lags (degrees, UTC) follow the convention of
UTide / T_TIDE and of the NOAA CO-OPS published harmonic constants
(phase_GMT).

    y(t) = mean + sum_c F_c(t) A_c cos(2 pi (V_c(t) + U_c(t)) - g_c)

HarmonicFit accumulates the normal equations file by file, so a year of
hourly output of a whole mesh never has to be in memory: every series gets
its own fit over its own valid times (gaps, dry times), solved at the end.
"""

import numpy as np

# The usual set for a year of data (all pairs resolved by 1 year).
DEFAULT_CONSTITUENTS = ["M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1",
                        "2N2", "NU2", "MU2", "L2", "M4", "MS4", "MN4", "M6"]


def _ut():
    try:
        from utide import harmonics
        from utide._ut_constants import ut_constants
    except ImportError as exc:                                  # pragma: no cover
        raise SystemExit(f"ERROR: tidal analysis needs utide (pip install utide): {exc}")
    return harmonics, ut_constants


def datenum(times) -> np.ndarray:
    """Days since 0000-12-31 (1 = 0001-01-01, Python's Gregorian ordinal),
    the time base of the Python UTide FUV (not MATLAB's datenum, which is
    366 days larger), of numpy datetime64 / pandas times (UTC)."""
    t = np.asarray(times, dtype="datetime64[ns]")
    return (t - np.datetime64("1970-01-01")) / np.timedelta64(1, "D") + 719163.0


def frequencies(names) -> np.ndarray:
    """Cycles per hour."""
    _, c = _ut()
    allnames = [str(n).strip() for n in c.const.name]
    out = []
    for n in names:
        if n not in allnames:
            raise SystemExit(f"ERROR: tidal constituent '{n}' unknown to UTide")
        out.append(float(c.const.freq[allnames.index(n)]))
    return np.array(out)


def aliased(f, dt_hours):
    """Frequencies (cycles per hour) as seen in samples dt_hours apart,
    folded to 0 .. Nyquist (1 / (2 dt))."""
    f = np.asarray(f, dtype=float)
    if not dt_hours:
        return f
    fs = 1.0 / float(dt_hours)
    a = np.mod(f, fs)
    return np.where(a > fs / 2.0, fs - a, a)


def resolvable(names, duration_hours: float, rayleigh: float = 1.0, dt_hours=None) -> tuple:
    """(kept, dropped): constituents separated from every other kept one by
    at least rayleigh / duration (Rayleigh criterion); for a close pair the
    one listed first is kept. With dt_hours (sampling interval) the
    frequencies are the aliases those samples see, and a constituent is also
    dropped when its alias is within rayleigh / duration of zero (it looks
    like the mean) or of the Nyquist frequency (its sine part vanishes at
    every sample: S2 in 6-hourly output)."""
    f = aliased(frequencies(names), dt_hours)
    tol = rayleigh / float(duration_hours)
    nyq = 0.5 / float(dt_hours) if dt_hours else None
    kept, fk, dropped = [], [], []
    for i, n in enumerate(names):
        if dt_hours and (f[i] < tol or nyq - f[i] < tol):
            dropped.append(n)
        elif any(abs(f[i] - g) < tol for g in fk):
            dropped.append(n)
        else:
            kept.append(n)
            fk.append(f[i])
    return kept, dropped


class HarmonicFit:
    """Least-squares tidal fit of n series sampled at the same times."""

    def __init__(self, names, lat: float, nseries: int):
        harmonics, c = _ut()
        self._fuv = harmonics.FUV
        allnames = [str(n).strip() for n in c.const.name]
        self.names = list(names)
        self.lind = np.array([allnames.index(n) for n in self.names])
        self.lat = float(lat)
        self.n = int(nseries)
        self.p = 1 + 2 * len(self.names)
        self.GtG = np.zeros((self.p, self.p))
        self.GtY = np.zeros((self.p, self.n))
        self.count = np.zeros(self.n, dtype=np.int64)
        self.total = 0
        self.bad = {}               # series -> rows to remove from GtG (partly invalid files)
        self.file_GtG = []          # G'G of every file added
        self.file_off = []          # per file: series with no valid time in it
        self.tmin = self.tmax = None

    def design(self, dn) -> np.ndarray:
        dn = np.atleast_1d(np.asarray(dn, dtype=float))
        F, U, V = self._fuv(dn, float(dn.mean()), self.lind, self.lat, [0, 0, 0, 0])
        th = 2.0 * np.pi * (V + U)
        G = np.empty((dn.size, self.p))
        G[:, 0] = 1.0
        G[:, 1::2] = F * np.cos(th)
        G[:, 2::2] = F * np.sin(th)
        return G

    def add(self, times, Y, valid=None):
        """times (nt,), Y (nt, n); valid (nt, n) bool, default finite."""
        Y = np.asarray(Y, dtype=float).reshape(len(times), -1)
        if valid is None:
            valid = np.isfinite(Y)
        else:
            valid = valid & np.isfinite(Y)
        dn = datenum(times)
        G = self.design(dn)
        GtG = G.T @ G
        self.GtG += GtG
        self.GtY += G.T @ np.where(valid, Y, 0.0)
        nvalid = valid.sum(axis=0)
        self.count += nvalid
        self.total += len(dn)
        lo, hi = dn.min(), dn.max()
        self.tmin = lo if self.tmin is None else min(self.tmin, lo)
        self.tmax = hi if self.tmax is None else max(self.tmax, hi)
        # Series with no valid time in this file (e.g. land that stays dry):
        # their correction is this file's whole G'G, combined at solve time.
        self.file_GtG.append(GtG)
        self.file_off.append(np.flatnonzero(nvalid == 0))
        # Series valid at some times only: their own correction now.
        partial = np.flatnonzero((nvalid > 0) & (nvalid < len(dn)))
        if partial.size:
            W = (~valid[:, partial]).astype(float)
            C = np.einsum("tp,tb,tq->bpq", G, W, G)
            for k, j in enumerate(partial):
                if j in self.bad:
                    self.bad[j] += C[k]
                else:
                    self.bad[j] = C[k].copy()

    def solve(self, min_fraction: float = 0.5, batch: int = 20000) -> dict:
        """mean (n,), amplitude and phase (degrees) (nc, n), fraction of
        valid times (n,); series below min_fraction are NaN (and cost
        nothing: series never valid, like land, are skipped)."""
        coef = np.full((self.p, self.n), np.nan)
        frac = self.count / max(self.total, 1)
        ok = (frac >= min_fraction) & (self.count > 0)
        own = np.zeros(self.n, dtype=bool)
        own[list(self.bad)] = True
        for off in self.file_off:
            own[off] = True
        full = ok & ~own
        if full.any():
            coef[:, full] = np.linalg.solve(self.GtG, self.GtY[:, full])
        sel = np.flatnonzero(ok & own)
        pos = np.full(self.n, -1, dtype=np.int64)
        for b0 in range(0, sel.size, batch):
            s = sel[b0:b0 + batch]
            pos[s] = np.arange(s.size)
            A = np.broadcast_to(self.GtG, (s.size, self.p, self.p)).copy()
            for GtG_f, off in zip(self.file_GtG, self.file_off):
                hit = off[pos[off] >= 0] if off.size else off
                if hit.size:
                    A[pos[hit]] -= GtG_f
            for j in s:
                C = self.bad.get(int(j))
                if C is not None:
                    A[pos[j]] -= C
            rhs = self.GtY[:, s].T[:, :, None]
            try:
                coef[:, s] = np.linalg.solve(A, rhs)[:, :, 0].T
            except np.linalg.LinAlgError:          # a singular one: one by one
                for k, j in enumerate(s):
                    try:
                        coef[:, j] = np.linalg.solve(A[k], rhs[k, :, 0])
                    except np.linalg.LinAlgError:
                        pass
            pos[s] = -1
        a, b = coef[1::2], coef[2::2]
        return {"names": self.names, "mean": coef[0], "amplitude": np.hypot(a, b),
                "phase": np.degrees(np.arctan2(b, a)) % 360.0, "fraction": frac,
                "start": self.tmin, "end": self.tmax}


def phase_difference(model, obs):
    """model - obs wrapped to (-180, 180] degrees."""
    return (np.asarray(model) - np.asarray(obs) + 180.0) % 360.0 - 180.0


def complex_difference(a_mod, g_mod, a_obs, g_obs):
    """|A_m e^{i g_m} - A_o e^{i g_o}| (same units as the amplitudes)."""
    gm, go = np.radians(g_mod), np.radians(g_obs)
    return np.hypot(a_mod * np.cos(gm) - a_obs * np.cos(go),
                    a_mod * np.sin(gm) - a_obs * np.sin(go))
