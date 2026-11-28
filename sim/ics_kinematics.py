"""
ics_kinematics.py
Inter-crystal scattering (ICS) ordering analysis for the TPPT 8x8 LYSO array.

Units: energies in MeV, lengths in mm.  Crystal front face is z = 0, crystals extend to z = depth.

Classes
-------
CrystalGeometry     pitch/indexing, (x,y,z) <-> crystal, ray tracing through the lattice
TruthExtractor      gammaPath rows (one event) -> TruthRecord (ordered interactions, true angle, clean flag)
KinematicsModel     Compton kinematics + Klein-Nishina (no data, no geometry)
AttenuationTable    LYSO mu_total / mu_photo vs energy  (PLACEHOLDER VALUES - replace with XCOM)
LikelihoodModel     analytic L(A->B), L(B->A) by Monte Carlo integration over interaction position
EmpiricalLikelihood data-driven P(lower-energy crystal hit first | features) from sim truth
Validator           accuracy and calibration of any predictor against truth
"""
from dataclasses import dataclass, field
import numpy as np
import pandas as pd

E0 = 0.511      # MeV, photon energy
_trapz = getattr(np, "trapezoid", None) or np.trapz
ME = 0.511      # MeV, electron rest mass energy


# ----------------------------------------------------------------------------------------------
class CrystalGeometry:
    """8x8 array, crystals centred at (i - 3.5)*pitch in x and y (matches your event 61 boundaries:
    crystal edges at 0.1/3.1, 3.3/6.3, ... with 0.2 mm teflon between)."""

    def __init__(self, n=8, pitch=3.2, size=3.0, depth=15.0, eps=0.01):
        self.n, self.pitch, self.size, self.depth, self.eps = n, pitch, size, depth, eps
        self.half = size / 2 + eps          # eps tolerance so boundary points still count as inside

    def center(self, i):
        return (i - (self.n - 1) / 2) * self.pitch

    def index(self, x, y, z=None):
        """Vectorised. Returns (ix, iy) integer arrays; -1 where the point is in teflon / outside."""
        x, y = np.asarray(x, float), np.asarray(y, float)
        ix = np.rint(x / self.pitch + (self.n - 1) / 2).astype(int)
        iy = np.rint(y / self.pitch + (self.n - 1) / 2).astype(int)
        ok = (ix >= 0) & (ix < self.n) & (iy >= 0) & (iy < self.n)
        ok &= (np.abs(x - self.center(ix)) <= self.half) & (np.abs(y - self.center(iy)) <= self.half)
        if z is not None:
            z = np.asarray(z, float)
            ok &= (z >= -self.eps) & (z <= self.depth + self.eps)
        return np.where(ok, ix, -1), np.where(ok, iy, -1)

    def flat_id(self, x, y, z=None):
        ix, iy = self.index(x, y, z)
        return np.where(ix >= 0, iy * self.n + ix, -1)     # NOTE: iScint mapping still unconfirmed

    def sample_in_crystal(self, ix, iy, n, rng):
        x = self.center(ix) + rng.uniform(-self.size / 2, self.size / 2, n)
        y = self.center(iy) + rng.uniform(-self.size / 2, self.size / 2, n)
        z = rng.uniform(0, self.depth, n)
        return np.stack([x, y, z], axis=1)

    def trace(self, p, d, s_end, ds=0.1):
        """March rays p + s*d for s in [0, s_end]. p:(N,3), d:(N,3) unit, s_end:(N,) or scalar.
        Returns flat crystal id per step (N,K) (-1 = not in LYSO) and a validity mask (N,K)."""
        s_end = np.broadcast_to(np.asarray(s_end, float), (len(p),))
        K = int(np.ceil(s_end.max() / ds)) + 1
        s = (np.arange(K) + 0.5) * ds
        pts = p[:, None, :] + s[None, :, None] * d[:, None, :]
        ids = self.flat_id(pts[..., 0], pts[..., 1], pts[..., 2])
        valid = s[None, :] <= s_end[:, None]
        return ids, valid


# ----------------------------------------------------------------------------------------------
class KinematicsModel:
    @staticmethod
    def edge(E=E0):
        """Compton edge: max energy deposit in a single scatter."""
        return 2 * E**2 / (ME + 2 * E)

    @staticmethod
    def cos_theta(E_dep, E_in=E0):
        """Scattering angle cosine implied by a deposit E_dep at the first site. nan if impossible."""
        E_sc = E_in - np.asarray(E_dep, float)
        with np.errstate(divide="ignore", invalid="ignore"):
            c = 1 - ME * (1 / E_sc - 1 / E_in)
        return np.where((np.abs(c) <= 1) & (E_sc > 0), c, np.nan)

    @staticmethod
    def kn_dsigma_dOmega(cos_t, E_in=E0):
        """Klein-Nishina per electron, in units of r_e^2."""
        Es = E_in / (1 + (E_in / ME) * (1 - cos_t))
        r = Es / E_in
        return 0.5 * r**2 * (r + 1 / r - (1 - cos_t**2))

    @classmethod
    def kn_dsigma_dE(cls, E_dep, E_in=E0):
        """Density in deposited energy: dsigma/dE' = 2 pi (m/E'^2) dsigma/dOmega."""
        c = cls.cos_theta(E_dep, E_in)
        Es = E_in - np.asarray(E_dep, float)
        with np.errstate(invalid="ignore", divide="ignore"):
            out = 2 * np.pi * ME / Es**2 * cls.kn_dsigma_dOmega(c, E_in)
        return np.nan_to_num(out)

    @classmethod
    def kn_pdf_dep(cls, E_dep, E_in=E0):
        """Normalised pdf of the deposit (integrates to 1 over [0, edge])."""
        grid = np.linspace(0, cls.edge(E_in), 2000)
        norm = _trapz(cls.kn_dsigma_dE(grid, E_in), grid)
        return cls.kn_dsigma_dE(E_dep, E_in) / norm


# ----------------------------------------------------------------------------------------------
class AttenuationTable:
    """LYSO attenuation, cm^-1.  !!! ROUGH PLACEHOLDER NUMBERS (rho = 7.1 g/cm3) - REPLACE WITH NIST XCOM !!!
    Only the ratios/shape matter much for the A->B vs B->A ratio, but fill in real values before trusting it."""
    E = np.array([0.08, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60])
    MU_TOT = np.array([35.79, 20.10, 7.178, 3.635, 1.612, 1.037, 0.7917, 0.6605])   # cm^-1
    MU_PHOTO_FRAC = np.array([0.977, 0.960, 0.894, 0.804, 0.608, 0.449, 0.338, 0.263])
    # values from xcom

    def mu_tot(self, E):    # mm^-1
        return np.exp(np.interp(np.log(E), np.log(self.E), np.log(self.MU_TOT))) / 10

    def mu_photo(self, E):  # mm^-1
        f = np.interp(np.log(E), np.log(self.E), self.MU_PHOTO_FRAC)
        return self.mu_tot(E) * f

    def mu_compton(self, E):  # mm^-1 (Rayleigh ignored)
        return self.mu_tot(E) - self.mu_photo(E)


# ----------------------------------------------------------------------------------------------
@dataclass
class Interaction:
    crystal: tuple            # (ix, iy) or None
    pos: tuple
    process: str
    edep: float               # inferred from primary photon energy drop (electron tracks not in file)


@dataclass
class TruthRecord:
    event_id: int
    interactions: list = field(default_factory=list)
    clean: bool = False                 # exactly: compt in X, phot in Y, X != Y
    n_secondary_gammas: int = 0
    E_first: float = np.nan
    E_second: float = np.nan
    first: tuple = None
    second: tuple = None
    cos_theta_true: float = np.nan      # from photon directions
    cos_theta_energy: float = np.nan    # from E_first via Compton formula (should agree if clean)
    z_first: float = np.nan
    z_second: float = np.nan


class TruthExtractor:
    """Follows trackId 1 in the gammaPath rows. Interaction point = post-step position.
    Deposit at a compt step = drop in primary kinetic energy (electron deposits assumed local, range << 3 mm).
    Deposit at a phot step = primary kinetic energy before the step."""

    INTERACT = {"compt", "phot", "Rayl", "conv"}

    def __init__(self, geom: CrystalGeometry):
        self.geom = geom

    def extract(self, ev: pd.DataFrame) -> TruthRecord:
        rec = TruthRecord(event_id=int(ev["eventId"].iloc[0]))
        prim = ev[ev["trackId"] == 1].sort_values("step").reset_index(drop=True)
        rec.n_secondary_gammas = int((ev["trackId"] != 1).groupby(ev["trackId"]).first().sum())
        E_pre = prim["Ekin_MeV"].shift(1).fillna(E0).to_numpy()
        post = prim[["postX_mm", "postY_mm", "postZ_mm"]].to_numpy()
        pre = prim[["preX_mm", "preY_mm", "preZ_mm"]].to_numpy()
        step_dir = post - pre
        length = np.linalg.norm(step_dir, axis=1)

        interaction_rows = []
        for i, row in prim.iterrows():
            if row["process"] not in self.INTERACT:
                continue
            ix, iy = self.geom.index(post[i, 0], post[i, 1], post[i, 2])
            cr = (int(ix), int(iy)) if ix >= 0 and row["volume"] == "Scint" else None
            dep = E_pre[i] - row["Ekin_MeV"] if row["process"] == "compt" else (
                E_pre[i] if row["process"] == "phot" else 0.0)
            rec.interactions.append(Interaction(cr, tuple(post[i]), row["process"], float(dep)))
            interaction_rows.append(i)

        ints = rec.interactions
        if len(ints) == 2 and ints[0].process == "compt" and ints[1].process == "phot" \
                and ints[0].crystal is not None and ints[1].crystal is not None \
                and ints[0].crystal != ints[1].crystal:
            rec.clean = True
            rec.first, rec.second = ints[0].crystal, ints[1].crystal
            rec.E_first, rec.E_second = ints[0].edep, ints[1].edep
            rec.z_first, rec.z_second = ints[0].pos[2], ints[1].pos[2]
            i0 = interaction_rows[0]
            d_in = step_dir[i0] / length[i0]
            nxt = next((j for j in range(i0 + 1, len(prim)) if length[j] > 1e-9), None)
            if nxt is not None:
                d_out = step_dir[nxt] / length[nxt]
                rec.cos_theta_true = float(np.dot(d_in, d_out))
            rec.cos_theta_energy = float(KinematicsModel.cos_theta(rec.E_first))
        return rec

    def extract_many(self, kept: pd.DataFrame, event_ids) -> pd.DataFrame:
        """One row per event; flat table for histogramming / empirical likelihood."""
        rows = []
        for eid, ev in kept[kept["eventId"].isin(set(event_ids))].groupby("eventId"):
            r = self.extract(ev)
            rows.append(dict(
                eventId=r.event_id, clean=r.clean, n_int=len(r.interactions), n_sec=r.n_secondary_gammas,
                E_first=r.E_first, E_second=r.E_second,
                ax=r.first[0] if r.first else -1, ay=r.first[1] if r.first else -1,
                bx=r.second[0] if r.second else -1, by=r.second[1] if r.second else -1,
                z_first=r.z_first, z_second=r.z_second,
                cos_true=r.cos_theta_true, cos_energy=r.cos_theta_energy))
        return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------
class LikelihoodModel:
    """
    L(first=A, second=B | E_A, E_B) per unit incident flux  =
        INT_{r in A} d^3r   mu_C(E_in) * exp(-mu_tot(E_in) * L_lyso(entry -> r))      # first interaction is a Compton at r
        * pdf_KN(E_dep = E_A)                                                          # energy deposit <-> angle
        * < P_abs_in_B >_phi                                                           # scattered photon absorbed in B
    with P_abs_in_B = sum_{steps in B} exp(-mu_tot(E') * L_lyso_before) * mu_photo(E') * ds
    and the average over the azimuth phi (uniform) and r by Monte Carlo.
    Attenuation in teflon is neglected. Incident direction is a parameter (default normal).
    """

    def __init__(self, geom: CrystalGeometry, atten: AttenuationTable = None, n_samples=4000,
                 incident_dir=(0, 0, 1), ds=0.1, seed=0):
        self.g, self.mu = geom, atten or AttenuationTable()
        self.N, self.ds = n_samples, ds
        self.u = np.asarray(incident_dir, float) / np.linalg.norm(incident_dir)
        self.rng = np.random.default_rng(seed)

    @staticmethod
    def _rotate(u, cos_t, phi):
        """Direction at polar angle theta from u (single vector), azimuth phi (array)."""
        sin_t = np.sqrt(max(0.0, 1 - cos_t**2))
        a = np.array([1.0, 0, 0]) if abs(u[0]) < 0.9 else np.array([0, 1.0, 0])
        e1 = np.cross(u, a); e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        return (cos_t * u[None, :] + sin_t * (np.cos(phi)[:, None] * e1[None, :] + np.sin(phi)[:, None] * e2[None, :]))

    def likelihood(self, E_first, E_second, A, B):
        """A, B = (ix, iy) of the hypothesised first / second crystal."""
        E_in = E_first + E_second
        c = float(KinematicsModel.cos_theta(E_first, E_in))
        if np.isnan(c):
            return 0.0
        N = self.N
        r = self.g.sample_in_crystal(A[0], A[1], N, self.rng)
        # attenuation of incoming beam: trace backwards from r to the front plane z=0
        s_back = np.clip(r[:, 2] / self.u[2], 0, None)
        ids_b, val_b = self.g.trace(r, -np.tile(self.u, (N, 1)), s_back, self.ds)
        L_in = ((ids_b >= 0) & val_b).sum(1) * self.ds
        w = self.mu.mu_compton(E_in) * np.exp(-self.mu.mu_tot(E_in) * L_in)
        # scattered photon
        phi = self.rng.uniform(0, 2 * np.pi, N)
        d = self._rotate(self.u, c, phi)
        ids, val = self.g.trace(r, d, 60.0, self.ds)
        inlyso = (ids >= 0) & val
        L_before = (np.cumsum(inlyso, 1) - inlyso) * self.ds
        inB = (ids == B[1] * self.g.n + B[0]) & val
        Es = E_second
        p_abs = (inB * np.exp(-self.mu.mu_tot(Es) * L_before) * self.mu.mu_photo(Es) * self.ds).sum(1)
        vol = self.g.size**2 * self.g.depth
        return float(vol * np.mean(w * p_abs) * KinematicsModel.kn_pdf_dep(E_first, E_in))

    def p_first(self, E_a, E_b, A, B, prior_A=0.5):
        """P(A hit first | energies, positions)."""
        LA = self.likelihood(E_a, E_b, A, B) * prior_A
        LB = self.likelihood(E_b, E_a, B, A) * (1 - prior_A)
        return LA / (LA + LB) if (LA + LB) > 0 else 0.5


# ----------------------------------------------------------------------------------------------
class EmpiricalLikelihood:
    """P(lower-energy crystal was first | E_lo bin, offset of hi crystal relative to lo), from sim truth.
    Uses the flat table from TruthExtractor.extract_many, clean events only."""

    def __init__(self, e_edges=None, fold=True, min_counts=20):
        self.e_edges = e_edges if e_edges is not None else np.linspace(0.0, 0.34, 18)
        self.fold, self.min_counts = fold, min_counts
        self.table = {}

    def _features(self, df):
        lo_is_first = df["E_first"] <= df["E_second"]
        E_lo = np.where(lo_is_first, df["E_first"], df["E_second"])
        lx = np.where(lo_is_first, df["ax"], df["bx"]); ly = np.where(lo_is_first, df["ay"], df["by"])
        hx = np.where(lo_is_first, df["bx"], df["ax"]); hy = np.where(lo_is_first, df["by"], df["ay"])
        dx, dy = hx - lx, hy - ly
        if self.fold:
            dx, dy = np.abs(dx), np.abs(dy)
        eb = np.digitize(E_lo, self.e_edges)
        return lo_is_first.to_numpy(), pd.DataFrame({"eb": eb, "dx": dx, "dy": dy})

    def fit(self, truth: pd.DataFrame):
        t = truth[truth["clean"]]
        y, f = self._features(t)
        f["y"] = y
        g = f.groupby(["eb", "dx", "dy"])["y"].agg(["sum", "count"])
        self.table = {k: (v["sum"], v["count"]) for k, v in g.iterrows()}
        g2 = f.groupby(["eb"])["y"].agg(["sum", "count"])       # fallback: energy only
        self.fallback = {k: (v["sum"], v["count"]) for k, v in g2.iterrows()}
        return self

    def p_lo_first(self, E_lo, dx, dy):
        if self.fold:
            dx, dy = abs(dx), abs(dy)
        eb = int(np.digitize(E_lo, self.e_edges))
        s, n = self.table.get((eb, dx, dy), (0, 0))
        if n < self.min_counts:
            s, n = self.fallback.get(eb, (0, 0))
        return (s + 1) / (n + 2)          # Laplace smoothing


# ----------------------------------------------------------------------------------------------
class Validator:
    @staticmethod
    def accuracy(p_pred, truth_bool, bins=None, by=None):
        """p_pred: predicted P(hypothesis true); truth_bool: whether it was true. Optional breakdown by an array."""
        p, t = np.asarray(p_pred), np.asarray(truth_bool, bool)
        acc = ((p > 0.5) == t).mean()
        if by is None:
            return acc
        cat = np.digitize(by, bins)
        return {k: ((p[cat == k] > 0.5) == t[cat == k]).mean() for k in np.unique(cat)}

    @staticmethod
    def calibration(p_pred, truth_bool, nbins=10):
        p, t = np.asarray(p_pred), np.asarray(truth_bool, bool)
        edges = np.linspace(0, 1, nbins + 1)
        idx = np.clip(np.digitize(p, edges) - 1, 0, nbins - 1)
        return pd.DataFrame({"p_mean": [p[idx == k].mean() if (idx == k).any() else np.nan for k in range(nbins)],
                             "frac_true": [t[idx == k].mean() if (idx == k).any() else np.nan for k in range(nbins)],
                             "n": [(idx == k).sum() for k in range(nbins)]})