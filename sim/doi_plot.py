"""Single plot: where along the crystal (z) do the 200 keV hit and the 300 keV hit occur?
At each depth, the share of hits that are the 200 keV one vs the 300 keV one (sums to 100%).
Run from sim/:  py doi_plot.py   (writes, for each of edge/diag/far, a share plot and a counts plot); pass class names to restrict"""
import sys, struct, numpy as np, pandas as pd, matplotlib.pyplot as plt
from ics_kinematics import CrystalGeometry, TruthExtractor
import doi_analysis as da

BOUT, GAMMAPATH = "temp/bout.bin", "C:/Users/eiric/Downloads/gammaPathfiltered.txt"
E_LO, E_HI, TOL = 0.200, 0.300, 0.020          # MeV
CLASSES = sys.argv[1:] or ["edge", "diag", "far"]   # edge | diag | far  (far = not touching)

from pathlib import Path

BOUT = Path(__file__).resolve().parent / "temp" / "bout.bin"

rows, i_scint = [], None
with open(BOUT, "rb") as f:
    while (m := f.read(1)):
        if m == b"\xee": i_scint = struct.unpack("<i", f.read(4))[0]
        elif m == b"\xff":
            ev, t, e = struct.unpack("<qdd", f.read(24)); rows.append((ev, e))
        else: raise ValueError(m)
g = pd.DataFrame(rows, columns=["eventId", "E"]).groupby("eventId")["E"]
s = pd.DataFrame({"n": g.size(), "sum": g.sum(), "lo": g.min()})
ids = s[(s.n == 2) & (s["sum"] >= .45) & (s.lo > .1) & (s.lo < .34)].index.values
kept = pd.concat(c[c.eventId.isin(set(ids))] for c in pd.read_csv(GAMMAPATH, sep=" ", chunksize=1_000_000))
truth = TruthExtractor(CrystalGeometry()).extract_many(kept, np.intersect1d(ids, kept.eventId.unique()))
df = da.prepare(truth)
edges = np.linspace(0, 15, 11); mid = 0.5 * (edges[1:] + edges[:-1])
for CLS in CLASSES:
    sel = da.select(df, E_LO, E_HI, tol=TOL, offclass=CLS)
    n_lo = np.histogram(sel.z_lo, edges)[0]; n_hi = np.histogram(sel.z_hi, edges)[0]
    # (1) share of hits at each depth
    f_lo = n_lo / (n_lo + n_hi); err = np.sqrt(f_lo * (1 - f_lo) / (n_lo + n_hi))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.errorbar(mid, 100 * f_lo, 100 * err, fmt="o-", label="200 keV hit")
    ax.errorbar(mid, 100 * (1 - f_lo), 100 * err, fmt="s-", label="300 keV hit")
    ax.axhline(50, c="gray", ls=":"); ax.set(ylim=(0, 100), xlabel="depth z (mm), 0 = entry face", ylabel="share of hits at this depth (%)",
        title=f"Which hit is where? {CLS} pairs, n={len(sel)}"); ax.legend()
    plt.tight_layout(); plt.savefig(f"doi_200_300_depth_{CLS}.png", dpi=150); plt.close()
    # (2) raw counts per depth bin + sequencing counts (truth order)
    n200_first = int(sel.lo_first.sum()); n300_first = len(sel) - n200_first
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.errorbar(mid, n_lo, np.sqrt(n_lo), fmt="o-", label="200 keV hit")
    ax.errorbar(mid, n_hi, np.sqrt(n_hi), fmt="s-", label="300 keV hit")
    ax.set(xlabel="depth z (mm), 0 = entry face", ylabel="hits per 1.5 mm bin", title=f"Counts: {CLS} pairs, {len(sel)} events"); ax.legend(loc="upper center")
    ax.text(0.97, 0.97, f"order (truth):\n200 first (A->B): {n200_first} ({n200_first/len(sel):.0%})\n300 first (B->A): {n300_first} ({n300_first/len(sel):.0%})",
            transform=ax.transAxes, ha="right", va="top", fontsize=9, bbox=dict(fc="w", ec="gray"))
    plt.tight_layout(); plt.savefig(f"doi_200_300_counts_{CLS}.png", dpi=150); plt.close()
    print(CLS, "n", len(sel), "| 200 first:", n200_first, "| 300 first:", n300_first)
    print(pd.DataFrame({"z": mid, "n200": n_lo, "n300": n_hi}).round(1).to_string(index=False))
