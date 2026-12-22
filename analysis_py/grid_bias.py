"""Where a pure-noise first cut falls, as a function of the grid alone.

This writes analysis_py/data/grid_bias.csv, which Figure 4c reads. The table was
deposited without the script that produced it; this is that script, reconstructed
from the Methods and from the structure of the deposited table itself. What is
pinned by what:

  from the Methods
    44 markers of pure noise; bin noise scaled as the inverse square root of bin
    size; twelve configurations — balanced five/nine/fifteen/twenty/thirty-bin
    grids at ten donors a bin, a nine-bin grid whose first bin holds
    10/8/6/4/3/2 donors, and the cohort's own nine-bin nuclei grid; and a
    random-labelling baseline drawn as uniform three-label assignments over nine
    ordered points.

  from the deposited table's own structure
    chance is 1/(nbin-1), which the deposited values match exactly at every bin
    count. And one RNG stream runs across all twelve configurations rather than
    one stream per configuration: the deposited table holds two rows for the same
    configuration (balanced nine-bin, and nine-bin with first bin n=10) with
    different rates, which can only happen if the second draws from where the
    first left off.

  from region_grid.py, this repository's own convention for the same simulation
    the noise panel is rng.standard_normal((nbin, NG)) / sqrt(n)[:, None]; the
    first cut is the midpoint at the first change of cluster label; Ward is
    scipy linkage/fcluster at k=3 and k-means is sklearn at k=3 with ten restarts.

  deliberately different from the deposited table
    the deposited table was run at 400 panels per configuration and 4,000 for the
    baseline. At 400 the standard error on a rate near 0.75 is 2.2 points, which
    is wider than the differences between configurations the figure is drawn to
    show, and four configurations came out at exactly 1.000 — not because no draw
    misses but because 400 draws are too few to contain one. Those 1.000s were
    read as "every draw" in the manuscript. At 40,000 the standard error is 0.24
    points, the same four configurations return 99.84 to 99.998 per cent, and the
    manuscript can state a rate instead of an absolute. The Wilson interval
    printed for each row is there so the next reader does not have to redo this
    arithmetic.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from paths import DATA
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.cluster import KMeans

NG, B, SEED = 44, 40000, 42
NBASE = 40000

# The cohort's own grid: astrocyte nuclei per CPS bin, nine bins, MTG.
REAL_NUCLEI = [1511, 5492, 8907, 2248, 6653, 6275, 14407, 17019, 4907]

# Twelve configurations, in the order the deposited table lists them. The second
# and sixth are the same grid; they are kept separate because the table has both
# and because they are what shows the stream is shared.
CONFIGS = (
    [(f"balanced n=10, {k} bins", [10] * k) for k in (5, 9, 15, 20, 30)]
    + [(f"9 bins, first bin n={m}", [m] + [10] * 8) for m in (10, 8, 6, 4, 3, 2)]
    + [("real SEA-AD nuclei grid", REAL_NUCLEI)]
)


def first_change(cl, ax):
    for i in range(1, len(cl)):
        if cl[i] != cl[i - 1]:
            return (ax[i - 1] + ax[i]) / 2.0
    return np.nan


def ward1(M, ax):
    return first_change(fcluster(linkage(M, method="ward"), 3, criterion="maxclust"), ax)


def km_labels(M):
    return KMeans(n_clusters=3, n_init=10, random_state=SEED).fit_predict(M)


def wilson(hits, n, z=1.96):
    """Wilson score interval. The normal approximation is useless at a rate of
    0.99998, where it runs past 1."""
    if n == 0:
        return (np.nan, np.nan)
    p = hits / n
    d = 1.0 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def _tick(tag, i, total, done=False, every=2000):
    """Progress on stderr. This loop runs 40,000 times per configuration and
    used to print nothing until it finished, which reads as a hang."""
    if done:
        print(f"\r  {tag:<30s} {total:,}/{total:,}", file=sys.stderr, flush=True)
    elif i % every == 0:
        print(f"\r  {tag:<30s} {i:,}/{total:,}", end="", file=sys.stderr, flush=True)


def run(tag, sizes, rng):
    n = np.asarray(sizes, float)
    nbin = len(n)
    ax = (np.arange(nbin) + 0.5) / nbin
    firstmid = (ax[0] + ax[1]) / 2.0
    hw = hk = ncontig = nsingle = 0
    for i in range(B):
        M = rng.standard_normal((nbin, NG)) / np.sqrt(n)[:, None]
        cl = fcluster(linkage(M, method="ward"), 3, criterion="maxclust")
        hw += abs(first_change(cl, ax) - firstmid) < 1e-9
        hk += abs(first_change(km_labels(M), ax) - firstmid) < 1e-9
        # contiguous: the three Ward clusters form three runs along the axis,
        # i.e. exactly two label changes. singleton: some cluster holds one bin.
        ncontig += int(np.sum(cl[1:] != cl[:-1]) == 2)
        nsingle += int(min(np.bincount(cl)[1:]) == 1)
        _tick(tag, i + 1, B)
    _tick(tag, B, B, done=True)
    return dict(tag=tag, nbin=nbin, first_bin_n=int(n[0]),
                ward_first_mid=hw / B, km_first_mid=hk / B,
                contiguous=ncontig / B, singleton=nsingle / B,
                chance=1.0 / (nbin - 1), n_panels=B), hw


def baseline(rng):
    """Uniform three-label assignments over nine ordered points: how often the
    first label change falls at the first midpoint for no reason at all."""
    ax = (np.arange(9) + 0.5) / 9.0
    firstmid = (ax[0] + ax[1]) / 2.0
    hits = 0
    for i in range(NBASE):
        lab = rng.integers(0, 3, 9)
        hits += abs(first_change(lab, ax) - firstmid) < 1e-9
        _tick("random 3-labelling baseline", i + 1, NBASE)
    _tick("random 3-labelling baseline", NBASE, NBASE, done=True)
    return hits / NBASE, hits


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    rows, hitlist = [], []
    for tag, sizes in CONFIGS:
        r, hw = run(tag, sizes, rng)
        rows.append(r)
        hitlist.append(hw)
    base, bhits = baseline(rng)

    out = pd.DataFrame(rows)
    out.insert(out.columns.get_loc("chance") + 1, "random_label_baseline", base)
    out = out[["tag", "nbin", "first_bin_n", "ward_first_mid", "km_first_mid",
               "contiguous", "singleton", "chance", "random_label_baseline",
               "n_panels"]]
    out.to_csv(DATA + "grid_bias.csv", index=False)

    pd.set_option("display.width", 220)
    print(out.to_string(index=False))
    print()
    for r, hw in zip(rows, hitlist):
        lo, hi = wilson(hw, B)
        print(f"  {r['tag']:<28s} Ward {r['ward_first_mid']*100:7.3f}%  "
              f"95% CI [{lo*100:7.3f}, {hi*100:7.3f}]  chance {r['chance']*100:5.2f}%")
    lo, hi = wilson(bhits, NBASE)
    print(f"  {'random 3-labelling baseline':<28s}      {base*100:7.3f}%  "
          f"95% CI [{lo*100:7.3f}, {hi*100:7.3f}]")
    print(f"\nsaved grid_bias.csv  ({B:,} panels per configuration, "
          f"{NBASE:,} for the baseline)")
