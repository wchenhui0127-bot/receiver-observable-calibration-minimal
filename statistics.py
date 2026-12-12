"""Site bootstrap, paired sign flips and Holm adjustment from the reference implementation."""
from itertools import product
import numpy as np


BOOTSTRAPS = 20_000


POLICIES = ("Pooled", "Count only", "Count and age")


CONTRASTS = (
    ("blackout_count", "d300_blackout", "Count only", "Pooled"),
    ("aged_split", "d1000", "Count and age", "Count only"),
)


def site_statistics(site_effects, rng):
    site = np.asarray(site_effects, dtype=float)
    observed = site.mean()
    draws = rng.choice(site, (BOOTSTRAPS, len(site))).mean(axis=1)
    signs = np.array(list(product((-1, 1), repeat=len(site))))
    randomized = np.abs((signs * site).mean(axis=1))
    lo, hi = np.quantile(draws, [0.025, 0.975])
    return {
        "delta": observed, "se": draws.std(ddof=1), "lo": lo, "hi": hi,
        "p_raw": (randomized >= abs(observed) - 1e-12).mean(), "n_blocks": len(site),
    }


def holm(pvalues):
    ordered = sorted(enumerate(pvalues), key=lambda item: item[1])
    corrected = [0.] * len(ordered)
    running = 0.
    for rank, (position, p) in enumerate(ordered):
        running = max(running, (len(ordered) - rank) * p)
        corrected[position] = min(1., running)
    return corrected
