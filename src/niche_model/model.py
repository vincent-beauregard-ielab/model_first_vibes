"""Niche model generator — Williams & Martinez 2000.

Algorithm (Methods section + Fig. 1):

1. Each of S species is assigned a niche value n_i drawn uniformly from [0, 1].
2. Each species i consumes all species j whose niche value n_j falls within a
   range r_i centred on c_i. The range size is r_i = x * n_i where x is drawn
   from a Beta(1, beta) distribution with expected value E(x) = 2C, so
   beta = (1 - 2C) / (2C).
3. The centre c_i is drawn uniformly from [r_i/2, n_i]. Allowing the range to
   extend up to r_i/2 above n_i permits cannibalism and looping.
4. The species with the smallest n_i is forced to have r_i = 0 to guarantee
   at least one basal species.
5. After generation, species that are trophically identical (same predator
   AND prey sets as another species) or disconnected (no predators and no
   prey) are eliminated and replaced. The procedure repeats until no such
   species remain.

Adjacency convention: A[i, j] = 1 iff species i consumes species j (predators
on rows, prey on columns).
"""

from __future__ import annotations

import numpy as np


def generate_web(
    S: int,
    C: float,
    *,
    rng: np.random.Generator | None = None,
    max_repair_iters: int = 1000,
    max_restarts: int = 100,
) -> np.ndarray:
    """Generate a food-web adjacency matrix using the niche model.

    Parameters
    ----------
    S : int
        Number of species (>= 2).
    C : float
        Directed connectance L / S^2 (must be in (0, 0.5)).
    rng : np.random.Generator, optional
        Random generator for reproducibility. Defaults to ``np.random.default_rng()``.
    max_repair_iters : int
        Maximum replacement passes before restarting from scratch.
    max_restarts : int
        Maximum full restarts before raising.

    Returns
    -------
    A : np.ndarray of shape (S, S), dtype int
        Adjacency matrix where A[i, j] = 1 means i consumes j.
    """
    if rng is None:
        rng = np.random.default_rng()
    if not (0 < C < 0.5):
        raise ValueError(f"C must be in (0, 0.5); got {C}")
    if S < 2:
        raise ValueError(f"S must be >= 2; got {S}")

    beta = (1.0 - 2.0 * C) / (2.0 * C)

    for _restart in range(max_restarts):
        n, c, r = _draw_species(S, beta, rng)
        A = _adjacency(n, c, r)

        for _ in range(max_repair_iters):
            bad = _bad_species_mask(A)
            if not bad.any():
                return A
            idx = np.where(bad)[0]
            n_new, c_new, r_new = _draw_species(len(idx), beta, rng, set_basal=False)
            n[idx] = n_new
            c[idx] = c_new
            r[idx] = r_new
            smallest = int(np.argmin(n))
            r[smallest] = 0.0
            c[smallest] = 0.0
            A = _adjacency(n, c, r)
        # repair did not converge; restart entirely

    raise RuntimeError(
        f"Niche model failed to produce a valid web after {max_restarts} restarts "
        f"(S={S}, C={C}). Consider checking the parameters."
    )


def _draw_species(
    S: int,
    beta: float,
    rng: np.random.Generator,
    *,
    set_basal: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Draw niche values, range centres and range sizes for S species."""
    n = rng.uniform(0.0, 1.0, S)
    x = rng.beta(1.0, beta, S)
    r = x * n
    if set_basal:
        smallest = int(np.argmin(n))
        r[smallest] = 0.0
    # c_i ~ U[r_i/2, n_i]; np.random.uniform handles low==high (returns low).
    c = rng.uniform(r / 2.0, n)
    if set_basal:
        # basal species has r=0; centre is irrelevant but keep it well-defined.
        c[int(np.argmin(n))] = 0.0
    return n, c, r


def _adjacency(n: np.ndarray, c: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Build adjacency matrix from niche values, centres and ranges."""
    low = c - r / 2.0
    high = c + r / 2.0
    A = ((n[None, :] >= low[:, None]) & (n[None, :] <= high[:, None])).astype(np.int8)
    return A


def _bad_species_mask(A: np.ndarray) -> np.ndarray:
    """Mark species that are disconnected or trophically identical to another.

    Disconnected = no predators AND no prey.
    Trophically identical = another species has the same prey set AND the
    same predator set.
    """
    S = A.shape[0]
    out_deg = A.sum(axis=1)
    in_deg = A.sum(axis=0)
    disconnected = (out_deg == 0) & (in_deg == 0)

    bad = disconnected.copy()
    # O(S^2) but fine for S up to a few hundred.
    for i in range(S):
        if bad[i]:
            continue
        for j in range(i + 1, S):
            if bad[j]:
                continue
            if np.array_equal(A[i], A[j]) and np.array_equal(A[:, i], A[:, j]):
                bad[j] = True
    return bad
