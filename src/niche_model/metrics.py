"""Twelve food-web metrics from Williams & Martinez 2000.

Adjacency convention everywhere: A[i, j] = 1 means species i consumes species j.
That is, predators are on rows and prey are on columns. The paper itself uses
the opposite convention (a_{ij} = 1 if j consumes i), but the metric definitions
are reproduced exactly under our predator-on-row convention.

Definitions (numbering follows the paper):

(i)   T      : fraction of top species (no predators).
(ii)  I      : fraction of intermediate species (have both predators and prey).
(iii) B      : fraction of basal species (no prey).
(iv)  GenSD  : standard deviation of normalised generality
                G_i = (S/L) * (number of prey of i).
(v)   VulSD  : standard deviation of normalised vulnerability
                V_i = (S/L) * (number of predators of i).
(vi)  MxSim  : mean over species i of max_{j != i} s_ij, where
                s_ij = |shared predators| + |shared prey|
                       divided by |union of predators| + |union of prey|.
(vii) ChnLg  : mean length (in edges) of simple food chains. A food chain is a
               simple directed path from any species to a basal species.
(viii) ChnSD : standard deviation of food-chain lengths.
(ix)  ChnNo  : log10 of the total number of food chains.
(x)   Cannib : fraction of cannibal species (A[i, i] = 1).
(xi)  Loop   : fraction of species in a non-trivial cycle (cycle length >= 2).
(xii) Omniv  : fraction of species whose prey span at least two integer
               (shortest-path) trophic levels.

All standard deviations use ddof=0 (population s.d.), matching the convention
of treating each web as the population of interest.
"""

from __future__ import annotations

import sys

import numpy as np

METRIC_NAMES: tuple[str, ...] = (
    "T", "I", "B",
    "GenSD", "VulSD",
    "MxSim",
    "ChnLg", "ChnSD", "ChnNo",
    "Cannib", "Loop", "Omniv",
)


def compute_metrics(
    A: np.ndarray,
    *,
    max_chains: int | None = 5_000_000,
) -> dict[str, float]:
    """Compute the 12 Williams & Martinez metrics on a food-web adjacency matrix.

    If chain enumeration exceeds ``max_chains``, ChnLg / ChnSD / ChnNo are
    returned as ``nan`` (mirroring the Little Rock Lake situation in the paper).
    """
    A = np.asarray(A, dtype=np.int8)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("A must be a square adjacency matrix")
    S = A.shape[0]
    L = int(A.sum())
    if L == 0:
        raise ValueError("Adjacency matrix has no links")
    LS = L / S

    out_deg = A.sum(axis=1)   # prey count per species (generality)
    in_deg = A.sum(axis=0)    # predator count per species (vulnerability)

    is_basal = out_deg == 0
    is_top = in_deg == 0
    is_intermediate = ~is_basal & ~is_top

    metrics: dict[str, float] = {
        "T": float(is_top.mean()),
        "I": float(is_intermediate.mean()),
        "B": float(is_basal.mean()),
        "GenSD": float((out_deg / LS).std(ddof=0)),
        "VulSD": float((in_deg / LS).std(ddof=0)),
        "MxSim": _mean_max_similarity(A),
        "Cannib": float(np.diag(A).mean()),
        "Loop": _loop_fraction(A),
    }

    chain_lengths = _enumerate_chain_lengths(A, max_chains=max_chains)
    if chain_lengths is None or len(chain_lengths) == 0:
        metrics["ChnLg"] = float("nan")
        metrics["ChnSD"] = float("nan")
        metrics["ChnNo"] = float("nan")
    else:
        metrics["ChnLg"] = float(np.mean(chain_lengths))
        metrics["ChnSD"] = float(np.std(chain_lengths, ddof=0))
        metrics["ChnNo"] = float(np.log10(len(chain_lengths)))

    metrics["Omniv"] = _omnivory_fraction(A)
    return metrics


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

def _mean_max_similarity(A: np.ndarray) -> float:
    """Mean over species of the maximum trophic similarity to another species."""
    Ab = A.astype(np.int32)
    # shared[i, j] = |predators(i) ∩ predators(j)| + |prey(i) ∩ prey(j)|
    shared_pred = Ab.T @ Ab          # uses columns of A (predators)
    shared_prey = Ab @ Ab.T          # uses rows of A (prey)
    pred_count = Ab.sum(axis=0)      # predators per species
    prey_count = Ab.sum(axis=1)      # prey per species
    pred_union = pred_count[:, None] + pred_count[None, :] - shared_pred
    prey_union = prey_count[:, None] + prey_count[None, :] - shared_prey
    total = pred_union + prey_union
    shared = shared_pred + shared_prey
    with np.errstate(divide="ignore", invalid="ignore"):
        sim = np.where(total > 0, shared / total, 0.0)
    # exclude self before taking the max
    np.fill_diagonal(sim, -np.inf)
    max_sim = sim.max(axis=1)
    # If a species has no neighbours and every other species is similarly empty
    # we would get -inf; clip to 0.
    max_sim = np.where(np.isfinite(max_sim), max_sim, 0.0)
    return float(max_sim.mean())


def _transitive_closure(A: np.ndarray) -> np.ndarray:
    """Reachability matrix R where R[i, j] = True iff there is a directed
    path of length >= 1 from i to j. Uses Warshall's algorithm.
    """
    R = A.astype(bool).copy()
    S = R.shape[0]
    for k in range(S):
        # R[i, j] |= R[i, k] AND R[k, j]
        R |= np.outer(R[:, k], R[k, :])
    return R


def _loop_fraction(A: np.ndarray) -> float:
    """Fraction of species that lie on a cycle of length >= 2."""
    R = _transitive_closure(A)
    S = R.shape[0]
    # i is in a non-trivial cycle iff there exists j != i with R[i, j] and R[j, i].
    cross = R & R.T
    np.fill_diagonal(cross, False)
    in_loop = cross.any(axis=1)
    return float(in_loop.mean())


def _enumerate_chain_lengths(
    A: np.ndarray, *, max_chains: int | None
) -> np.ndarray | None:
    """Enumerate the lengths (in edges) of every simple food chain.

    A food chain is a simple directed path from any species to a basal species.
    Returns ``None`` if enumeration would exceed ``max_chains``.
    """
    S = A.shape[0]
    is_basal = (A.sum(axis=1) == 0)
    if not is_basal.any():
        return np.array([], dtype=int)

    # Precompute prey lists for speed.
    prey_of = [np.where(A[i])[0] for i in range(S)]

    # Use iterative DFS to avoid Python recursion limits and to be cancellable.
    lengths: list[int] = []
    visited = np.zeros(S, dtype=bool)
    sys.setrecursionlimit(max(10_000, sys.getrecursionlimit()))

    def dfs(node: int, depth: int) -> bool:
        """Returns False if max_chains exceeded."""
        for j in prey_of[node]:
            if visited[j]:
                continue
            if is_basal[j]:
                lengths.append(depth + 1)
                if max_chains is not None and len(lengths) > max_chains:
                    return False
            else:
                visited[j] = True
                ok = dfs(j, depth + 1)
                visited[j] = False
                if not ok:
                    return False
        return True

    for start in range(S):
        if is_basal[start]:
            continue
        visited[:] = False
        visited[start] = True
        if not dfs(start, 0):
            return None

    return np.asarray(lengths, dtype=int)


def _shortest_trophic_levels(A: np.ndarray) -> np.ndarray:
    """Integer (shortest-path) trophic levels.

    TL_basal = 1; otherwise TL_i = 1 + min(TL_j) over j in (prey of i, ignoring
    self-loops). Species not reachable from any basal species receive TL = -1.
    """
    S = A.shape[0]
    A_no_self = A.copy()
    np.fill_diagonal(A_no_self, 0)

    out_deg = A_no_self.sum(axis=1)
    is_basal = out_deg == 0

    TL = np.full(S, -1, dtype=int)
    TL[is_basal] = 1

    frontier = np.where(is_basal)[0].tolist()
    level = 1
    while frontier:
        # Predators of current frontier are candidates for the next level.
        next_frontier: list[int] = []
        # any predator i of any j in frontier becomes level+1 if not yet assigned
        cols = np.zeros(S, dtype=bool)
        cols[frontier] = True
        # Species i that consume at least one species in `frontier`:
        candidates = np.where((A_no_self[:, cols].sum(axis=1) > 0) & (TL == -1))[0]
        for i in candidates:
            TL[i] = level + 1
            next_frontier.append(int(i))
        frontier = next_frontier
        level += 1

    return TL


def _omnivory_fraction(A: np.ndarray) -> float:
    """Fraction of species whose prey span >=2 integer trophic levels.

    Self-loops are ignored when assessing prey diversity.
    """
    S = A.shape[0]
    TL = _shortest_trophic_levels(A)
    A_no_self = A.copy()
    np.fill_diagonal(A_no_self, 0)

    omniv = np.zeros(S, dtype=bool)
    for i in range(S):
        prey = np.where(A_no_self[i])[0]
        if len(prey) < 2:
            continue
        prey_tls = TL[prey]
        prey_tls = prey_tls[prey_tls > 0]
        if len(np.unique(prey_tls)) >= 2:
            omniv[i] = True
    return float(omniv.mean())
