"""Tests for the niche model generator and metrics.

The tests are written so they could plausibly be run by a reviewer who has
never seen the codebase: they encode the textual definitions from Williams &
Martinez 2000 (Methods + Fig. 1) as small, hand-checkable cases.
"""

from __future__ import annotations

import numpy as np
import pytest

from niche_model.model import generate_web
from niche_model.metrics import (
    METRIC_NAMES,
    compute_metrics,
    _shortest_trophic_levels,
    _loop_fraction,
    _enumerate_chain_lengths,
    _mean_max_similarity,
)


# -----------------------------------------------------------------------------
# Niche model generator
# -----------------------------------------------------------------------------

def test_generate_web_shape_and_dtype():
    rng = np.random.default_rng(0)
    A = generate_web(S=30, C=0.15, rng=rng)
    assert A.shape == (30, 30)
    assert A.dtype.kind in ("i", "u")  # integer kind
    assert ((A == 0) | (A == 1)).all()


def test_generate_web_connectance_in_expectation():
    """Mean connectance over many webs should be close to the requested C."""
    rng = np.random.default_rng(1)
    S, C = 50, 0.1
    n_webs = 50
    Cs = []
    for _ in range(n_webs):
        A = generate_web(S=S, C=C, rng=rng)
        Cs.append(A.sum() / (S * S))
    mean_C = float(np.mean(Cs))
    # Allow ~25% relative tolerance — beta sampling is noisy at low C.
    assert abs(mean_C - C) / C < 0.25, f"mean C={mean_C}, target {C}"


def test_generate_web_has_at_least_one_basal():
    rng = np.random.default_rng(2)
    for _ in range(20):
        A = generate_web(S=20, C=0.15, rng=rng)
        out_deg = A.sum(axis=1)
        assert (out_deg == 0).any(), "no basal species in generated web"


def test_generate_web_no_disconnected_or_identical_species():
    rng = np.random.default_rng(3)
    A = generate_web(S=40, C=0.12, rng=rng)
    out_deg = A.sum(axis=1)
    in_deg = A.sum(axis=0)
    # No isolated species
    assert not ((out_deg == 0) & (in_deg == 0)).any()
    # No two species share both prey set and predator set
    S = A.shape[0]
    for i in range(S):
        for j in range(i + 1, S):
            same_prey = np.array_equal(A[i], A[j])
            same_pred = np.array_equal(A[:, i], A[:, j])
            assert not (same_prey and same_pred), f"species {i} and {j} are identical"


def test_generate_web_invalid_args():
    with pytest.raises(ValueError):
        generate_web(S=10, C=0.0)
    with pytest.raises(ValueError):
        generate_web(S=10, C=0.5)
    with pytest.raises(ValueError):
        generate_web(S=1, C=0.1)


def test_generate_web_reproducibility():
    A1 = generate_web(S=15, C=0.2, rng=np.random.default_rng(42))
    A2 = generate_web(S=15, C=0.2, rng=np.random.default_rng(42))
    assert np.array_equal(A1, A2)


# -----------------------------------------------------------------------------
# Metrics — small hand-built webs
# -----------------------------------------------------------------------------

def _linear_chain(S: int) -> np.ndarray:
    """0 <- 1 <- 2 <- ... where higher index eats lower index.

    Species 0 is basal, species S-1 is top.
    """
    A = np.zeros((S, S), dtype=np.int8)
    for i in range(1, S):
        A[i, i - 1] = 1
    return A


def test_metrics_linear_chain():
    A = _linear_chain(4)
    m = compute_metrics(A)
    # 1 basal, 1 top, 2 intermediate
    assert m["B"] == pytest.approx(0.25)
    assert m["T"] == pytest.approx(0.25)
    assert m["I"] == pytest.approx(0.50)
    # Single linear chain of length 3 (species 3->2->1->0)
    # Plus shorter chains starting from species 2 (length 2) and species 1 (length 1).
    # Chain count: 1 (from sp 3) + 1 (from sp 2) + 1 (from sp 1) = 3
    assert m["ChnNo"] == pytest.approx(np.log10(3))
    # Mean length = (3 + 2 + 1) / 3 = 2.0
    assert m["ChnLg"] == pytest.approx(2.0)
    # No cannibals, no loops, no omnivory
    assert m["Cannib"] == 0.0
    assert m["Loop"] == 0.0
    assert m["Omniv"] == 0.0


def test_metrics_two_cycle_loop_detection():
    # Two species eating each other -> non-trivial loop.
    A = np.array([[0, 1], [1, 0]], dtype=np.int8)
    assert _loop_fraction(A) == pytest.approx(1.0)


def test_metrics_self_loop_is_not_longer_loop():
    # Cannibal-only species; loop fraction should be 0 (only self-loop).
    A = np.array([[1, 0], [1, 0]], dtype=np.int8)
    # Species 0 is a cannibal, also basal-ish. Species 1 eats 0.
    # Adjacency has out_deg [1, 1], in_deg [2, 0] -> no isolated species.
    assert _loop_fraction(A) == pytest.approx(0.0)


def test_metrics_cannibalism():
    A = np.array(
        [
            [0, 0, 0],
            [1, 1, 0],   # species 1 is cannibal
            [0, 1, 0],
        ],
        dtype=np.int8,
    )
    m = compute_metrics(A)
    assert m["Cannib"] == pytest.approx(1 / 3)


def test_shortest_trophic_levels_chain():
    A = _linear_chain(4)
    TL = _shortest_trophic_levels(A)
    assert TL.tolist() == [1, 2, 3, 4]


def test_omnivory_diamond():
    # Species 0 basal. Species 1 eats 0 (TL=2). Species 2 eats 1 (TL=3).
    # Species 3 eats both 0 and 2 -> prey at TL 1 and 3 -> omnivore.
    A = np.zeros((4, 4), dtype=np.int8)
    A[1, 0] = 1
    A[2, 1] = 1
    A[3, 0] = 1
    A[3, 2] = 1
    m = compute_metrics(A)
    # Only species 3 is an omnivore: 1/4 = 0.25
    assert m["Omniv"] == pytest.approx(0.25)


def test_mxsim_two_predators_share_one_prey():
    # 0 basal; 1 and 2 both eat 0 only.
    A = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 0, 0],
        ],
        dtype=np.int8,
    )
    # s_12: shared prey = {0}, shared predators = {} ; total prey = {0}, total predators = {} -> 1/1 = 1
    # s_01 (between 0 and 1): shared = 0, total = predator-of-0 ∪ predator-of-1 + prey-of-0 ∪ prey-of-1
    #   predator-of-0 = {1, 2}, predator-of-1 = {} -> union {1, 2}
    #   prey-of-0 = {}, prey-of-1 = {0} -> union {0}
    #   shared = 0 / 3 = 0
    # max_sim per species: 0 -> 0, 1 -> 1 (with 2), 2 -> 1 (with 1)
    # mean = (0 + 1 + 1) / 3 = 2/3
    s = _mean_max_similarity(A)
    assert s == pytest.approx(2 / 3)


def test_metrics_returns_all_twelve():
    rng = np.random.default_rng(7)
    A = generate_web(S=20, C=0.15, rng=rng)
    m = compute_metrics(A)
    assert set(m.keys()) == set(METRIC_NAMES)
    for v in m.values():
        assert isinstance(v, float)


def test_chain_enumeration_fork():
    # 0 and 1 basal; 2 eats both -> two chains of length 1.
    A = np.zeros((3, 3), dtype=np.int8)
    A[2, 0] = 1
    A[2, 1] = 1
    lengths = _enumerate_chain_lengths(A, max_chains=None)
    assert sorted(lengths.tolist()) == [1, 1]
