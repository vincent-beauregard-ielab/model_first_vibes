"""Reproduce Table 2 of Williams & Martinez 2000.

For each of the seven empirical food webs, generate `n_webs` niche-model webs
matching its (S, C) and report the mean of each of the 12 metrics. Compare the
result to:
  - the empirical values reported in the paper, and
  - the niche-model means reported in the paper.

Usage:
    uv run python scripts/reproduce.py [--n-webs 1000] [--seed 0]

Notes
-----
The paper used 1000 webs per empirical case with C within 3% of the empirical
value. We follow that protocol. For very dense webs (e.g. Coachella, C=0.31)
chain enumeration can be expensive; we set a per-web cap (`--max-chains`) and
report NaN for chain metrics on webs that exceed the cap.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from niche_model.model import generate_web  # noqa: E402
from niche_model.metrics import METRIC_NAMES, compute_metrics  # noqa: E402


def load_data(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def simulate_one_web(
    S: int,
    C: float,
    n_webs: int,
    rng: np.random.Generator,
    *,
    c_tolerance: float = 0.03,
    max_chains: int | None = 2_000_000,
) -> dict[str, float]:
    """Simulate `n_webs` niche-model webs and return mean of each metric."""
    accum: dict[str, list[float]] = {m: [] for m in METRIC_NAMES}
    n_kept = 0
    n_attempts = 0
    while n_kept < n_webs and n_attempts < n_webs * 5:
        n_attempts += 1
        A = generate_web(S=S, C=C, rng=rng)
        realised_C = A.sum() / (S * S)
        if abs(realised_C - C) / C > c_tolerance:
            continue
        m = compute_metrics(A, max_chains=max_chains)
        for k, v in m.items():
            accum[k].append(v)
        n_kept += 1
    means = {
        k: float(np.nanmean(v)) if len(v) > 0 else float("nan")
        for k, v in accum.items()
    }
    means["_n_kept"] = n_kept
    means["_n_attempts"] = n_attempts
    return means


def build_comparison_table(
    data: dict, n_webs: int, seed: int, max_chains: int | None
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    t0 = time.perf_counter()
    for web in data["webs"]:
        wid = web["id"]
        S = web["S"]
        C = web["C"]
        print(f"  - {web['name']}  (S={S}, C={C}) ... ", end="", flush=True)
        ts = time.perf_counter()
        sim = simulate_one_web(
            S=S, C=C, n_webs=n_webs, rng=rng, max_chains=max_chains
        )
        emp = data["empirical"][wid]
        ref = data["niche_model_means"][wid]
        for metric in METRIC_NAMES:
            rows.append(
                {
                    "web": web["name"],
                    "metric": metric,
                    "empirical": emp.get(metric),
                    "paper_niche_mean": ref.get(metric),
                    "our_niche_mean": sim.get(metric),
                }
            )
        print(
            f"kept {sim['_n_kept']}/{sim['_n_attempts']} "
            f"in {time.perf_counter() - ts:.1f}s"
        )
    print(f"Total: {time.perf_counter() - t0:.1f}s")
    return pd.DataFrame(rows)


def add_diff_columns(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["diff_vs_paper"] = df["our_niche_mean"] - df["paper_niche_mean"]
    df["diff_vs_empirical"] = df["our_niche_mean"] - df["empirical"]
    return df


def pretty_print(df: pd.DataFrame) -> None:
    """Pivoted table per web: rows = metrics, columns = (empirical, paper, ours)."""
    pd.set_option("display.float_format", lambda x: f"{x:.3f}" if not math.isnan(x) else "  -  ")
    for web, sub in df.groupby("web", sort=False):
        print(f"\n=== {web} ===")
        view = sub.set_index("metric")[
            ["empirical", "paper_niche_mean", "our_niche_mean", "diff_vs_paper"]
        ]
        view = view.reindex(METRIC_NAMES)
        print(view.to_string())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--n-webs", type=int, default=200,
                        help="Webs to simulate per empirical case (paper used 1000).")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--max-chains", type=int, default=2_000_000,
                        help="Cap on simple food chains per web; over this, "
                             "chain metrics return NaN.")
    parser.add_argument("--data", type=Path,
                        default=ROOT / "data" / "empirical_food_webs.yaml")
    parser.add_argument("--out", type=Path, default=ROOT / "results.csv",
                        help="CSV destination for the long-format comparison.")
    args = parser.parse_args()

    print(f"Loading {args.data} ...")
    data = load_data(args.data)
    print(f"Simulating {args.n_webs} webs per empirical case "
          f"(seed={args.seed}, max_chains={args.max_chains})")

    df = build_comparison_table(data, args.n_webs, args.seed, args.max_chains)
    df = add_diff_columns(df)
    pretty_print(df)
    df.to_csv(args.out, index=False)
    print(f"\nWrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
