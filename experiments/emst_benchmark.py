
import csv
import math
import random
import time
from pathlib import Path

from src.geometry import Point
from src.dc_delaunay import divide_conquer_delaunay
from src.emst import kruskal_emst, prim_complete_graph_emst


INPUT_SIZES = [50, 100, 200, 300, 500]
TRIALS = 5
MASTER_SEED = 20261217

RESULTS_DIR = Path("experiments/results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = RESULTS_DIR / "emst_benchmark.csv"


def generate_points(n, seed):
    """Generate n unique random 2D points."""
    rng = random.Random(seed)
    points = []
    seen = set()

    while len(points) < n:
        x = round(rng.uniform(0, 10000), 6)
        y = round(rng.uniform(0, 10000), 6)

        if (x, y) not in seen:
            seen.add((x, y))
            points.append(Point(x, y))

    return points


def run_trial(points):
    """Run Delaunay construction, Kruskal, and complete-graph Prim."""

    # Measure Delaunay construction separately.
    start = time.perf_counter()
    delaunay = divide_conquer_delaunay(points)
    delaunay_seconds = time.perf_counter() - start

    # Measure Kruskal using Delaunay edges.
    start = time.perf_counter()
    kruskal_result = kruskal_emst(points, delaunay.edges)
    kruskal_seconds = time.perf_counter() - start

    # Measure Prim using the complete graph.
    start = time.perf_counter()
    prim_result = prim_complete_graph_emst(points)
    prim_seconds = time.perf_counter() - start

    kruskal_weight = kruskal_result.total_weight
    prim_weight = prim_result.total_weight

    if not math.isclose(
        kruskal_weight,
        prim_weight,
        rel_tol=1e-8,
        abs_tol=1e-8
    ):
        raise AssertionError(
            f"MST mismatch: Kruskal={kruskal_weight}, "
            f"Prim={prim_weight}"
        )

    if len(kruskal_result.edges) != len(points) - 1:
        raise AssertionError("Kruskal did not produce n-1 edges.")

    if len(prim_result.edges) != len(points) - 1:
        raise AssertionError("Prim did not produce n-1 edges.")

    return {
        "delaunay_seconds": delaunay_seconds,
        "kruskal_seconds": kruskal_seconds,
        "prim_seconds": prim_seconds,
        "kruskal_weight": kruskal_weight,
        "prim_weight": prim_weight,
        "delaunay_edge_count": len(delaunay.edges),
        "kruskal_edge_count": len(kruskal_result.edges),
        "prim_edge_count": len(prim_result.edges),
    }


def main():
    rows = []

    print("Starting EMST benchmark")
    print(f"Input sizes: {INPUT_SIZES}")
    print(f"Trials per size: {TRIALS}")

    for n in INPUT_SIZES:
        print(f"\nTesting n={n}")

        for trial in range(1, TRIALS + 1):
            seed = MASTER_SEED + n * 100 + trial
            points = generate_points(n, seed)

            result = run_trial(points)

            row = {
                "n": n,
                "trial": trial,
                "seed": seed,
                **result,
                "kruskal_total_seconds": (
                    result["delaunay_seconds"]
                    + result["kruskal_seconds"]
                ),
            }

            rows.append(row)

            print(
                f"Trial {trial}: "
                f"DT={result['delaunay_seconds']:.6f}s, "
                f"Kruskal={result['kruskal_seconds']:.6f}s, "
                f"Prim={result['prim_seconds']:.6f}s"
            )

    with OUTPUT_FILE.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    print("\nBenchmark completed.")
    print(f"Results saved to: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
