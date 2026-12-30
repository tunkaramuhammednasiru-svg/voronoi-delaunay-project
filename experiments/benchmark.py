
"""
Experimental complexity analysis for the D&C Delaunay algorithm.

Required input sizes:
    100, 1000, 10000, 100000

Five trials per input size.

Output:
    experiments/results/dc_benchmark.csv
    experiments/results/benchmark_summary.csv

Run from the project root:
    python -m experiments.benchmark
"""

import argparse
import csv
import math
import random
import statistics
import time

from pathlib import Path

from src.dc_delaunay import divide_conquer_delaunay


# ---------------------------------------------------------
# Experiment configuration
# ---------------------------------------------------------

INPUT_SIZES = [100, 1000, 10000, 100000]

DEFAULT_TRIALS = 5

MASTER_SEED = 20261214

OUTPUT_DIR = Path("experiments") / "results"

RAW_FILE = OUTPUT_DIR / "dc_benchmark.csv"

SUMMARY_FILE = OUTPUT_DIR / "benchmark_summary.csv"


# ---------------------------------------------------------
# Dataset generation
# ---------------------------------------------------------

def generate_points(n, seed):
    """
    Generate n unique random 2D points.

    A separate seed is used for each trial to make
    experiments reproducible.
    """

    rng = random.Random(seed)

    points = []
    seen = set()

    while len(points) < n:

        x = rng.random()
        y = rng.random()

        point = (x, y)

        if point not in seen:
            seen.add(point)
            points.append(point)

    return points


# ---------------------------------------------------------
# Single experiment
# ---------------------------------------------------------

def run_trial(n, trial):
    """
    Execute one D&C triangulation experiment.

    Timing excludes dataset generation.
    """

    seed = MASTER_SEED + n * 100 + trial

    points = generate_points(n, seed)

    start = time.perf_counter()

    result = divide_conquer_delaunay(points)

    elapsed = time.perf_counter() - start

    return {
        "n": n,
        "trial": trial,
        "seed": seed,
        "time_seconds": elapsed,
        "triangles": len(result.triangles),
        "edges": len(result.edges),
    }


# ---------------------------------------------------------
# Statistical model
# ---------------------------------------------------------


def fit_n_log_n_model(measurements):
    """
    Fit T(n) = c * n * log2(n), using the mean runtime
    when given summary rows, or individual runtime otherwise.

    Returns:
        c: fitted coefficient
        r_squared: coefficient of determination
    """
    if not measurements:
        raise ValueError("No benchmark measurements were provided.")

    x_values = []
    y_values = []

    for item in measurements:
        n = int(item["n"])

        if n <= 1:
            raise ValueError("All input sizes must be greater than 1.")

        # Summary rows use mean_seconds; individual rows use time_seconds.
        if "mean_seconds" in item:
            runtime = float(item["mean_seconds"])
        else:
            runtime = float(item["time_seconds"])

        if runtime < 0:
            raise ValueError("Runtime cannot be negative.")

        x_values.append(n * math.log2(n))
        y_values.append(runtime)

    denominator = sum(x * x for x in x_values)

    if denominator == 0:
        raise ValueError("Cannot fit the model: all x-values are zero.")

    # Least-squares fit constrained through the origin.
    c = sum(x * y for x, y in zip(x_values, y_values)) / denominator

    predicted = [c * x for x in x_values]
    mean_y = sum(y_values) / len(y_values)

    ss_res = sum(
        (actual - estimate) ** 2
        for actual, estimate in zip(y_values, predicted)
    )
    ss_tot = sum((actual - mean_y) ** 2 for actual in y_values)

    # R² is undefined when all measured runtimes are identical.
    r_squared = (
        1.0 - ss_res / ss_tot
        if ss_tot > 0
        else float("nan")
    )

    return c, r_squared

def summarize_results(results):

    summary = []

    for n in INPUT_SIZES:

        values = [
            item["time_seconds"]
            for item in results
            if item["n"] == n
        ]

        if not values:
            continue

        summary.append({
            "n": n,
            "trials": len(values),
            "mean_seconds": statistics.mean(values),
            "median_seconds": statistics.median(values),
            "stdev_seconds": (
                statistics.stdev(values)
                if len(values) >= 2
                else 0.0
            ),
            "n_log2_n": n * math.log2(n),
        })

    return summary


# ---------------------------------------------------------
# CSV output
# ---------------------------------------------------------

def save_csv(filename, records):

    if not records:
        raise ValueError("No records available for CSV output.")

    filename.parent.mkdir(parents=True, exist_ok=True)

    with filename.open(
        "w",
        newline="",
        encoding="utf-8",
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(records[0].keys()),
        )

        writer.writeheader()
        writer.writerows(records)


# ---------------------------------------------------------
# Main experiment
# ---------------------------------------------------------

def run_benchmark(trials=DEFAULT_TRIALS):

    if trials < 2:
        raise ValueError("Use at least two trials.")

    results = []

    total_runs = len(INPUT_SIZES) * trials
    completed = 0

    print("\nD&C Delaunay Benchmark")
    print("=" * 55)

    for n in INPUT_SIZES:

        print(f"\nInput size: {n:,}")

        for trial in range(1, trials + 1):

            completed += 1

            print(
                f"Trial {trial}/{trials} "
                f"({completed}/{total_runs})...",
                end=" ",
                flush=True,
            )

            record = run_trial(n, trial)

            results.append(record)

            print(
                f"{record['time_seconds']:.6f}s | "
                f"Triangles: {record['triangles']:,} | "
                f"Edges: {record['edges']:,}"
            )

    # Save raw measurements.
    save_csv(RAW_FILE, results)

    # Calculate per-size statistics.
    summary = summarize_results(results)

    save_csv(SUMMARY_FILE, summary)

    # Fit model using average times per input size.
    c, r_squared = fit_n_log_n_model(summary)

    print("\n" + "=" * 55)
    print("EXPERIMENT SUMMARY")
    print("=" * 55)

    print(
        f"{'n':>10} "
        f"{'Mean (s)':>14} "
        f"{'Median (s)':>14} "
        f"{'Std Dev (s)':>14}"
    )

    for item in summary:

        print(
            f"{item['n']:>10,} "
            f"{item['mean_seconds']:>14.6f} "
            f"{item['median_seconds']:>14.6f} "
            f"{item['stdev_seconds']:>14.6f}"
        )

    print("\nFitted model:")
    print(f"T(n) = {c:.12e} * n * log2(n)")
    print(f"R-squared = {r_squared:.8f}")

    print("\nFiles saved:")
    print(RAW_FILE)
    print(SUMMARY_FILE)

    return {
        "raw_results": results,
        "summary": summary,
        "c": c,
        "r_squared": r_squared,
    }


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--trials",
        type=int,
        default=DEFAULT_TRIALS,
        help="Number of trials per input size (default: 5).",
    )

    args = parser.parse_args()

    run_benchmark(args.trials)
