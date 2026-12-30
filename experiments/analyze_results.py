
import csv
import math
import statistics
from pathlib import Path

RESULTS_DIR = Path("experiments/results")


def read_csv(filename):
    path = RESULTS_DIR / filename

    if not path.exists():
        raise FileNotFoundError(f"Missing benchmark file: {path}")

    with path.open("r", newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def mean(values):
    return statistics.mean(values)


def fit_n_log_n(rows):
    """Fit T(n) = c*n*log2(n) through the origin."""
    xs = []
    ys = []

    for row in rows:
        n = int(row["n"])
        t = float(row["mean_seconds"])

        if n > 1 and t > 0:
            xs.append(n * math.log2(n))
            ys.append(t)

    if not xs:
        raise ValueError("No valid observations for n log n fitting.")

    c = sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs)

    predictions = [c * x for x in xs]
    y_mean = mean(ys)

    ss_res = sum(
        (y - prediction) ** 2
        for y, prediction in zip(ys, predictions)
    )

    ss_tot = sum((y - y_mean) ** 2 for y in ys)

    r_squared = (
        1.0 - ss_res / ss_tot
        if ss_tot > 0
        else float("nan")
    )

    return c, r_squared


def summarize_dc():
    rows = read_csv("dc_benchmark.csv")
    grouped = {}

    for row in rows:
        n = int(row["n"])
        t = float(row["time_seconds"])
        grouped.setdefault(n, []).append(t)

    summary = []

    for n, times in sorted(grouped.items()):
        summary.append({
            "n": n,
            "trials": len(times),
            "mean_seconds": mean(times),
            "min_seconds": min(times),
            "max_seconds": max(times),
        })

    return summary


def summarize_emst():
    rows = read_csv("emst_benchmark.csv")
    grouped = {}

    for row in rows:
        n = int(row["n"])
        grouped.setdefault(n, []).append(row)

    summary = []

    for n, trials in sorted(grouped.items()):
        kruskal = [
            float(row["kruskal_total_seconds"])
            for row in trials
        ]
        prim = [
            float(row["prim_seconds"])
            for row in trials
        ]
        delaunay_edges = [
            int(row["delaunay_edge_count"])
            for row in trials
        ]

        summary.append({
            "n": n,
            "trials": len(trials),
            "mean_delaunay_kruskal": mean(kruskal),
            "mean_prim": mean(prim),
            "mean_delaunay_edges": mean(delaunay_edges),
            "complete_graph_edges": n * (n - 1) // 2,
        })

    return summary


def write_summary(filename, rows):
    if not rows:
        return

    path = RESULTS_DIR / filename

    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    dc_summary = summarize_dc()
    write_summary("dc_analysis.csv", dc_summary)

    print("\nDIVIDE-AND-CONQUER BENCHMARK")
    print("-" * 70)

    for row in dc_summary:
        print(
            f"n={row['n']:>7}, "
            f"trials={row['trials']}, "
            f"mean={row['mean_seconds']:.6f}s"
        )

    c, r_squared = fit_n_log_n(dc_summary)

    print(f"\nFitted model: T(n) = {c:.12e} * n * log2(n)")
    print(f"R-squared: {r_squared:.6f}")

    emst_summary = summarize_emst()
    write_summary("emst_analysis.csv", emst_summary)

    print("\nEMST BENCHMARK")
    print("-" * 90)

    for row in emst_summary:
        print(
            f"n={row['n']:>4}, "
            f"Delaunay+Kruskal={row['mean_delaunay_kruskal']:.6f}s, "
            f"Prim={row['mean_prim']:.6f}s, "
            f"Delaunay edges={row['mean_delaunay_edges']:.1f}, "
            f"Complete edges={row['complete_graph_edges']}"
        )

    print("\nAnalysis files saved in experiments/results/")


if __name__ == "__main__":
    main()
