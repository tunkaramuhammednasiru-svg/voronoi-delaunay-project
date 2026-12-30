
import csv
from pathlib import Path

import matplotlib.pyplot as plt


RESULTS_DIR = Path("experiments/results")


def read_csv(filename):
    with (RESULTS_DIR / filename).open(
        "r", newline="", encoding="utf-8"
    ) as file:
        return list(csv.DictReader(file))


def plot_dc():
    rows = read_csv("dc_analysis.csv")

    n = [int(row["n"]) for row in rows]
    times = [float(row["mean_seconds"]) for row in rows]

    plt.figure()
    plt.plot(n, times, marker="o")
    plt.xscale("log")
    plt.yscale("log")
    plt.xlabel("Number of points (n)")
    plt.ylabel("Mean execution time (seconds)")
    plt.title("Divide-and-Conquer Delaunay Performance")
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "dc_performance.png")
    plt.close()


def plot_emst():
    rows = read_csv("emst_analysis.csv")

    n = [int(row["n"]) for row in rows]

    kruskal = [
        float(row["mean_delaunay_kruskal"])
        for row in rows
    ]

    prim = [
        float(row["mean_prim"])
        for row in rows
    ]

    plt.figure()
    plt.plot(n, kruskal, marker="o", label="Delaunay + Kruskal")
    plt.plot(n, prim, marker="s", label="Complete-graph Prim")
    plt.xlabel("Number of points (n)")
    plt.ylabel("Mean execution time (seconds)")
    plt.title("EMST Algorithm Performance Comparison")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "emst_performance.png")
    plt.close()


def main():
    plot_dc()
    plot_emst()

    print("Graphs generated:")
    print(RESULTS_DIR / "dc_performance.png")
    print(RESULTS_DIR / "emst_performance.png")


if __name__ == "__main__":
    main()
