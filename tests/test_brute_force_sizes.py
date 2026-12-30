
import random

from experiments.correctness_comparison import compare_voronoi


def test_random_small_voronoi_datasets():
    sizes = [10, 25, 50]

    for n in sizes:
        rng = random.Random(20261217 + n)

        points = []
        seen = set()

        while len(points) < n:
            point = (
                round(rng.uniform(0, 1000), 6),
                round(rng.uniform(0, 1000), 6),
            )

            if point not in seen:
                seen.add(point)
                points.append(point)

        report = compare_voronoi(points)

        assert report["valid"], (
            f"Failed for n={n}: "
            f"missing={report['missing_adjacencies']}, "
            f"unexpected={report['unexpected_adjacencies']}"
        )
