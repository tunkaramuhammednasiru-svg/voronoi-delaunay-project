
from experiments.correctness_comparison import compare_voronoi


def test_voronoi_matches_brute_force_reference():
    points = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 3.0),
        (0.0, 3.0),
        (2.0, 1.0),
        (1.0, 2.0),
        (3.0, 2.0),
    ]

    report = compare_voronoi(points)

    assert report["valid"], (
        f"Missing: {report['missing_adjacencies']}; "
        f"Unexpected: {report['unexpected_adjacencies']}"
    )
