
"""
Compare the independent brute-force Voronoi reference
with the Delaunay-derived Voronoi diagram.
"""

from src.dc_delaunay import divide_conquer_delaunay
from src.voronoi import construct_voronoi

from experiments.brute_force_reference import (
    brute_force_voronoi,
    extract_voronoi_adjacencies,
)


def compare_voronoi(points):
    # Independent reference.
    reference_cells = brute_force_voronoi(points)

    reference_edges = extract_voronoi_adjacencies(
        points,
        reference_cells,
    )

    # Divide-and-conquer Delaunay construction.
    delaunay_result = divide_conquer_delaunay(points)

    # Construct the Voronoi dual.
    voronoi_result = construct_voronoi(
        points,
        delaunay_result,
    )

    # Only finite segments and unbounded rays represent
    # positive-length Voronoi boundaries.
    computed_edges = {
        tuple(sorted(segment.delaunay_edge))
        for segment in voronoi_result.segments
    }

    computed_edges.update(
        tuple(sorted(ray.delaunay_edge))
        for ray in voronoi_result.rays
    )

    missing = reference_edges - computed_edges
    unexpected = computed_edges - reference_edges

    return {
        "valid": not missing and not unexpected,
        "point_count": len(points),
        "reference_adjacencies": len(reference_edges),
        "computed_adjacencies": len(computed_edges),
        "missing_adjacencies": sorted(missing),
        "unexpected_adjacencies": sorted(unexpected),
    }


if __name__ == "__main__":
    sample_points = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 3.0),
        (0.0, 3.0),
        (2.0, 1.0),
        (1.0, 2.0),
        (3.0, 2.0),
    ]

    report = compare_voronoi(sample_points)

    print("Voronoi correctness comparison")
    print("--------------------------------")
    print("Number of sites:", report["point_count"])
    print("Reference adjacencies:", report["reference_adjacencies"])
    print("Computed adjacencies:", report["computed_adjacencies"])
    print("Missing:", report["missing_adjacencies"])
    print("Unexpected:", report["unexpected_adjacencies"])
    print("Comparison passed:", report["valid"])
