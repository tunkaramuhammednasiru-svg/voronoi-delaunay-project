
import pytest

from src.voronoi import (
    construct_voronoi,
    circumcenter,
)
from src.dc_delaunay import divide_conquer_delaunay


def test_circumcenter_of_right_triangle():
    center = circumcenter(
        (0, 0),
        (4, 0),
        (0, 4),
    )

    assert center == pytest.approx((2, 2))


def test_circumcenter_equidistance():
    a = (0, 0)
    b = (4, 0)
    c = (0, 4)

    ox, oy = circumcenter(a, b, c)

    distances_squared = [
        (ox - x) ** 2 + (oy - y) ** 2
        for x, y in (a, b, c)
    ]

    assert distances_squared[0] == pytest.approx(
        distances_squared[1]
    )

    assert distances_squared[1] == pytest.approx(
        distances_squared[2]
    )


def test_collinear_circumcenter_rejected():
    with pytest.raises(ValueError):
        circumcenter(
            (0, 0),
            (1, 1),
            (2, 2),
        )



def test_square_voronoi_dual():
    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
    ]

    delaunay = divide_conquer_delaunay(points)

    voronoi = construct_voronoi(
        points,
        delaunay,
    )

    # The two Delaunay triangles share one circumcentre.
    assert len(voronoi.vertices) == 1

    assert voronoi.vertices[0].x == pytest.approx(2)
    assert voronoi.vertices[0].y == pytest.approx(2)

    # The shared diagonal is dual to a zero-length edge.
    assert len(voronoi.segments) == 0

    # Four hull edges produce four unbounded rays.
    assert len(voronoi.rays) == 4

def test_non_cocircular_adjacent_triangles_remain_distinct():
    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
        (2, 1),
    ]

    delaunay = divide_conquer_delaunay(points)

    voronoi = construct_voronoi(
        points,
        delaunay,
    )

    # At least one finite dual edge should exist.
    assert len(voronoi.segments) > 0

    # Every segment must connect distinct canonical vertices.
    for segment in voronoi.segments:
        assert segment.start != segment.end


def test_interior_delaunay_edge_has_finite_dual():
    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
        (2, 1),
    ]

    delaunay = divide_conquer_delaunay(points)

    voronoi = construct_voronoi(
        points,
        delaunay,
    )

    assert len(voronoi.vertices) == len(delaunay.triangles)

    assert len(voronoi.segments) > 0

    for segment in voronoi.segments:
        assert segment.start != segment.end


def test_hull_edges_produce_rays():
    points = [
        (0, 0),
        (5, 0),
        (5, 5),
        (0, 5),
        (2, 2),
    ]

    delaunay = divide_conquer_delaunay(points)

    voronoi = construct_voronoi(
        points,
        delaunay,
    )

    # Every convex-hull edge has one incident triangle.
    assert len(voronoi.rays) == 4


def test_ray_directions_are_unit_vectors():
    points = [
        (0, 0),
        (5, 0),
        (5, 5),
        (0, 5),
        (2, 2),
    ]

    delaunay = divide_conquer_delaunay(points)

    voronoi = construct_voronoi(
        points,
        delaunay,
    )

    for ray in voronoi.rays:

        dx, dy = ray.direction

        assert dx * dx + dy * dy == pytest.approx(1.0)
