import math
import random

from src.dc_delaunay import divide_conquer_delaunay


def _cross(a, b, c):
    return (
        (b[0] - a[0]) * (c[1] - a[1])
        - (b[1] - a[1]) * (c[0] - a[0])
    )


def test_square():
    points = [
        (0, 0),
        (2, 0),
        (2, 2),
        (0, 2),
    ]

    result = divide_conquer_delaunay(points)

    assert len(result.triangles) == 2
    assert len(result.edges) == 5


def test_triangle():
    points = [
        (0, 0),
        (3, 0),
        (0, 2),
    ]

    result = divide_conquer_delaunay(points)

    assert len(result.triangles) == 1
    assert len(result.edges) == 3


def test_collinear_chain():
    points = [
        (float(i), 3.0 * i)
        for i in range(12)
    ]

    result = divide_conquer_delaunay(points)

    assert result.triangles == []
    assert len(result.edges) == 11


def test_random_sets():
    for n in (4, 10, 30, 100):

        random.seed(400 + n)

        points = [
            (random.random(), random.random())
            for _ in range(n)
        ]

        result = divide_conquer_delaunay(points)

        assert len(result.triangles) > 0

        for a, b, c in result.triangles:
            assert _cross(
                points[a],
                points[b],
                points[c],
            ) > 0


def test_cocircular_points():
    points = [
        (
            math.cos(2 * math.pi * i / 8),
            math.sin(2 * math.pi * i / 8),
        )
        for i in range(8)
    ]

    result = divide_conquer_delaunay(points)

    assert len(result.triangles) == 6
    assert len(result.edges) == 13


def test_equal_x_coordinates():
    random.seed(12)

    points = (
        [(0, random.random()) for _ in range(8)]
        + [(1, random.random()) for _ in range(8)]
    )

    result = divide_conquer_delaunay(points)

    assert len(result.triangles) == 14


def test_duplicate_rejected():
    points = [
        (0, 0),
        (1, 1),
        (0, 0),
    ]

    try:
        divide_conquer_delaunay(points)

    except ValueError:
        return

    assert False, "Duplicate coordinates should be rejected."


def test_empty_and_single_point():
    assert divide_conquer_delaunay([]).edges == []

    assert divide_conquer_delaunay(
        [(2, 3)]
    ).triangles == []


def test_collinear_edges_are_adjacent_chain():
    points = [
        (float(i), float(2 * i))
        for i in range(9)
    ]

    result = divide_conquer_delaunay(points)

    expected = {
        (i, i + 1)
        for i in range(8)
    }

    assert set(result.edges) == expected


def test_two_points_return_one_edge():
    result = divide_conquer_delaunay(
        [(4, 1), (-2, 3)]
    )

    assert result.triangles == []
    assert result.edges == [(0, 1)]


def _incircle(a, b, c, d):
    ax, ay = a[0] - d[0], a[1] - d[1]
    bx, by = b[0] - d[0], b[1] - d[1]
    cx, cy = c[0] - d[0], c[1] - d[1]

    determinant = (
        (ax * ax + ay * ay) * (bx * cy - cx * by)
        + (bx * bx + by * by) * (cx * ay - ax * cy)
        + (cx * cx + cy * cy) * (ax * by - bx * ay)
    )

    if _cross(a, b, c) < 0:
        determinant = -determinant

    return determinant > 1e-10


def test_empty_circumcircle_random_small_sets():
    for n in (20, 50, 100):

        for seed in range(3):

            random.seed(n * 100 + seed)

            points = [
                (random.random(), random.random())
                for _ in range(n)
            ]

            result = divide_conquer_delaunay(points)

            for triangle in result.triangles:

                a, b, c = (
                    points[i]
                    for i in triangle
                )

                for j, p in enumerate(points):

                    if j not in triangle:
                        assert not _incircle(a, b, c, p)