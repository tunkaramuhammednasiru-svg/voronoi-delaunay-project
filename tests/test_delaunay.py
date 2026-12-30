import pytest

from src.geometry import Point
from src.delaunay import (
    bowyer_watson,
    delaunay_edges,
)


def test_three_non_collinear_points():
    points = [
        Point(0, 0),
        Point(4, 0),
        Point(0, 3),
    ]

    triangles = bowyer_watson(points)

    assert len(triangles) == 1

    triangle = triangles[0]

    assert set(triangle) == {0, 1, 2}


def test_square_produces_two_triangles():
    points = [
        Point(0, 0),
        Point(1, 0),
        Point(1, 1),
        Point(0, 1),
    ]

    triangles = bowyer_watson(points)

    assert len(triangles) == 2

    edges = delaunay_edges(points, triangles)

    assert len(edges) == 5

    # A square triangulation has 4 boundary edges
    # and 1 diagonal.
    assert len(edges) == 5


def test_all_points_are_used():
    points = [
        Point(0, 0),
        Point(4, 0),
        Point(4, 4),
        Point(0, 4),
        Point(2, 1),
        Point(2, 3),
    ]

    triangles = bowyer_watson(points)

    used = {
        vertex
        for triangle in triangles
        for vertex in triangle
    }

    assert used == set(range(len(points)))


def test_collinear_points():
    points = [
        Point(2, 2),
        Point(0, 0),
        Point(3, 3),
        Point(1, 1),
    ]

    triangles = bowyer_watson(points)

    assert triangles == []

    edges = delaunay_edges(points)

    assert len(edges) == 3


def test_duplicate_points_are_rejected():
    points = [
        Point(0, 0),
        Point(1, 1),
        Point(0, 0),
    ]

    with pytest.raises(ValueError):
        bowyer_watson(points)


def test_nearly_collinear_points():
    points = [
        Point(0, 0),
        Point(0.5, 1e-12),
        Point(1, 0),
    ]

    triangles = bowyer_watson(points)

    assert len(triangles) == 1


def test_random_points():
    import random

    random.seed(42)

    points = [
        Point(
            random.random(),
            random.random(),
        )
        for _ in range(30)
    ]

    triangles = bowyer_watson(points)

    assert len(triangles) > 0

    used = {
        vertex
        for triangle in triangles
        for vertex in triangle
    }

    assert used == set(range(30))


def test_delaunay_edge_count():
    points = [
        Point(0, 0),
        Point(2, 0),
        Point(2, 2),
        Point(0, 2),
    ]

    triangles = bowyer_watson(points)

    edges = delaunay_edges(points, triangles)

    assert len(edges) == 5