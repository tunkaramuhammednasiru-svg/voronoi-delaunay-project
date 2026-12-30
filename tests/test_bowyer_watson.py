import pytest

from src.geometry import Point, orientation
from src.bowyer_watson import (
    bowyer_watson,
    extract_delaunay_edges,
    _inside_circumcircle,
)


def test_three_non_collinear_points():

    points = [
        Point(0, 0),
        Point(4, 0),
        Point(2, 3)
    ]

    triangles = bowyer_watson(points)

    assert len(triangles) == 1


def test_triangle_orientation_is_ccw():

    points = [
        Point(0, 0),
        Point(4, 0),
        Point(2, 3)
    ]

    triangles = bowyer_watson(points)

    for i, j, k in triangles:

        assert orientation(
            points[i],
            points[j],
            points[k]
        ) > 0


def test_four_points_produce_two_triangles():

    points = [
        Point(0, 0),
        Point(4, 0),
        Point(4, 3),
        Point(0, 4)
    ]

    triangles = bowyer_watson(points)

    assert len(triangles) == 2


def test_delaunay_edges_are_unique():

    points = [
        Point(0, 0),
        Point(4, 0),
        Point(4, 3),
        Point(0, 4)
    ]

    triangles = bowyer_watson(points)

    edges = extract_delaunay_edges(points, triangles)

    assert len(edges) == len(set(edges))

    for u, v in edges:
        assert u < v


def test_empty_circumcircle_property():

    points = [
        Point(0, 0),
        Point(5, 0),
        Point(4, 4),
        Point(1, 5),
        Point(2, 2)
    ]

    triangles = bowyer_watson(points)

    for i, j, k in triangles:

        a = points[i]
        b = points[j]
        c = points[k]

        for index, p in enumerate(points):

            if index in (i, j, k):
                continue

            assert not _inside_circumcircle(
                a, b, c, p
            )


def test_collinear_points():

    points = [
        Point(0, 0),
        Point(1, 1),
        Point(2, 2),
        Point(3, 3)
    ]

    triangles = bowyer_watson(points)

    assert triangles == []

    edges = extract_delaunay_edges(points, triangles)

    assert len(edges) == 3


def test_duplicate_points_raise_error():

    points = [
        Point(0, 0),
        Point(1, 1),
        Point(1, 1)
    ]

    with pytest.raises(ValueError):
        bowyer_watson(points)


def test_fewer_than_three_points():

    points = [
        Point(0, 0),
        Point(1, 1)
    ]

    assert bowyer_watson(points) == []