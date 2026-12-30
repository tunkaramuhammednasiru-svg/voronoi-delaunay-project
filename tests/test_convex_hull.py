
from src.geometry import Point
from src.convex_hull import (
    convex_hull_indices,
    hull_edges,
    is_counterclockwise,
)


def test_square_hull():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(1, 1, 2),
        Point(0, 1, 3),
    ]

    hull = convex_hull_indices(points)

    assert len(hull) == 4

    assert set(hull) == {0, 1, 2, 3}

    assert is_counterclockwise(
        points,
        hull
    )


def test_interior_point_excluded():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1),
        Point(4, 4, 2),
        Point(0, 4, 3),
        Point(2, 2, 4),
    ]

    hull = convex_hull_indices(points)

    assert set(hull) == {0, 1, 2, 3}

    assert 4 not in hull


def test_collinear_points():

    points = [
        Point(0, 0, 0),
        Point(1, 1, 1),
        Point(2, 2, 2),
        Point(3, 3, 3),
    ]

    hull = convex_hull_indices(points)

    assert len(hull) == 2

    assert set(hull) == {0, 3}


def test_vertical_collinear_points():

    points = [
        Point(2, 0, 0),
        Point(2, 1, 1),
        Point(2, 2, 2),
        Point(2, 5, 3),
    ]

    hull = convex_hull_indices(points)

    assert set(hull) == {0, 3}


def test_two_points():

    points = [
        Point(0, 0, 0),
        Point(4, 3, 1),
    ]

    hull = convex_hull_indices(points)

    assert hull == [0, 1]


def test_one_point():

    points = [
        Point(4, 5, 0),
    ]

    hull = convex_hull_indices(points)

    assert hull == [0]


def test_empty_points():

    assert convex_hull_indices([]) == []


def test_duplicate_coordinates():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1),
        Point(4, 4, 2),
        Point(0, 4, 3),
        Point(0, 0, 4),
    ]

    hull = convex_hull_indices(points)

    assert len(hull) == 4


def test_subset_indices():

    points = [
        Point(100, 100, 0),
        Point(0, 0, 1),
        Point(4, 0, 2),
        Point(4, 4, 3),
        Point(0, 4, 4),
        Point(2, 2, 5),
    ]

    subset = [1, 2, 3, 4, 5]

    hull = convex_hull_indices(
        points,
        subset
    )

    assert set(hull) == {1, 2, 3, 4}


def test_hull_edges_square():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(1, 1, 2),
        Point(0, 1, 3),
    ]

    hull = convex_hull_indices(points)

    edges = hull_edges(hull)

    assert len(edges) == 4


def test_invalid_index():

    points = [
        Point(0, 0, 0),
        Point(1, 1, 1),
    ]

    try:

        convex_hull_indices(
            points,
            [0, 5]
        )

    except IndexError:
        pass

    else:
        raise AssertionError(
            "Expected IndexError"
        )
