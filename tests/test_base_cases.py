
import pytest

from src.geometry import Point, orientation
from src.base_cases import triangulate_base_case


def test_empty_subset():

    points = []

    result = triangulate_base_case(
        points,
        []
    )

    assert result.vertices == ()
    assert result.triangles == ()
    assert result.edges == ()
    assert result.hull == ()


def test_single_point():

    points = [
        Point(5, 7, 0)
    ]

    result = triangulate_base_case(
        points,
        [0]
    )

    assert result.vertices == (0,)
    assert result.triangles == ()
    assert result.edges == ()
    assert result.hull == (0,)


def test_two_points():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1)
    ]

    result = triangulate_base_case(
        points,
        [0, 1]
    )

    assert result.triangles == ()
    assert result.edges == ((0, 1),)
    assert set(result.hull) == {0, 1}


def test_two_points_input_order_reversed():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1)
    ]

    result = triangulate_base_case(
        points,
        [1, 0]
    )

    assert result.edges == ((0, 1),)


def test_three_non_collinear_points():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1),
        Point(2, 3, 2)
    ]

    result = triangulate_base_case(
        points,
        [0, 1, 2]
    )

    assert len(result.triangles) == 1
    assert len(result.edges) == 3
    assert len(result.hull) == 3


def test_triangle_orientation_is_ccw():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1),
        Point(2, 3, 2)
    ]

    result = triangulate_base_case(
        points,
        [0, 2, 1]
    )

    a, b, c = result.triangles[0]

    assert orientation(
        points[a],
        points[b],
        points[c]
    ) > 0


def test_three_collinear_points():

    points = [
        Point(0, 0, 0),
        Point(1, 1, 1),
        Point(2, 2, 2)
    ]

    result = triangulate_base_case(
        points,
        [2, 0, 1]
    )

    assert result.triangles == ()

    assert result.edges == (
        (0, 1),
        (1, 2)
    )

    assert result.hull == (0, 2)


def test_nonconsecutive_original_indices():

    points = [
        Point(99, 99, 0),
        Point(0, 0, 1),
        Point(99, 0, 2),
        Point(4, 0, 3),
        Point(2, 3, 4)
    ]

    result = triangulate_base_case(
        points,
        [3, 1, 4]
    )

    # Returned values must be original indices.
    assert set(result.vertices) == {1, 3, 4}

    assert len(result.triangles) == 1

    assert set(result.triangles[0]) == {1, 3, 4}


def test_more_than_three_points_rejected():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(1, 1, 2),
        Point(0, 1, 3)
    ]

    with pytest.raises(ValueError):

        triangulate_base_case(
            points,
            [0, 1, 2, 3]
        )


def test_duplicate_indices_rejected():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(0, 1, 2)
    ]

    with pytest.raises(ValueError):

        triangulate_base_case(
            points,
            [0, 1, 1]
        )


def test_duplicate_coordinates_rejected():

    points = [
        Point(0, 0, 0),
        Point(0, 0, 1),
        Point(1, 1, 2)
    ]

    with pytest.raises(ValueError):

        triangulate_base_case(
            points,
            [0, 1, 2]
        )


def test_invalid_index_rejected():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1)
    ]

    with pytest.raises(IndexError):

        triangulate_base_case(
            points,
            [0, 5]
        )
