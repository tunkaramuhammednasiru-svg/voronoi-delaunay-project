import pytest

from src.geometry import Point
from src.predicates import (
    incircle_determinant,
    point_in_circumcircle,
    point_on_circumcircle,
)


def test_point_inside_circumcircle():
    # Right triangle with circumcenter (1, 1)
    # and circumradius sqrt(2).
    a = Point(0, 0)
    b = Point(2, 0)
    c = Point(0, 2)

    d = Point(1, 1)

    assert point_in_circumcircle(a, b, c, d)


def test_point_outside_circumcircle():
    a = Point(0, 0)
    b = Point(2, 0)
    c = Point(0, 2)

    d = Point(3, 3)

    assert not point_in_circumcircle(a, b, c, d)
    assert not point_on_circumcircle(a, b, c, d)


def test_point_on_circumcircle():
    a = Point(0, 0)
    b = Point(2, 0)
    c = Point(0, 2)

    # (2, 2) is also on this triangle's circumcircle.
    d = Point(2, 2)

    assert point_on_circumcircle(a, b, c, d)


def test_clockwise_triangle_gives_same_inside_result():
    a = Point(0, 0)
    b = Point(0, 2)
    c = Point(2, 0)

    d = Point(1, 1)

    assert point_in_circumcircle(a, b, c, d)


def test_collinear_triangle_raises_error():
    a = Point(0, 0)
    b = Point(1, 1)
    c = Point(2, 2)
    d = Point(1, 0)

    with pytest.raises(ValueError):
        point_in_circumcircle(a, b, c, d)


def test_determinant_is_zero_for_cocircular_point():
    a = Point(0, 0)
    b = Point(2, 0)
    c = Point(0, 2)
    d = Point(2, 2)

    assert abs(incircle_determinant(a, b, c, d)) < 1e-9



from src.predicates import is_delaunay_triangle


def test_delaunay_triangle_with_no_other_points_inside():
    points = [
        Point(0, 0),
        Point(2, 0),
        Point(0, 2),
        Point(5, 5),
    ]

    assert is_delaunay_triangle(
        points,
        (0, 1, 2),
        [0, 1, 2, 3]
    )


def test_non_delaunay_triangle_with_inside_point():
    points = [
        Point(0, 0),
        Point(2, 0),
        Point(0, 2),
        Point(1, 1),
    ]

    assert not is_delaunay_triangle(
        points,
        (0, 1, 2),
        [0, 1, 2, 3]
    )


def test_cocircular_point_is_not_strictly_inside():
    points = [
        Point(0, 0),
        Point(2, 0),
        Point(0, 2),
        Point(2, 2),
    ]

    assert is_delaunay_triangle(
        points,
        (0, 1, 2),
        [0, 1, 2, 3]
    )