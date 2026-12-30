import math

from src.geometry import (
    Point,
    distance,
    distance_squared,
    orientation,
    orientation_sign,
    circumcenter,
    point_in_circumcircle,
    are_collinear,
    make_ccw,
)


# ---------------------------------------------------------
# Test 1: Distance
# ---------------------------------------------------------

def test_distance():
    p = Point(0, 0)
    q = Point(3, 4)

    assert distance(p, q) == 5.0
    assert distance_squared(p, q) == 25.0


# ---------------------------------------------------------
# Test 2: Orientation
# ---------------------------------------------------------

def test_counterclockwise_orientation():
    a = Point(0, 0)
    b = Point(4, 0)
    c = Point(2, 3)

    assert orientation(a, b, c) > 0
    assert orientation_sign(a, b, c) == 1


def test_clockwise_orientation():
    a = Point(0, 0)
    b = Point(4, 0)
    c = Point(2, -3)

    assert orientation(a, b, c) < 0
    assert orientation_sign(a, b, c) == -1


def test_collinear_orientation():
    a = Point(0, 0)
    b = Point(2, 2)
    c = Point(4, 4)

    assert orientation_sign(a, b, c) == 0
    assert are_collinear(a, b, c)


# ---------------------------------------------------------
# Test 3: Circumcenter
# ---------------------------------------------------------

def test_circumcenter():
    a = Point(0, 0)
    b = Point(4, 0)
    c = Point(0, 4)

    center = circumcenter(a, b, c)

    assert center is not None

    assert math.isclose(center.x, 2.0)
    assert math.isclose(center.y, 2.0)


def test_circumcenter_collinear():
    a = Point(0, 0)
    b = Point(2, 2)
    c = Point(4, 4)

    center = circumcenter(a, b, c)

    assert center is None


# ---------------------------------------------------------
# Test 4: Incircle
# ---------------------------------------------------------

def test_point_inside_circumcircle():
    a = Point(0, 0)
    b = Point(4, 0)
    c = Point(0, 4)

    d = Point(1, 1)

    a, b, c = make_ccw(a, b, c)

    assert point_in_circumcircle(a, b, c, d)


def test_point_outside_circumcircle():
    a = Point(0, 0)
    b = Point(4, 0)
    c = Point(0, 4)

    d = Point(10, 10)

    a, b, c = make_ccw(a, b, c)

    assert not point_in_circumcircle(a, b, c, d)


# ---------------------------------------------------------
# Test 5: Make triangle counterclockwise
# ---------------------------------------------------------

def test_make_ccw():
    a = Point(0, 0)
    b = Point(0, 4)
    c = Point(4, 0)

    a, b, c = make_ccw(a, b, c)

    assert orientation(a, b, c) > 0