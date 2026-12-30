from src.geometry import Point
from src.tangent import lower_chain, find_lower_common_tangent


def test_lower_chain_of_square():
    points = [
        Point(0, 0),  # 0
        Point(0, 2),  # 1
        Point(2, 0),  # 2
        Point(2, 2),  # 3
    ]

    chain = lower_chain(points, [0, 1, 2, 3])

    assert chain == [0, 2]


def test_lower_tangent_between_two_squares():
    points = [
        Point(0, 0),  # 0 left bottom-left
        Point(0, 2),  # 1 left top-left
        Point(1, 0),  # 2 left bottom-right
        Point(1, 2),  # 3 left top-right

        Point(3, 0),  # 4 right bottom-left
        Point(3, 2),  # 5 right top-left
        Point(4, 0),  # 6 right bottom-right
        Point(4, 2),  # 7 right top-right
    ]

    left_hull = [0, 1, 2, 3]
    right_hull = [4, 5, 6, 7]

    tangent = find_lower_common_tangent(
        points,
        left_hull,
        right_hull
    )

    left_vertex, right_vertex = tangent

    # The lower tangent must connect the bottom vertices.
    assert points[left_vertex].y == 0
    assert points[right_vertex].y == 0

    # It must connect a point from each hull.
    assert left_vertex in left_hull
    assert right_vertex in right_hull


def test_lower_tangent_between_triangles():
    points = [
        Point(0, 0),
        Point(1, 2),
        Point(2, 0),

        Point(4, 0),
        Point(5, 2),
        Point(6, 0),
    ]

    left_hull = [0, 1, 2]
    right_hull = [3, 4, 5]

    tangent = find_lower_common_tangent(
        points,
        left_hull,
        right_hull
    )

    left_vertex, right_vertex = tangent

    assert left_vertex in left_hull
    assert right_vertex in right_hull

    assert points[left_vertex].y == 0
    assert points[right_vertex].y == 0


def test_lower_tangent_with_interior_points_excluded():
    points = [
        Point(0, 0),
        Point(0, 4),
        Point(2, 0),
        Point(2, 4),
        Point(1, 2),  # interior point

        Point(5, 0),
        Point(5, 4),
        Point(7, 0),
        Point(7, 4),
        Point(6, 2),  # interior point
    ]

    left_hull = [0, 1, 2, 3]
    right_hull = [5, 6, 7, 8]

    tangent = find_lower_common_tangent(
        points,
        left_hull,
        right_hull
    )

    left_vertex, right_vertex = tangent

    assert left_vertex in left_hull
    assert right_vertex in right_hull

    assert points[left_vertex].y == 0
    assert points[right_vertex].y == 0


from src.tangent import upper_chain, find_upper_common_tangent


def test_upper_chain_of_square():
    points = [
        Point(0, 0),  # 0
        Point(0, 2),  # 1
        Point(2, 0),  # 2
        Point(2, 2),  # 3
    ]

    chain = upper_chain(points, [0, 1, 2, 3])

    assert chain == [1, 3]


def test_upper_tangent_between_two_squares():
    points = [
        Point(0, 0),  # 0 left bottom-left
        Point(0, 2),  # 1 left top-left
        Point(1, 0),  # 2 left bottom-right
        Point(1, 2),  # 3 left top-right

        Point(3, 0),  # 4 right bottom-left
        Point(3, 2),  # 5 right top-left
        Point(4, 0),  # 6 right bottom-right
        Point(4, 2),  # 7 right top-right
    ]

    left_hull = [0, 1, 2, 3]
    right_hull = [4, 5, 6, 7]

    tangent = find_upper_common_tangent(
        points,
        left_hull,
        right_hull
    )

    left_vertex, right_vertex = tangent

    assert left_vertex in left_hull
    assert right_vertex in right_hull

    assert points[left_vertex].y == 2
    assert points[right_vertex].y == 2


def test_upper_tangent_between_triangles():
    points = [
        Point(0, 0),
        Point(1, 3),
        Point(2, 0),

        Point(4, 0),
        Point(5, 3),
        Point(6, 0),
    ]

    left_hull = [0, 1, 2]
    right_hull = [3, 4, 5]

    tangent = find_upper_common_tangent(
        points,
        left_hull,
        right_hull
    )

    left_vertex, right_vertex = tangent

    assert left_vertex in left_hull
    assert right_vertex in right_hull

    assert points[left_vertex].y == 3
    assert points[right_vertex].y == 3

def test_both_tangents_are_supporting_lines():
    from src.tangent import (
        find_lower_common_tangent,
        find_upper_common_tangent,
        validate_common_tangent,
    )

    points = [
        Point(0, 0),
        Point(0, 2),
        Point(1, 0),
        Point(1, 2),

        Point(3, 0),
        Point(3, 2),
        Point(4, 0),
        Point(4, 2),
    ]

    left_hull = [0, 1, 2, 3]
    right_hull = [4, 5, 6, 7]

    lower = find_lower_common_tangent(
        points, left_hull, right_hull
    )

    upper = find_upper_common_tangent(
        points, left_hull, right_hull
    )

    assert validate_common_tangent(
        points, left_hull, right_hull, lower, "lower"
    )

    assert validate_common_tangent(
        points, left_hull, right_hull, upper, "upper"
    )