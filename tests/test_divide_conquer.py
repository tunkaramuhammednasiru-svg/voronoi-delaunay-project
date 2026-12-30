
from src.geometry import Point
from src.divide_conquer import (
    divide_and_conquer_framework,
    sort_point_indices,
)


def make_points(n):

    return [
        Point(
            float((i * 7) % 19),
            float((i * 11) % 23),
            i
        )
        for i in range(n)
    ]


def test_sort_indices_by_x_then_y():

    points = [
        Point(5, 2, 0),
        Point(1, 8, 1),
        Point(1, 3, 2),
        Point(3, 4, 3),
    ]

    result = sort_point_indices(
        points,
        [0, 1, 2, 3]
    )

    assert result == [2, 1, 3, 0]


def test_empty_input():

    result = divide_and_conquer_framework([])

    assert result.vertices == ()
    assert result.triangles == ()
    assert result.edges == ()
    assert result.hull == ()


def test_one_point():

    points = [
        Point(5, 7, 0)
    ]

    result = divide_and_conquer_framework(points)

    assert result.vertices == (0,)
    assert result.triangles == ()
    assert result.edges == ()


def test_two_points():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1)
    ]

    result = divide_and_conquer_framework(points)

    assert result.edges == ((0, 1),)
    assert result.triangles == ()


def test_three_points():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1),
        Point(2, 3, 2)
    ]

    result = divide_and_conquer_framework(points)

    assert len(result.triangles) == 1
    assert len(result.edges) == 3


def test_four_points_split_recursively():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(2, 1, 2),
        Point(3, 2, 3)
    ]

    result = divide_and_conquer_framework(points)

    assert set(result.vertices) == {0, 1, 2, 3}

    # Two subproblems of 2 points each.
    # Placeholder merge has no cross-boundary edge.
    assert result.split_depth == 1


def test_eight_points_recursion_depth():

    points = make_points(8)

    result = divide_and_conquer_framework(points)

    assert len(result.vertices) == 8

    # 8 -> 4 -> 2
    assert result.split_depth == 2


def test_large_subset_coverage():

    points = make_points(100)

    result = divide_and_conquer_framework(points)

    assert len(result.vertices) == 100

    assert set(result.vertices) == set(range(100))


def test_recursive_split_is_balanced():

    points = make_points(17)

    sorted_indices = sort_point_indices(
        points,
        list(range(len(points)))
    )

    middle = len(sorted_indices) // 2

    left = sorted_indices[:middle]
    right = sorted_indices[middle:]

    assert len(left) == 8
    assert len(right) == 9

    assert abs(len(left) - len(right)) <= 1


def test_subset_indices_preserved():

    points = [
        Point(100, 100, 0),
        Point(0, 0, 1),
        Point(50, 20, 2),
        Point(1, 1, 3),
        Point(80, 30, 4),
        Point(2, 2, 5),
    ]

    subset = [1, 3, 5]

    result = divide_and_conquer_framework(
        points,
        subset
    )

    assert set(result.vertices) == {1, 3, 5}
