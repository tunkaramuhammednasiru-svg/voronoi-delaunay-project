from src.geometry import Point
from src.brute_force import (
    brute_force_voronoi,
    clip_polygon
)


def test_clip_polygon():

    polygon = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4)
    ]

    # Keep the half-plane x <= 2
    clipped = clip_polygon(
        polygon,
        A=1,
        B=0,
        C=2
    )

    assert len(clipped) >= 3

    for x, y in clipped:

        assert x <= 2 + 1e-8


def test_voronoi_two_points():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1)
    ]

    cells = brute_force_voronoi(points)

    assert 0 in cells
    assert 1 in cells

    assert len(cells[0]) >= 3
    assert len(cells[1]) >= 3


def test_voronoi_three_points():

    points = [
        Point(0, 0, 0),
        Point(4, 0, 1),
        Point(2, 4, 2)
    ]

    cells = brute_force_voronoi(points)

    assert len(cells) == 3

    for site in points:

        assert len(cells[site.id]) >= 3


def test_voronoi_all_cells():

    points = [
        Point(2, 3, 0),
        Point(5, 7, 1),
        Point(8, 2, 2),
        Point(4, 1, 3),
        Point(7, 6, 4),
        Point(1, 8, 5),
        Point(9, 9, 6)
    ]

    cells = brute_force_voronoi(points)

    assert len(cells) == len(points)

    for site in points:

        assert cells[site.id] is not None