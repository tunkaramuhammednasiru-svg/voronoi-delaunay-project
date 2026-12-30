
import pytest

from src.validation import validate_delaunay


class FakeDelaunayResult:
    def __init__(self, triangles):
        self.triangles = triangles

        self.edges = sorted({
            tuple(sorted(edge))
            for triangle in triangles
            for edge in (
                (triangle[0], triangle[1]),
                (triangle[1], triangle[2]),
                (triangle[2], triangle[0]),
            )
        })


def test_valid_single_triangle():

    points = [
        (0, 0),
        (4, 0),
        (2, 3),
    ]

    result = FakeDelaunayResult([
        (0, 1, 2),
    ])

    report = validate_delaunay(points, result)

    assert report["valid"]
    assert report["vertices"] == 3
    assert report["edges"] == 3
    assert report["triangles"] == 1


def test_valid_square_triangulation():

    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
    ]

    result = FakeDelaunayResult([
        (0, 1, 2),
        (0, 2, 3),
    ])

    report = validate_delaunay(points, result)

    assert report["valid"]
    assert report["vertices"] == 4
    assert report["edges"] == 5
    assert report["triangles"] == 2


def test_reject_clockwise_triangle():

    points = [
        (0, 0),
        (4, 0),
        (2, 3),
    ]

    result = FakeDelaunayResult([
        (0, 2, 1),
    ])

    with pytest.raises(ValueError):
        validate_delaunay(points, result)


def test_reject_duplicate_triangle():

    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
    ]

    result = FakeDelaunayResult([
        (0, 1, 2),
        (0, 2, 3),
        (0, 1, 2),
    ])

    with pytest.raises(ValueError):
        validate_delaunay(points, result)


def test_reject_non_delaunay_triangulation():

    # The diagonal from 1 to 3 is not Delaunay for this
    # particular quadrilateral.
    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 5),
    ]

    result = FakeDelaunayResult([
        (0, 1, 3),
        (1, 2, 3),
    ])

    with pytest.raises(ValueError):
        validate_delaunay(points, result)


def test_cocircular_square_is_allowed():

    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
    ]

    result = FakeDelaunayResult([
        (0, 1, 2),
        (0, 2, 3),
    ])

    report = validate_delaunay(points, result)

    assert report["empty_circumcircles"]


def test_reject_invalid_vertex_index():

    points = [
        (0, 0),
        (4, 0),
        (2, 3),
    ]

    result = FakeDelaunayResult([
        (0, 1, 5),
    ])

    with pytest.raises(IndexError):
        validate_delaunay(points, result)

from src.validation import compare_emst_with_prim


class FakeDelaunayResultWithEdges:
    def __init__(self, triangles):
        self.triangles = triangles

        self.edges = sorted({
            tuple(sorted(edge))
            for triangle in triangles
            for edge in (
                (triangle[0], triangle[1]),
                (triangle[1], triangle[2]),
                (triangle[2], triangle[0]),
            )
        })


def test_delaunay_kruskal_matches_prim():

    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
    ]

    delaunay = FakeDelaunayResultWithEdges([
        (0, 1, 2),
        (0, 2, 3),
    ])

    report = compare_emst_with_prim(points, delaunay)

    assert report["matches"]
    assert report["kruskal_weight"] == pytest.approx(12)
    assert report["prim_weight"] == pytest.approx(12)
    assert report["absolute_difference"] == pytest.approx(0)


def test_prim_comparison_rejects_more_than_500_points():

    points = [(i, i * i) for i in range(501)]

    class EmptyResult:
        edges = []

    with pytest.raises(ValueError):
        compare_emst_with_prim(points, EmptyResult())
