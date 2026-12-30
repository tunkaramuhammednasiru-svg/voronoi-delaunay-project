
import pytest

from src.emst import (
    UnionFind,
    kruskal_emst,
    prim_complete_graph_emst,
    compare_mst_results,
)


def test_union_find():

    uf = UnionFind(5)

    assert uf.components == 5

    assert uf.union(0, 1)
    assert uf.union(1, 2)

    assert uf.find(0) == uf.find(2)
    assert uf.components == 3

    # Joining an already connected pair creates no new component.
    assert not uf.union(0, 2)

    assert uf.components == 3


def test_single_point():

    points = [(2, 3)]

    result = kruskal_emst(points, [])

    assert result.total_weight == 0
    assert result.edges == []


def test_two_points():

    points = [
        (0, 0),
        (3, 4),
    ]

    result = kruskal_emst(
        points,
        [(0, 1)],
    )

    assert len(result.edges) == 1
    assert result.total_weight == pytest.approx(5)


def test_triangle_emst():

    points = [
        (0, 0),
        (4, 0),
        (0, 3),
    ]

    candidate_edges = [
        (0, 1),
        (0, 2),
        (1, 2),
    ]

    result = kruskal_emst(points, candidate_edges)

    # The two shorter edges are 3 and 4.
    assert result.total_weight == pytest.approx(7)
    assert len(result.edges) == 2


def test_square_emst():

    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
    ]

    candidate_edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (0, 2),
    ]

    kruskal = kruskal_emst(points, candidate_edges)
    prim = prim_complete_graph_emst(points)

    assert len(kruskal.edges) == 3
    assert len(prim.edges) == 3

    assert kruskal.total_weight == pytest.approx(12)
    assert compare_mst_results(kruskal, prim)


def test_candidate_edges_must_be_connected():

    points = [
        (0, 0),
        (1, 0),
        (3, 0),
    ]

    candidate_edges = [
        (0, 1),
    ]

    with pytest.raises(ValueError):
        kruskal_emst(points, candidate_edges)


def test_invalid_edge_index():

    points = [
        (0, 0),
        (1, 1),
    ]

    with pytest.raises(IndexError):
        kruskal_emst(points, [(0, 5)])


def test_duplicate_points_rejected():

    points = [
        (0, 0),
        (0, 0),
    ]

    with pytest.raises(ValueError):
        kruskal_emst(points, [(0, 1)])


def test_kruskal_matches_prim():

    points = [
        (0, 0),
        (3, 1),
        (5, 4),
        (2, 6),
        (-1, 3),
        (4, -2),
    ]

    # Complete graph supplied as candidates for this small
    # independent algorithm test.
    edges = [
        (i, j)
        for i in range(len(points))
        for j in range(i + 1, len(points))
    ]

    kruskal = kruskal_emst(points, edges)
    prim = prim_complete_graph_emst(points)

    assert compare_mst_results(kruskal, prim)


def test_prim_returns_n_minus_one_edges():

    points = [
        (0, 0),
        (1, 0),
        (1, 1),
        (0, 1),
        (2, 1),
    ]

    result = prim_complete_graph_emst(points)

    assert len(result.edges) == len(points) - 1
