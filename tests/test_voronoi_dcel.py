
import pytest

from src.voronoi_dcel import construct_bounded_voronoi_dcel


def test_single_site_has_one_rectangular_cell():

    dcel = construct_bounded_voronoi_dcel(
        [(2, 2)],
        (0, 0, 4, 4),
    )

    assert len(dcel.faces) == 1
    assert len(dcel.vertices) == 4
    assert len(dcel.half_edges) == 4

    assert dcel.validate()


def test_two_sites_have_shared_boundary():

    dcel = construct_bounded_voronoi_dcel(
        [(1, 2), (3, 2)],
        (0, 0, 4, 4),
    )

    assert len(dcel.faces) == 2

    twin_edges = [
        edge for edge in dcel.half_edges
        if edge.twin is not None
    ]

    assert len(twin_edges) == 2

    assert dcel.validate()


def test_two_sites_have_correct_cell_ownership():

    dcel = construct_bounded_voronoi_dcel(
        [(1, 2), (3, 2)],
        (0, 0, 4, 4),
    )

    left_face = dcel.faces[0]
    right_face = dcel.faces[1]

    left_vertices = dcel.face_vertices(0)
    right_vertices = dcel.face_vertices(1)

    assert len(left_vertices) == 4
    assert len(right_vertices) == 4

    assert left_face.site_index == 0
    assert right_face.site_index == 1


def test_square_sites_produce_four_cells():

    dcel = construct_bounded_voronoi_dcel(
        [
            (1, 1),
            (3, 1),
            (3, 3),
            (1, 3),
        ],
        (0, 0, 4, 4),
    )

    assert len(dcel.faces) == 4

    assert dcel.validate()


def test_shared_edges_have_reciprocal_twins():

    dcel = construct_bounded_voronoi_dcel(
        [
            (1, 2),
            (3, 2),
            (2, 3),
        ],
        (0, 0, 4, 4),
    )

    for index, edge in enumerate(dcel.half_edges):

        if edge.twin is not None:

            twin = dcel.half_edges[edge.twin]

            assert twin.twin == index
            assert twin.origin == edge.destination
            assert twin.destination == edge.origin


def test_invalid_bounds_are_rejected():

    with pytest.raises(ValueError):
        construct_bounded_voronoi_dcel(
            [(1, 1)],
            (0, 0, 0, 4),
        )


def test_duplicate_sites_are_rejected():

    with pytest.raises(ValueError):
        construct_bounded_voronoi_dcel(
            [(1, 1), (1, 1)],
            (0, 0, 4, 4),
        )


def test_sites_outside_window_are_rejected():

    with pytest.raises(ValueError):
        construct_bounded_voronoi_dcel(
            [(5, 5)],
            (0, 0, 4, 4),
        )


def test_empty_input():

    dcel = construct_bounded_voronoi_dcel(
        [],
        (0, 0, 4, 4),
    )

    assert dcel.vertices == []
    assert dcel.half_edges == []
    assert dcel.faces == []

    assert dcel.validate()
