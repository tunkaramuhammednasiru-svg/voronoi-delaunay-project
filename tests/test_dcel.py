import pytest

from src.geometry import Point, orientation
from src.dcel import HalfEdgeMesh


def make_square():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(1, 1, 2),
        Point(0, 1, 3),
    ]

    triangles = [
        (0, 1, 2),
        (0, 2, 3),
    ]

    return points, triangles


def test_square_mesh_construction():

    points, triangles = make_square()

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    assert len(mesh.vertices) == 4
    assert len(mesh.faces) == 2
    assert len(mesh.half_edges) == 6


def test_unique_edges():

    points, triangles = make_square()

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    assert len(mesh.undirected_edges()) == 5


def test_boundary_edges():

    points, triangles = make_square()

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    assert len(mesh.boundary_edges()) == 4


def test_shared_diagonal_has_twins():

    points, triangles = make_square()

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    twin_pairs = []

    for i, edge in enumerate(mesh.half_edges):

        if edge.twin is not None and i < edge.twin:

            twin_pairs.append((i, edge.twin))

    assert len(twin_pairs) == 1


def test_face_vertices():

    points, triangles = make_square()

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    assert set(mesh.face_vertices(0)) == {0, 1, 2}

    assert set(mesh.face_vertices(1)) == {0, 2, 3}


def test_mesh_validation():

    points, triangles = make_square()

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    assert mesh.validate() is True


def test_vertex_neighbors():

    points, triangles = make_square()

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    assert set(mesh.neighbors(0)) == {1, 2, 3}


def test_clockwise_triangle_normalized():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(0, 1, 2),
    ]

    triangles = [
        (0, 2, 1)
    ]

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles
    )

    face = mesh.face_vertices(0)

    a, b, c = [
        points[i] for i in face
    ]

    assert orientation(a, b, c) > 0


def test_degenerate_triangle_rejected():

    points = [
        Point(0, 0, 0),
        Point(1, 1, 1),
        Point(2, 2, 2),
    ]

    triangles = [
        (0, 1, 2)
    ]

    with pytest.raises(ValueError):

        HalfEdgeMesh.from_triangles(
            points,
            triangles
        )


def test_repeated_vertex_rejected():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(0, 1, 2),
    ]

    triangles = [
        (0, 1, 1)
    ]

    with pytest.raises(ValueError):

        HalfEdgeMesh.from_triangles(
            points,
            triangles
        )


def test_invalid_index_rejected():

    points = [
        Point(0, 0, 0),
        Point(1, 0, 1),
        Point(0, 1, 2),
    ]

    triangles = [
        (0, 1, 5)
    ]

    with pytest.raises(IndexError):

        HalfEdgeMesh.from_triangles(
            points,
            triangles
        )