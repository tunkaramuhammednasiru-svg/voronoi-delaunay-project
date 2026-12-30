from src.geometry import Point

from src.delaunay import (
    bowyer_watson,
    delaunay_edges,
    build_delaunay_mesh,
)


def test_square_delaunay_mesh():
    points = [
        Point(0, 0),
        Point(2, 0),
        Point(2, 2),
        Point(0, 2),
    ]

    triangles = bowyer_watson(points)

    mesh = build_delaunay_mesh(
        points,
        triangles,
    )

    assert mesh.validate()

    assert len(mesh.vertices) == 4
    assert len(mesh.faces) == 2

    # A square triangulation has 5 undirected edges.
    assert len(mesh.undirected_edges()) == 5

    # There are 4 boundary edges.
    assert len(mesh.boundary_edges()) == 4


def test_square_has_one_interior_edge():
    points = [
        Point(0, 0),
        Point(2, 0),
        Point(2, 2),
        Point(0, 2),
    ]

    triangles = bowyer_watson(points)

    mesh = build_delaunay_mesh(
        points,
        triangles,
    )

    twin_pairs = [
        edge_index
        for edge_index, edge in enumerate(mesh.half_edges)
        if edge.twin is not None
    ]

    # The diagonal is represented by two half-edges.
    assert len(twin_pairs) == 2


def test_triangle_mesh_face_cycles():
    points = [
        Point(0, 0),
        Point(4, 0),
        Point(0, 3),
    ]

    triangles = bowyer_watson(points)

    mesh = build_delaunay_mesh(
        points,
        triangles,
    )

    assert len(mesh.faces) == 1
    assert len(mesh.half_edges) == 3

    face_vertices = mesh.face_vertices(0)

    assert len(face_vertices) == 3
    assert set(face_vertices) == {0, 1, 2}


def test_dcel_boundary_edges_have_no_twins():
    points = [
        Point(0, 0),
        Point(3, 0),
        Point(3, 3),
        Point(0, 3),
        Point(1, 1),
    ]

    triangles = bowyer_watson(points)

    mesh = build_delaunay_mesh(
        points,
        triangles,
    )

    for edge_index in mesh.boundary_edges():

        edge = mesh.half_edges[edge_index]

        assert edge.twin is None


def test_dcel_preserves_delaunay_edges():
    points = [
        Point(0, 0),
        Point(4, 0),
        Point(4, 4),
        Point(0, 4),
        Point(2, 1),
        Point(2, 3),
    ]

    triangles = bowyer_watson(points)

    mesh = build_delaunay_mesh(
        points,
        triangles,
    )

    triangulation_edges = set(
        delaunay_edges(points, triangles)
    )

    dcel_edges = set(
        mesh.undirected_edges()
    )

    assert triangulation_edges == dcel_edges


def test_random_points_produce_valid_dcel():
    import random

    random.seed(1234)

    points = [
        Point(
            random.uniform(-10, 10),
            random.uniform(-10, 10),
        )
        for _ in range(40)
    ]

    triangles = bowyer_watson(points)

    mesh = build_delaunay_mesh(
        points,
        triangles,
    )

    assert mesh.validate()

    assert len(mesh.faces) == len(triangles)

    assert len(mesh.vertices) == len(points)