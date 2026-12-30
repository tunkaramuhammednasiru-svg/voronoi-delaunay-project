import pytest

from src.geometry import Point
from src.dcel import HalfEdgeMesh


@pytest.fixture
def square_mesh():
    points = [
        Point(0, 0),  # 0
        Point(1, 0),  # 1
        Point(1, 1),  # 2
        Point(0, 1),  # 3
    ]

    triangles = [
        (0, 1, 2),
        (0, 2, 3),
    ]

    return HalfEdgeMesh.from_triangles(points, triangles)


def test_find_half_edge(square_mesh):
    edge = square_mesh.find_half_edge(0, 1)

    assert edge is not None
    assert square_mesh.half_edges[edge].origin == 0
    assert square_mesh.destination(edge) == 1


def test_find_nonexistent_half_edge(square_mesh):
    # The reverse direction is not present on this boundary.
    assert square_mesh.find_half_edge(1, 0) is None


def test_edge_destination(square_mesh):
    edge = square_mesh.find_half_edge(0, 1)

    assert square_mesh.edge_destination(edge) == 1


def test_opposite_vertex(square_mesh):
    edge = square_mesh.find_half_edge(0, 1)

    assert square_mesh.opposite_vertex(edge) == 2


def test_adjacent_face_for_interior_edge(square_mesh):
    # The directed edge 2 -> 0 belongs to the first triangle.
    edge = square_mesh.find_half_edge(2, 0)

    assert edge is not None
    assert square_mesh.adjacent_face(edge) == 1


def test_adjacent_face_for_boundary_edge(square_mesh):
    edge = square_mesh.find_half_edge(0, 1)

    assert edge is not None
    assert square_mesh.adjacent_face(edge) is None


def test_navigation_rejects_invalid_edge(square_mesh):
    with pytest.raises(IndexError):
        square_mesh.edge_destination(100)

    with pytest.raises(IndexError):
        square_mesh.opposite_vertex(-1)

    with pytest.raises(IndexError):
        square_mesh.adjacent_face(100)


def test_mesh_still_valid_after_navigation(square_mesh):
    assert square_mesh.validate() is True

def test_edge_candidates_for_interior_edge(square_mesh):
    edge = square_mesh.find_half_edge(0, 2)

    result = square_mesh.edge_candidates(edge)

    assert result["origin"] == 0
    assert result["destination"] == 2

    # The directed edge 0 -> 2 belongs to triangle (0, 2, 3).
    assert result["current_opposite"] == 3

    # The twin edge 2 -> 0 belongs to triangle (0, 1, 2).
    assert result["adjacent_face"] == 0
    assert result["adjacent_opposite"] == 1


def test_edge_candidates_for_boundary_edge(square_mesh):
    edge = square_mesh.find_half_edge(0, 1)

    result = square_mesh.edge_candidates(edge)

    assert result["origin"] == 0
    assert result["destination"] == 1

    assert result["current_opposite"] == 2
    assert result["adjacent_face"] is None
    assert result["adjacent_opposite"] is None