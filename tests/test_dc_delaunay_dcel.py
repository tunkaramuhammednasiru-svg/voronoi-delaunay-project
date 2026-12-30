from src.geometry import Point
from src.dcel import HalfEdgeMesh

from src.dc_delaunay import divide_conquer_delaunay


def test_delaunay_output_integrates_with_dcel():
    coordinates = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
        (2, 1),
        (2, 3),
        (1, 2),
    ]

    points = [
        Point(x, y)
        for x, y in coordinates
    ]

    result = divide_conquer_delaunay(points)

    mesh = HalfEdgeMesh.from_triangles(
        points,
        result.triangles,
    )

    assert mesh.validate()

    assert len(mesh.faces) == len(result.triangles)

    assert set(mesh.undirected_edges()) == set(
        result.edges
    )