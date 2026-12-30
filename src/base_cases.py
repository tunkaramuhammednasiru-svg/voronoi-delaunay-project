
from dataclasses import dataclass
from typing import Tuple

from src.geometry import Point, orientation


@dataclass(frozen=True)
class BaseCaseResult:
    """
    Result of triangulating a small point subset.

    vertices:
        Original input point indices.

    triangles:
        Counterclockwise triangles using original indices.

    edges:
        Unique undirected edges using original indices.

    hull:
        Convex hull vertices in counterclockwise order
        for a non-degenerate triangle.

        For a collinear set, hull contains only the two
        extreme endpoints.
    """

    vertices: Tuple[int, ...]

    triangles: Tuple[Tuple[int, int, int], ...]

    edges: Tuple[Tuple[int, int], ...]

    hull: Tuple[int, ...]


def _normalize_edge(u, v):
    """
    Represent an undirected edge consistently.
    """

    if u < v:
        return (u, v)

    return (v, u)


def triangulate_base_case(points, indices):
    """
    Directly triangulate a point subset containing
    at most three points.

    Parameters
    ----------
    points:
        Original list of Point objects.

    indices:
        Indices of the subset within the original list.

    Returns
    -------
    BaseCaseResult

    Important:
        All returned indices refer to the original points
        list, not to the local subset.
    """

    indices = list(indices)

    # Base cases must contain at most 3 points.
    if len(indices) > 3:
        raise ValueError(
            "Base-case triangulation accepts at most 3 points."
        )

    # A point must not appear twice in the subset.
    if len(set(indices)) != len(indices):
        raise ValueError(
            "A base case cannot contain duplicate vertex indices."
        )

    # Validate indices.
    for index in indices:

        if not isinstance(index, int):
            raise TypeError(
                "Vertex indices must be integers."
            )

        if index < 0 or index >= len(points):
            raise IndexError(
                f"Vertex index {index} is out of range."
            )

    # Duplicate coordinates are not supported.
    coordinates = [
        (points[index].x, points[index].y)
        for index in indices
    ]

    if len(set(coordinates)) != len(coordinates):
        raise ValueError(
            "Duplicate point coordinates are not supported."
        )

    # Sort consistently.
    indices.sort(
        key=lambda i: (
            points[i].x,
            points[i].y,
            i
        )
    )

    n = len(indices)

    # --------------------------------------------------
    # CASE 0: Empty subset
    # --------------------------------------------------

    if n == 0:

        return BaseCaseResult(
            vertices=(),
            triangles=(),
            edges=(),
            hull=()
        )

    # --------------------------------------------------
    # CASE 1: One point
    # --------------------------------------------------

    if n == 1:

        return BaseCaseResult(
            vertices=tuple(indices),
            triangles=(),
            edges=(),
            hull=tuple(indices)
        )

    # --------------------------------------------------
    # CASE 2: Two points
    # --------------------------------------------------

    if n == 2:

        u, v = indices

        edge = _normalize_edge(u, v)

        return BaseCaseResult(
            vertices=tuple(indices),
            triangles=(),
            edges=(edge,),
            hull=tuple(indices)
        )

    # --------------------------------------------------
    # CASE 3: Three points
    # --------------------------------------------------

    a, b, c = indices

    turn = orientation(
        points[a],
        points[b],
        points[c]
    )

    # Three collinear points.
    if abs(turn) <= 1e-12:

        # Because indices are sorted lexicographically,
        # they are in monotonic order along the line.
        chain = tuple(indices)

        edges = (
            _normalize_edge(chain[0], chain[1]),
            _normalize_edge(chain[1], chain[2])
        )

        # Only the two extreme points belong to the
        # convex hull of a collinear point set.
        hull = (
            chain[0],
            chain[-1]
        )

        return BaseCaseResult(
            vertices=tuple(indices),
            triangles=(),
            edges=edges,
            hull=hull
        )

    # Three non-collinear points.
    #
    # Ensure the triangle is counterclockwise.
    if turn < 0:

        b, c = c, b

    triangle = (a, b, c)

    # All three triangle edges.
    edges = tuple(
        sorted(
            {
                _normalize_edge(a, b),
                _normalize_edge(b, c),
                _normalize_edge(c, a)
            }
        )
    )

    return BaseCaseResult(
        vertices=tuple(indices),
        triangles=(triangle,),
        edges=edges,
        hull=triangle
    )
