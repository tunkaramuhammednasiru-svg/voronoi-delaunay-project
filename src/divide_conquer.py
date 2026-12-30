
from dataclasses import dataclass
from typing import Tuple

from src.base_cases import triangulate_base_case


@dataclass(frozen=True)
class TriangulationResult:
    """
    Result returned by a recursive triangulation call.

    All indices refer to the original points list.
    """

    vertices: Tuple[int, ...]

    triangles: Tuple[Tuple[int, int, int], ...]

    edges: Tuple[Tuple[int, int], ...]

    hull: Tuple[int, ...]

    split_depth: int = 0


def normalize_edge(u, v):
    """
    Normalize an undirected edge.
    """

    if u < v:
        return (u, v)

    return (v, u)


def sort_point_indices(points, indices):
    """
    Sort point indices by x, then y, then original index.
    """

    return sorted(
        indices,
        key=lambda i: (
            points[i].x,
            points[i].y,
            i
        )
    )


def merge_placeholder(left, right):
    """
    TEMPORARY merge function.

    This combines child results but does NOT construct
    the correct Delaunay triangulation.

    It is only used to test the recursive framework.

    Replace this function with the geometric merge
    algorithm in the following step.
    """

    vertices = tuple(
        sorted(
            set(left.vertices) | set(right.vertices)
        )
    )

    triangles = (
        left.triangles
        + right.triangles
    )

    edges = tuple(
        sorted(
            set(left.edges) | set(right.edges)
        )
    )

    # Placeholder hull:
    # We are not computing the combined convex hull yet.
    hull = tuple(
        sorted(
            set(left.hull) | set(right.hull)
        )
    )

    return TriangulationResult(
        vertices=vertices,
        triangles=triangles,
        edges=edges,
        hull=hull,
        split_depth=max(
            left.split_depth,
            right.split_depth
        ) + 1
    )


def divide_and_conquer_framework(
    points,
    indices=None
):
    """
    Recursive divide-and-conquer framework.

    At this stage:
      - Points are split recursively.
      - Base cases are triangulated directly.
      - Child results are combined using a placeholder.

    The placeholder is NOT a valid complete Delaunay
    triangulation for general input.

    Parameters
    ----------
    points:
        Original list of Point objects.

    indices:
        Optional subset of original point indices.

    Returns
    -------
    TriangulationResult
    """

    if indices is None:

        indices = list(
            range(len(points))
        )

    indices = sort_point_indices(
        points,
        indices
    )

    # Base cases: 0, 1, 2, or 3 points.
    if len(indices) <= 3:

        result = triangulate_base_case(
            points,
            indices
        )

        return TriangulationResult(
            vertices=result.vertices,
            triangles=result.triangles,
            edges=result.edges,
            hull=result.hull,
            split_depth=0
        )

    # Split into two approximately equal halves.
    middle = len(indices) // 2

    left_indices = indices[:middle]

    right_indices = indices[middle:]

    # Recursively solve the left side.
    left_result = divide_and_conquer_framework(
        points,
        left_indices
    )

    # Recursively solve the right side.
    right_result = divide_and_conquer_framework(
        points,
        right_indices
    )

    # TEMPORARY: combine without geometric merging.
    result = merge_placeholder(
        left_result,
        right_result
    )

    return result
