
"""
Independent correctness validation for Delaunay triangulations.

Intended for small and medium-sized test datasets.

Checks:
    - Triangle indices and orientation
    - Duplicate triangles
    - Edge incidence
    - Edge/triangle consistency
    - Connectivity
    - Euler's planar triangulation relation
    - Empty circumcircle condition

These checks are not a substitute for exact geometric predicates.
"""

from collections import defaultdict
from math import hypot


def _xy(point):
    if hasattr(point, "x") and hasattr(point, "y"):
        return float(point.x), float(point.y)

    return float(point[0]), float(point[1])


def _orientation(a, b, c):
    return (
        (b[0] - a[0]) * (c[1] - a[1])
        - (b[1] - a[1]) * (c[0] - a[0])
    )


class _DSU:
    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x):
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, a, b):
        a = self.find(a)
        b = self.find(b)

        if a == b:
            return False

        if self.rank[a] < self.rank[b]:
            a, b = b, a

        self.parent[b] = a

        if self.rank[a] == self.rank[b]:
            self.rank[a] += 1

        return True


def _incircle_determinant(a, b, c, d):
    """
    Return the translated incircle determinant.

    For a counterclockwise triangle abc:
        determinant > 0: d is inside
        determinant = 0: d is cocircular
        determinant < 0: d is outside
    """

    ax = a[0] - d[0]
    ay = a[1] - d[1]

    bx = b[0] - d[0]
    by = b[1] - d[1]

    cx = c[0] - d[0]
    cy = c[1] - d[1]

    a2 = ax * ax + ay * ay
    b2 = bx * bx + by * by
    c2 = cx * cx + cy * cy

    return (
        a2 * (bx * cy - by * cx)
        - b2 * (ax * cy - ay * cx)
        + c2 * (ax * by - ay * bx)
    )


def validate_delaunay(
    points,
    delaunay_result,
    tolerance=1e-10,
    check_empty_circumcircles=True,
):
    """
    Validate a triangulation.

    Expected result interface:
        delaunay_result.triangles
        delaunay_result.edges (optional)

    Returns a dictionary of validation results.
    Raises ValueError when a check fails.
    """

    coordinates = [_xy(point) for point in points]
    n = len(coordinates)

    if len(set(coordinates)) != n:
        raise ValueError("Duplicate input coordinates.")

    triangles = [
        tuple(triangle)
        for triangle in delaunay_result.triangles
    ]

    if n < 3:
        if triangles:
            raise ValueError("Fewer than three sites cannot form triangles.")

        return {
            "valid": True,
            "vertices": n,
            "edges": 0,
            "triangles": 0,
            "connected": n <= 1,
            "euler": True,
            "empty_circumcircles": True,
        }

    if not triangles:
        raise ValueError("Triangulation contains no triangles.")

    # A scale-aware tolerance for approximate predicates.
    xs = [p[0] for p in coordinates]
    ys = [p[1] for p in coordinates]

    scale = max(
        max(xs) - min(xs),
        max(ys) - min(ys),
        1.0,
    )

    area_epsilon = tolerance * scale * scale
    determinant_epsilon = tolerance * scale ** 4

    edge_incidence = defaultdict(int)
    normalized_triangles = set()
    dsu = _DSU(n)

    # --------------------------------------------------
    # 1. Validate triangles and collect their edges.
    # --------------------------------------------------

    for triangle in triangles:

        if len(triangle) != 3:
            raise ValueError("Every triangle must contain three vertices.")

        a, b, c = triangle

        for vertex in triangle:
            if not isinstance(vertex, int):
                raise TypeError("Triangle indices must be integers.")

            if not 0 <= vertex < n:
                raise IndexError("Triangle index out of range.")

        if len(set(triangle)) != 3:
            raise ValueError("Triangle contains repeated vertices.")

        key = tuple(sorted(triangle))

        if key in normalized_triangles:
            raise ValueError("Duplicate triangle detected.")

        normalized_triangles.add(key)

        turn = _orientation(
            coordinates[a],
            coordinates[b],
            coordinates[c],
        )

        if turn <= area_epsilon:
            raise ValueError(
                "Triangle is clockwise or geometrically degenerate."
            )

        for u, v in ((a, b), (b, c), (c, a)):
            edge = tuple(sorted((u, v)))
            edge_incidence[edge] += 1

            if edge_incidence[edge] > 2:
                raise ValueError(
                    f"Edge {edge} belongs to more than two triangles."
                )

            dsu.union(u, v)

    # --------------------------------------------------
    # 2. Check connectivity.
    # --------------------------------------------------

    roots = {dsu.find(i) for i in range(n)}

    if len(roots) != 1:
        raise ValueError(
            "Triangulation is disconnected or omits input vertices."
        )

    # --------------------------------------------------
    # 3. Check edge set consistency.
    # --------------------------------------------------

    extracted_edges = set(edge_incidence)

    if hasattr(delaunay_result, "edges"):

        reported_edges = {
            tuple(sorted(edge))
            for edge in delaunay_result.edges
        }

        if extracted_edges != reported_edges:
            missing = extracted_edges - reported_edges
            extra = reported_edges - extracted_edges

            raise ValueError(
                f"Edge mismatch. Missing: {missing}; extra: {extra}"
            )

    # --------------------------------------------------
    # 4. Check Euler's formula for a triangulated disk.
    # --------------------------------------------------

    E = len(extracted_edges)
    T = len(triangles)

    if n - E + T != 1:
        raise ValueError(
            "Euler relation failed: V - E + T must equal 1."
        )

    # --------------------------------------------------
    # 5. Check empty circumcircles.
    # --------------------------------------------------

    if check_empty_circumcircles:

        for triangle in triangles:

            a, b, c = triangle

            pa = coordinates[a]
            pb = coordinates[b]
            pc = coordinates[c]

            for d in range(n):

                if d in triangle:
                    continue

                determinant = _incircle_determinant(
                    pa,
                    pb,
                    pc,
                    coordinates[d],
                )

                if determinant > determinant_epsilon:
                    raise ValueError(
                        f"Site {d} lies strictly inside the "
                        f"circumcircle of triangle {triangle}."
                    )

    return {
        "valid": True,
        "vertices": n,
        "edges": E,
        "triangles": T,
        "connected": True,
        "euler": True,
        "empty_circumcircles": check_empty_circumcircles,
    }


def compare_emst_with_prim(
    points,
    delaunay_result,
    relative_tolerance=1e-9,
    absolute_tolerance=1e-9,
):
    """
    Compare Delaunay-Kruskal with complete-graph Prim.

    This function intentionally limits the comparison to
    500 sites, as required by the project.
    """

    from src.emst import (
        kruskal_emst,
        prim_complete_graph_emst,
    )

    if len(points) > 500:
        raise ValueError(
            "Complete-graph Prim comparison is limited to 500 sites."
        )

    kruskal = kruskal_emst(
        points,
        delaunay_result.edges,
    )

    prim = prim_complete_graph_emst(points)

    difference = abs(
        kruskal.total_weight - prim.total_weight
    )

    scale = max(
        abs(kruskal.total_weight),
        abs(prim.total_weight),
        1.0,
    )

    if difference > (
        absolute_tolerance + relative_tolerance * scale
    ):
        raise ValueError(
            "Delaunay-Kruskal and complete-graph Prim weights differ."
        )

    return {
        "matches": True,
        "kruskal_weight": kruskal.total_weight,
        "prim_weight": prim.total_weight,
        "absolute_difference": difference,
        "kruskal_edges": kruskal.edges,
        "prim_edges": prim.edges,
    }
