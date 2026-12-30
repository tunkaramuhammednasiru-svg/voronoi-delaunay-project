
"""
Euclidean Minimum Spanning Tree algorithms.

Kruskal:
    Uses candidate edges, normally extracted from a
    Delaunay triangulation.

Prim:
    Uses the complete graph and serves as a reference
    implementation for small datasets.

Both algorithms calculate Euclidean edge weights.
"""

from dataclasses import dataclass
from math import hypot, isclose


@dataclass(frozen=True)
class MSTEdge:
    u: int
    v: int
    weight: float


@dataclass
class MSTResult:
    edges: list[MSTEdge]
    total_weight: float
    number_of_vertices: int


class UnionFind:
    """Disjoint Set Union with path compression and union by rank."""

    def __init__(self, n):
        if n < 0:
            raise ValueError("Number of elements cannot be negative.")

        self.parent = list(range(n))
        self.rank = [0] * n
        self.components = n

    def find(self, x):
        if not 0 <= x < len(self.parent):
            raise IndexError("Union-Find index out of range.")

        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])

        return self.parent[x]

    def union(self, a, b):
        root_a = self.find(a)
        root_b = self.find(b)

        if root_a == root_b:
            return False

        if self.rank[root_a] < self.rank[root_b]:
            root_a, root_b = root_b, root_a

        self.parent[root_b] = root_a

        if self.rank[root_a] == self.rank[root_b]:
            self.rank[root_a] += 1

        self.components -= 1
        return True


def _xy(point):
    """Convert a point into an (x, y) tuple."""

    if hasattr(point, "x") and hasattr(point, "y"):
        return float(point.x), float(point.y)

    return float(point[0]), float(point[1])


def _distance(a, b):
    """Euclidean distance between two points."""

    return hypot(a[0] - b[0], a[1] - b[1])


def _normalize_edges(points, candidate_edges):
    """
    Validate candidate edges and calculate their weights.

    Accepted input formats:
        (u, v)
        (u, v, supplied_weight)

    The supplied weight, if present, is ignored. We recalculate
    it from the actual coordinates to avoid inconsistent weights.
    """

    n = len(points)
    result = {}
    
    for item in candidate_edges:

        if len(item) not in (2, 3):
            raise ValueError("An edge must contain 2 or 3 values.")

        u, v = item[0], item[1]

        if not isinstance(u, int) or not isinstance(v, int):
            raise TypeError("Edge endpoints must be integer indices.")

        if not 0 <= u < n or not 0 <= v < n:
            raise IndexError("Candidate edge endpoint is out of range.")

        if u == v:
            continue

        key = (min(u, v), max(u, v))

        if key not in result:
            result[key] = MSTEdge(
                u=key[0],
                v=key[1],
                weight=_distance(points[u], points[v]),
            )

    return list(result.values())


def kruskal_emst(points, delaunay_edges):
    """
    Calculate an EMST using candidate edges from a Delaunay
    triangulation.

    Assumes:
        - Points have unique coordinates.
        - Candidate edges contain a connected spanning graph.
        - Delaunay edges have been correctly extracted.

    Time:
        O(E log E) for E candidate edges,
        plus almost-linear Union-Find operations.

    Space:
        O(n + E).
    """

    coordinates = [_xy(point) for point in points]
    n = len(coordinates)

    if len(set(coordinates)) != n:
        raise ValueError(
            "Duplicate point coordinates must be deduplicated "
            "before computing the EMST."
        )

    if n <= 1:
        return MSTResult(
            edges=[],
            total_weight=0.0,
            number_of_vertices=n,
        )

    edges = _normalize_edges(coordinates, delaunay_edges)

    # Sort candidate edges by increasing Euclidean length.
    edges.sort(key=lambda edge: (edge.weight, edge.u, edge.v))

    uf = UnionFind(n)
    selected = []
    total_weight = 0.0

    for edge in edges:

        if uf.union(edge.u, edge.v):

            selected.append(edge)
            total_weight += edge.weight

            if len(selected) == n - 1:
                break

    if len(selected) != n - 1:
        raise ValueError(
            "Candidate edges do not connect all vertices. "
            "Check the Delaunay edge extraction."
        )

    return MSTResult(
        edges=selected,
        total_weight=total_weight,
        number_of_vertices=n,
    )


def prim_complete_graph_emst(points):
    """
    Calculate the EMST using Prim's algorithm on the complete graph.

    This implementation does not construct the complete edge list.
    It computes distances when needed.

    Time:
        O(n^2).

    Space:
        O(n).

    Intended as an independent reference for n <= 500.
    """

    coordinates = [_xy(point) for point in points]
    n = len(coordinates)

    if len(set(coordinates)) != n:
        raise ValueError(
            "Duplicate point coordinates must be deduplicated "
            "before computing the EMST."
        )

    if n <= 1:
        return MSTResult(
            edges=[],
            total_weight=0.0,
            number_of_vertices=n,
        )

    selected = [False] * n
    best_distance = [float("inf")] * n
    parent = [-1] * n

    best_distance[0] = 0.0

    result_edges = []
    total_weight = 0.0

    for _ in range(n):

        # Find the unselected vertex with minimum connection cost.
        u = -1

        for i in range(n):

            if not selected[i]:
                if u == -1 or best_distance[i] < best_distance[u]:
                    u = i

        if u == -1 or best_distance[u] == float("inf"):
            raise ValueError("Complete graph unexpectedly disconnected.")

        selected[u] = True

        if parent[u] != -1:

            edge = MSTEdge(
                u=min(parent[u], u),
                v=max(parent[u], u),
                weight=best_distance[u],
            )

            result_edges.append(edge)
            total_weight += edge.weight

        # Update the minimum known connection for every
        # unselected vertex.
        for v in range(n):

            if not selected[v]:

                distance = _distance(
                    coordinates[u],
                    coordinates[v],
                )

                if distance < best_distance[v]:
                    best_distance[v] = distance
                    parent[v] = u

    return MSTResult(
        edges=result_edges,
        total_weight=total_weight,
        number_of_vertices=n,
    )


def compare_mst_results(
    kruskal_result,
    prim_result,
    rel_tol=1e-9,
    abs_tol=1e-9,
):
    """Compare MST total weights within a numerical tolerance."""

    return isclose(
        kruskal_result.total_weight,
        prim_result.total_weight,
        rel_tol=rel_tol,
        abs_tol=abs_tol,
    )
