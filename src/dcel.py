
from dataclasses import dataclass
from typing import Optional
import math

from src.geometry import Point, orientation


@dataclass
class Vertex:
    point: Point
    incident_edge: Optional[int] = None


@dataclass
class HalfEdge:
    origin: int
    twin: Optional[int] = None
    next: Optional[int] = None
    prev: Optional[int] = None
    face: Optional[int] = None


@dataclass
class Face:
    edge: int


class HalfEdgeMesh:
    """
    Half-edge mesh for a triangular planar subdivision.

    Boundary half-edges have twin=None.

    This implementation does not yet create an explicit
    exterior face.
    """

    def __init__(self, points):
        self.vertices = [
            Vertex(point=p) for p in points
        ]

        self.half_edges = []
        self.faces = []

    @classmethod
    def from_triangles(cls, points, triangles):
        """
        Construct a half-edge mesh from indexed triangles.

        Each triangle is represented as:
            (vertex_index_a, vertex_index_b, vertex_index_c)

        Triangle orientation is normalized to counterclockwise.
        """

        mesh = cls(points)

        # Map directed edges to their half-edge index.
        directed_edge_map = {}

        for triangle in triangles:

            if len(triangle) != 3:
                raise ValueError(
                    "Every face must contain exactly 3 vertices."
                )

            a, b, c = triangle

            # Validate vertex indices.
            for index in triangle:

                if not isinstance(index, int):
                    raise TypeError(
                        "Triangle indices must be integers."
                    )

                if index < 0 or index >= len(points):
                    raise IndexError(
                        f"Vertex index {index} is out of range."
                    )

            # A triangle must have three distinct vertices.
            if len(set(triangle)) != 3:
                raise ValueError(
                    "A triangle must have 3 distinct vertices."
                )

            # Check geometric degeneracy.
            turn = orientation(
                points[a],
                points[b],
                points[c]
            )

            if abs(turn) <= 1e-12:
                raise ValueError(
                    "Degenerate triangle: vertices are collinear."
                )

            # Ensure counterclockwise orientation.
            if turn < 0:
                b, c = c, b

            face_id = len(mesh.faces)

            first_edge_id = len(mesh.half_edges)

            # Create the three directed half-edges.
            edge_ab = HalfEdge(
                origin=a,
                face=face_id
            )

            edge_bc = HalfEdge(
                origin=b,
                face=face_id
            )

            edge_ca = HalfEdge(
                origin=c,
                face=face_id
            )

            mesh.half_edges.extend(
                [edge_ab, edge_bc, edge_ca]
            )

            e0 = first_edge_id
            e1 = first_edge_id + 1
            e2 = first_edge_id + 2

            # Link half-edges around the face.
            mesh.half_edges[e0].next = e1
            mesh.half_edges[e1].next = e2
            mesh.half_edges[e2].next = e0

            mesh.half_edges[e0].prev = e2
            mesh.half_edges[e1].prev = e0
            mesh.half_edges[e2].prev = e1

            # Create the face.
            mesh.faces.append(
                Face(edge=e0)
            )

            # Assign incident edges to vertices.
            for vertex_index, edge_index in (
                (a, e0),
                (b, e1),
                (c, e2),
            ):

                if (
                    mesh.vertices[vertex_index].incident_edge
                    is None
                ):
                    mesh.vertices[
                        vertex_index
                    ].incident_edge = edge_index

            # Connect twin half-edges.
            for edge_index in (e0, e1, e2):

                u = mesh.half_edges[edge_index].origin

                v = mesh.destination(edge_index)

                directed_key = (u, v)
                reverse_key = (v, u)

                # Duplicate directed edge indicates
                # inconsistent or overlapping topology.
                if directed_key in directed_edge_map:
                    raise ValueError(
                        f"Duplicate directed edge {u}->{v}."
                    )

                # Find the opposite direction.
                if reverse_key in directed_edge_map:

                    opposite_edge_index = (
                        directed_edge_map[reverse_key]
                    )

                    # An edge cannot have more than two faces.
                    if (
                        mesh.half_edges[
                            opposite_edge_index
                        ].twin is not None
                    ):
                        raise ValueError(
                            f"Non-manifold edge between "
                            f"vertices {u} and {v}."
                        )

                    # Pair the twins.
                    mesh.half_edges[
                        edge_index
                    ].twin = opposite_edge_index

                    mesh.half_edges[
                        opposite_edge_index
                    ].twin = edge_index

                directed_edge_map[
                    directed_key
                ] = edge_index

        mesh.validate()

        return mesh

    def destination(self, half_edge_index):
        """
        Return the destination vertex of a half-edge.

        The destination is the origin of the next half-edge.
        """

        edge = self.half_edges[half_edge_index]

        if edge.next is None:
            raise ValueError(
                "Half-edge has no next pointer."
            )

        return self.half_edges[edge.next].origin

    def edge_destination(self, half_edge_index):
        """
        Return the destination vertex of a directed half-edge.
        """
        if not 0 <= half_edge_index < len(self.half_edges):
            raise IndexError("Half-edge index out of range.")

        return self.destination(half_edge_index)

    def opposite_vertex(self, half_edge_index):
        """
        Return the vertex opposite a half-edge in its triangular face.

        If the directed edge is A -> B, the opposite vertex is C
        in triangle A -> B -> C.
        """
        if not 0 <= half_edge_index < len(self.half_edges):
            raise IndexError("Half-edge index out of range.")

        edge = self.half_edges[half_edge_index]

        if edge.face is None:
            raise ValueError("Half-edge has no incident face.")

        if edge.next is None:
            raise ValueError("Half-edge has no next edge.")

        return self.destination(edge.next)

    def adjacent_face(self, half_edge_index):
        """
        Return the face across a half-edge.

        Returns None if the edge lies on the mesh boundary.
        """
        if not 0 <= half_edge_index < len(self.half_edges):
            raise IndexError("Half-edge index out of range.")

        twin_index = self.half_edges[half_edge_index].twin

        if twin_index is None:
            return None

        return self.half_edges[twin_index].face

    def find_half_edge(self, origin, destination):
        """
        Find a directed half-edge from origin to destination.

        Returns its index, or None if it does not exist.
        """
        if not (
            0 <= origin < len(self.vertices)
            and 0 <= destination < len(self.vertices)
        ):
            raise IndexError("Vertex index out of range.")

        for edge_index, edge in enumerate(self.half_edges):
            if (
                edge.origin == origin
                and self.destination(edge_index) == destination
            ):
                return edge_index

        return None

    def edge_candidates(self, half_edge_index):
        """
        Inspect the triangles on both sides of a half-edge.

        Returns a dictionary containing:
            origin
            destination
            current_opposite
            adjacent_face
            adjacent_opposite

        A missing neighboring face has adjacent_opposite=None.
        """

        if not 0 <= half_edge_index < len(self.half_edges):
            raise IndexError("Half-edge index out of range.")

        edge = self.half_edges[half_edge_index]

        current_opposite = self.opposite_vertex(half_edge_index)

        adjacent_face = self.adjacent_face(half_edge_index)

        adjacent_opposite = None

        if edge.twin is not None:
            adjacent_opposite = self.opposite_vertex(edge.twin)

        return {
            "origin": edge.origin,
            "destination": self.destination(half_edge_index),
            "current_opposite": current_opposite,
            "adjacent_face": adjacent_face,
            "adjacent_opposite": adjacent_opposite,
        }

    def face_vertices(self, face_index):
        """
        Return the three vertex indices of a face.
        """

        if face_index < 0 or face_index >= len(self.faces):
            raise IndexError(
                "Face index out of range."
            )

        start = self.faces[face_index].edge

        current = start

        vertices = []

        # A triangle must return to its starting edge.
        for _ in range(4):

            vertices.append(
                self.half_edges[current].origin
            )

            current = self.half_edges[current].next

            if current == start:
                break

        else:
            raise ValueError(
                "Face cycle is malformed."
            )

        if len(vertices) != 3:
            raise ValueError(
                "Face is not a triangular cycle."
            )

        return tuple(vertices)

    def boundary_edges(self):
        """
        Return half-edges with no twin.
        """

        return [
            i
            for i, edge in enumerate(self.half_edges)
            if edge.twin is None
        ]

    def undirected_edges(self):
        """
        Return every geometric edge once.

        Endpoints are represented using vertex indices.
        """

        edges = set()

        for edge_index, edge in enumerate(self.half_edges):

            u = edge.origin
            v = self.destination(edge_index)

            edges.add(
                tuple(sorted((u, v)))
            )

        return sorted(edges)

    def neighbors(self, vertex_index):
        """
        Return adjacent vertices sorted counterclockwise
        by their geometric angle around the given vertex.

        This is geometric sorting, not a half-edge rotation
        traversal.
        """

        if (
            vertex_index < 0
            or vertex_index >= len(self.vertices)
        ):
            raise IndexError(
                "Vertex index out of range."
            )

        center = self.vertices[vertex_index].point

        neighbors = set()

        for edge_index, edge in enumerate(self.half_edges):

            u = edge.origin
            v = self.destination(edge_index)

            if u == vertex_index:
                neighbors.add(v)

            if v == vertex_index:
                neighbors.add(u)

        return sorted(
            neighbors,
            key=lambda neighbor: math.atan2(
                self.vertices[neighbor].point.y - center.y,
                self.vertices[neighbor].point.x - center.x
            )
        )

    def validate(self):
        """
        Validate mesh structural invariants.
        """

        number_of_edges = len(self.half_edges)
        number_of_faces = len(self.faces)
        number_of_vertices = len(self.vertices)

        # Check all half-edges.
        for edge_index, edge in enumerate(self.half_edges):

            # next / prev must exist.
            if edge.next is None or edge.prev is None:
                raise ValueError(
                    f"Half-edge {edge_index} is missing links."
                )

            if not (
                0 <= edge.next < number_of_edges
            ):
                raise ValueError(
                    "Invalid next pointer."
                )

            if not (
                0 <= edge.prev < number_of_edges
            ):
                raise ValueError(
                    "Invalid prev pointer."
                )

            # Links must be reciprocal.
            if (
                self.half_edges[edge.next].prev
                != edge_index
            ):
                raise ValueError(
                    "next/prev links are inconsistent."
                )

            if (
                self.half_edges[edge.prev].next
                != edge_index
            ):
                raise ValueError(
                    "prev/next links are inconsistent."
                )

            # Face must exist.
            if edge.face is None:
                raise ValueError(
                    "Half-edge has no face."
                )

            if not (
                0 <= edge.face < number_of_faces
            ):
                raise ValueError(
                    "Invalid face pointer."
                )

            # Origin must exist.
            if not (
                0 <= edge.origin < number_of_vertices
            ):
                raise ValueError(
                    "Invalid origin vertex."
                )

            # Check twins.
            if edge.twin is not None:

                if not (
                    0 <= edge.twin < number_of_edges
                ):
                    raise ValueError(
                        "Invalid twin pointer."
                    )

                twin = self.half_edges[edge.twin]

                # Twin relation must be reciprocal.
                if twin.twin != edge_index:
                    raise ValueError(
                        "Twin relationship is not reciprocal."
                    )

                # Twin directions must be opposite.
                if (
                    self.destination(edge_index)
                    != twin.origin
                ):
                    raise ValueError(
                        "Twin endpoints are inconsistent."
                    )

                if (
                    self.destination(edge.twin)
                    != edge.origin
                ):
                    raise ValueError(
                        "Twin endpoints are inconsistent."
                    )

        # Check each face is a valid 3-edge cycle.
        for face_index, face in enumerate(self.faces):

            if not (
                0 <= face.edge < number_of_edges
            ):
                raise ValueError(
                    "Invalid face edge pointer."
                )

            e0 = face.edge

            e1 = self.half_edges[e0].next

            e2 = self.half_edges[e1].next

            if self.half_edges[e2].next != e0:
                raise ValueError(
                    f"Face {face_index} is not closed."
                )

            if any(
                self.half_edges[e].face != face_index
                for e in (e0, e1, e2)
            ):
                raise ValueError(
                    "Face contains inconsistent half-edges."
                )

        # Check vertex incident edges.
        for vertex_index, vertex in enumerate(self.vertices):

            if vertex.incident_edge is not None:

                edge = self.half_edges[
                    vertex.incident_edge
                ]

                if edge.origin != vertex_index:
                    raise ValueError(
                        "Incident edge has wrong origin."
                    )

        return True
  