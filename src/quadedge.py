"""
Memory-managed Quad-Edge data structure.

Each undirected edge is represented by four directed records.

Deleted edge groups are detached and their slots are reusable.
"""

from __future__ import annotations

from typing import Optional


class QuadEdge:
    """One directed record in a Quad-Edge group."""

    def __init__(
        self,
        origin: Optional[int] = None,
        group_slot: Optional[int] = None,
    ):
        self.origin = origin
        self.rot: Optional[QuadEdge] = None
        self.onext: Optional[QuadEdge] = None

        self.alive = True
        self.group_slot = group_slot

    def _check_alive(self):
        if not self.alive:
            raise RuntimeError(
                "Attempted to access a deleted Quad-Edge."
            )

    def rev(self) -> QuadEdge:
        """Return the reverse directed edge."""
        self._check_alive()

        if self.rot is None or self.rot.rot is None:
            raise RuntimeError(
                "Invalid rotation pointers."
            )

        return self.rot.rot

    def dest(self) -> Optional[int]:
        """Return the destination vertex."""
        self._check_alive()

        return self.rev().origin

    def lnext(self) -> QuadEdge:
        """Return the next edge around the left face."""
        self._check_alive()

        if self.rot is None:
            raise RuntimeError("Missing rotation pointer.")

        return self.rot.rev().onext.rot

    def oprev(self) -> QuadEdge:
        """Return the previous edge around the origin."""
        self._check_alive()

        if self.rot is None:
            raise RuntimeError("Missing rotation pointer.")

        return self.rot.onext.rot


class QuadEdgeMesh:
    """
    Quad-Edge topology with reusable edge-group slots.

    edge_groups:
        Active groups are tuples (e0, e1).
        Deleted groups are represented by None.

    _free_slots:
        Contains indices of deleted groups that can be reused.
    """

    def __init__(self):
        self.edge_groups: list[
            Optional[tuple[QuadEdge, QuadEdge]]
        ] = []

        self._free_slots: list[int] = []

        self._active_group_count = 0

    @property
    def active_group_count(self) -> int:
        """Return the number of active undirected edges."""
        return self._active_group_count

    @property
    def allocated_slot_count(self) -> int:
        """Return the number of slots, including free slots."""
        return len(self.edge_groups)

    def iter_groups(self):
        """Iterate over active edge groups only."""
        for group in self.edge_groups:
            if group is not None:
                yield group

    def make_edge(
        self,
        origin: int,
        destination: int,
    ) -> QuadEdge:
        """
        Create an isolated undirected edge.

        Reuse a free group slot when one is available.
        """
        if origin == destination:
            raise ValueError(
                "An edge cannot connect a vertex to itself."
            )

        # Determine the slot before constructing records.
        if self._free_slots:
            slot = self._free_slots.pop()
        else:
            slot = len(self.edge_groups)
            self.edge_groups.append(None)

        # Four records in a Quad-Edge group.
        e0 = QuadEdge(origin, slot)
        e1 = QuadEdge(destination, slot)
        e2 = QuadEdge(None, slot)
        e3 = QuadEdge(None, slot)

        # Rotation cycle:
        #
        # e0 -> e2 -> e1 -> e3 -> e0
        #
        e0.rot = e2
        e1.rot = e3
        e2.rot = e1
        e3.rot = e0

        # Initial origin rings.
        e0.onext = e0
        e1.onext = e1

        e2.onext = e3
        e3.onext = e2

        self.edge_groups[slot] = (e0, e1)

        self._active_group_count += 1

        return e0

    @staticmethod
    def splice(
        a: QuadEdge,
        b: QuadEdge,
    ) -> None:
        """
        Join or split the origin rings and corresponding
        dual rings of two directed edges.
        """
        a._check_alive()
        b._check_alive()

        alpha = a.onext.rot
        beta = b.onext.rot

        # Exchange dual-ring successors.
        alpha_next = alpha.onext
        beta_next = beta.onext

        alpha.onext = beta_next
        beta.onext = alpha_next

        # Exchange primal origin-ring successors.
        a_next = a.onext
        b_next = b.onext

        a.onext = b_next
        b.onext = a_next

    def delete_edge(
        self,
        edge: QuadEdge,
    ) -> None:
        """
        Remove an edge from both endpoint rings.

        The four records are disconnected and their group
        slot becomes available for reuse.
        """
        edge._check_alive()

        slot = edge.group_slot

        if slot is None:
            raise RuntimeError(
                "Edge has no associated group slot."
            )

        if slot >= len(self.edge_groups):
            raise RuntimeError(
                "Invalid edge-group slot."
            )

        group = self.edge_groups[slot]

        if group is None:
            raise RuntimeError(
                "Edge group has already been released."
            )

        # Capture all four records before clearing pointers.
        reverse = edge.rev()

        records = (
            edge,
            edge.rot,
            reverse,
            reverse.rot,
        )

        # Remove from both endpoint rings.
        self.splice(
            edge,
            edge.oprev(),
        )

        self.splice(
            reverse,
            reverse.oprev(),
        )

        # Release the slot.
        self.edge_groups[slot] = None
        self._free_slots.append(slot)

        self._active_group_count -= 1

        # Disconnect the four records.
        #
        # This breaks their internal reference cycles and
        # allows Python to reclaim them when no other
        # references remain.
        for record in records:

            record.alive = False
            record.origin = None

            record.rot = None
            record.onext = None

            record.group_slot = None

    def connect(
        self,
        a: QuadEdge,
        b: QuadEdge,
    ) -> QuadEdge:
        """
        Create an edge connecting a.dest() to b.origin.
        """
        a._check_alive()
        b._check_alive()

        destination = a.dest()
        origin = b.origin

        if destination is None or origin is None:
            raise ValueError(
                "Cannot connect edges with undefined vertices."
            )

        edge = self.make_edge(
            destination,
            origin,
        )

        self.splice(
            edge,
            a.lnext(),
        )

        self.splice(
            edge.rev(),
            b,
        )

        return edge

    def validate_active_groups(self) -> bool:
        """
        Validate basic active-group bookkeeping.
        """
        active = 0

        for slot, group in enumerate(self.edge_groups):

            if group is None:
                continue

            e0, e1 = group

            if not e0.alive or not e1.alive:
                return False

            if e0.group_slot != slot:
                return False

            if e1.group_slot != slot:
                return False

            if e0.dest() != e1.origin:
                return False

            if e1.dest() != e0.origin:
                return False

            active += 1

        return active == self._active_group_count