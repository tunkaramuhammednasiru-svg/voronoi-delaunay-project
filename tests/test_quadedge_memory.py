import pytest

from src.quadedge import QuadEdgeMesh


def test_new_edge_increments_active_count():
    mesh = QuadEdgeMesh()

    edge = mesh.make_edge(0, 1)

    assert edge.alive
    assert mesh.active_group_count == 1
    assert mesh.allocated_slot_count == 1

    assert edge.origin == 0
    assert edge.dest() == 1


def test_deleted_edge_releases_slot():
    mesh = QuadEdgeMesh()

    edge = mesh.make_edge(0, 1)

    slot = edge.group_slot

    mesh.delete_edge(edge)

    assert mesh.active_group_count == 0

    assert mesh.edge_groups[slot] is None

    assert mesh.validate_active_groups()


def test_deleted_slot_is_reused():
    mesh = QuadEdgeMesh()

    first = mesh.make_edge(0, 1)

    original_slot = first.group_slot

    mesh.delete_edge(first)

    second = mesh.make_edge(2, 3)

    assert second.group_slot == original_slot

    assert second.origin == 2
    assert second.dest() == 3

    assert mesh.active_group_count == 1

    assert mesh.allocated_slot_count == 1

    assert mesh.validate_active_groups()


def test_deleted_edge_cannot_be_used():
    mesh = QuadEdgeMesh()

    edge = mesh.make_edge(0, 1)

    mesh.delete_edge(edge)

    with pytest.raises(RuntimeError):
        edge.dest()

    with pytest.raises(RuntimeError):
        edge.rev()


def test_repeated_create_delete_does_not_grow_slots():
    mesh = QuadEdgeMesh()

    for i in range(10_000):

        edge = mesh.make_edge(
            i,
            i + 1,
        )

        mesh.delete_edge(edge)

    assert mesh.active_group_count == 0

    assert mesh.allocated_slot_count == 1

    assert mesh.validate_active_groups()


def test_multiple_active_edges_and_reuse():
    mesh = QuadEdgeMesh()

    e1 = mesh.make_edge(0, 1)
    e2 = mesh.make_edge(1, 2)
    e3 = mesh.make_edge(2, 3)

    assert mesh.active_group_count == 3

    # Save the slot before deleting the edge.
    deleted_slot = e2.group_slot

    mesh.delete_edge(e2)

    assert mesh.active_group_count == 2
    assert e2.group_slot is None

    # Create another edge.
    e4 = mesh.make_edge(3, 4)

    # The newly created edge should reuse the deleted slot.
    assert e4.group_slot == deleted_slot

    assert mesh.active_group_count == 3

def test_delete_reverse_directed_edge():
    mesh = QuadEdgeMesh()

    edge = mesh.make_edge(0, 1)

    reverse = edge.rev()

    mesh.delete_edge(reverse)

    assert mesh.active_group_count == 0

    assert mesh.allocated_slot_count == 1

    assert mesh.validate_active_groups()


def test_double_deletion_is_rejected():
    mesh = QuadEdgeMesh()

    edge = mesh.make_edge(0, 1)

    mesh.delete_edge(edge)

    with pytest.raises(RuntimeError):
        mesh.delete_edge(edge)