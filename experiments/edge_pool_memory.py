import gc
import tracemalloc

from src.quadedge import QuadEdgeMesh


def run_experiment(iterations):
    mesh = QuadEdgeMesh()

    tracemalloc.start()

    for i in range(iterations):

        edge = mesh.make_edge(
            i,
            i + 1,
        )

        mesh.delete_edge(edge)

    gc.collect()

    current, peak = tracemalloc.get_traced_memory()

    tracemalloc.stop()

    return {
        "iterations": iterations,
        "active_groups": mesh.active_group_count,
        "allocated_slots": mesh.allocated_slot_count,
        "current_bytes": current,
        "peak_bytes": peak,
    }


if __name__ == "__main__":

    for size in (1_000, 10_000, 100_000):

        result = run_experiment(size)

        print(result)