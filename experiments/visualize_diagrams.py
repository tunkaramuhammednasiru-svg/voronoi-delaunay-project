
import os
import random
import math
import matplotlib.pyplot as plt

from src.dc_delaunay import divide_conquer_delaunay
from src.voronoi import construct_voronoi


def generate_points(n=30, seed=42):
    rng = random.Random(seed)
    points = []
    seen = set()

    while len(points) < n:
        point = (
            round(rng.uniform(0, 100), 4),
            round(rng.uniform(0, 100), 4),
        )
        if point not in seen:
            seen.add(point)
            points.append(point)

    return points


def main():
    print("Generating sample points...")

    points = generate_points()

    print("Constructing Delaunay triangulation...")
    delaunay = divide_conquer_delaunay(points)

    print("Constructing Voronoi diagram...")
    voronoi = construct_voronoi(points, delaunay)

    output_dir = "experiments/results"
    os.makedirs(output_dir, exist_ok=True)

    # Delaunay triangulation
    fig, ax = plt.subplots(figsize=(9, 7))

    for i, j in delaunay.edges:
        x1, y1 = points[i]
        x2, y2 = points[j]
        ax.plot([x1, x2], [y1, y2], "b-", linewidth=0.9)

    ax.scatter(
        [p[0] for p in points],
        [p[1] for p in points],
        color="red",
        s=20,
        zorder=3,
    )

    ax.set_title("Delaunay Triangulation")
    ax.set_aspect("equal")
    ax.grid(True, alpha=0.25)

    fig.savefig(
        os.path.join(output_dir, "delaunay.png"),
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)

    
    # Voronoi diagram
    fig, ax = plt.subplots(figsize=(9, 7))

    # Map each Voronoi vertex ID to its coordinates
    vertex_lookup = {
        vertex.id: (vertex.x, vertex.y)
        for vertex in voronoi.vertices
    }

    # Draw finite Voronoi segments
    for segment in voronoi.segments:
        p1 = vertex_lookup[segment.start]
        p2 = vertex_lookup[segment.end]

        ax.plot(
            [p1[0], p2[0]],
            [p1[1], p2[1]],
            "g-",
            linewidth=1,
        )

    # Draw unbounded Voronoi rays
    ray_length = 200

    for ray in voronoi.rays:
        # ray.origin is a vertex ID, not a coordinate tuple
        ox, oy = vertex_lookup[ray.origin]

        dx, dy = ray.direction

        length = math.hypot(dx, dy)

        if length == 0:
            continue

        dx /= length
        dy /= length

        ax.plot(
            [ox, ox + dx * ray_length],
            [oy, oy + dy * ray_length],
            "g-",
            linewidth=1,
        )

    # Draw original input sites
    ax.scatter(
        [p[0] for p in points],
        [p[1] for p in points],
        color="red",
        s=20,
        zorder=3,
    )

    ax.set_title("Voronoi Diagram")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_aspect("equal")
    ax.grid(True, alpha=0.25)

# Keep the visualization focused on the input point region
    xmin = min(p[0] for p in points)
    xmax = max(p[0] for p in points)
    ymin = min(p[1] for p in points)
    ymax = max(p[1] for p in points)

    margin = 10

    ax.set_xlim(xmin - margin, xmax + margin)
    ax.set_ylim(ymin - margin, ymax + margin)
    fig.savefig(
        os.path.join(output_dir, "voronoi.png"),
        dpi=200,
        bbox_inches="tight",
    )

    plt.close(fig)

    print("\nVisualization completed.")
    print("Delaunay triangles:", len(delaunay.triangles))
    print("Delaunay edges:", len(delaunay.edges))
    print("Voronoi vertices:", len(voronoi.vertices))
    print("Voronoi segments:", len(voronoi.segments))
    print("Voronoi rays:", len(voronoi.rays))
    print("\nImages saved to:", output_dir)


if __name__ == "__main__":
    main()
