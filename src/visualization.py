import matplotlib.pyplot as plt

from matplotlib.patches import Polygon as PolygonPatch

from src.geometry import Point
from src.brute_force import brute_force_voronoi


def plot_points(points, title="Point Set"):

    x_values = [p.x for p in points]
    y_values = [p.y for p in points]

    plt.figure(figsize=(8, 6))

    plt.scatter(
        x_values,
        y_values,
        marker="o"
    )

    for p in points:

        plt.annotate(
            str(p.id),
            (p.x, p.y),
            xytext=(5, 5),
            textcoords="offset points"
        )

    plt.title(title)
    plt.xlabel("X")
    plt.ylabel("Y")

    plt.grid(True)
    plt.axis("equal")

    plt.show()


def plot_voronoi(points, cells, title="Voronoi Diagram"):

    fig, ax = plt.subplots(figsize=(10, 8))

    for site in points:

        polygon = cells.get(site.id)

        if not polygon:
            continue

        patch = PolygonPatch(
            polygon,
            closed=True,
            alpha=0.3
        )

        ax.add_patch(patch)

    # Plot original sites
    x_values = [p.x for p in points]
    y_values = [p.y for p in points]

    ax.scatter(
        x_values,
        y_values,
        marker="o",
        zorder=5
    )

    # Label sites
    for p in points:

        ax.annotate(
            str(p.id),
            (p.x, p.y),
            xytext=(5, 5),
            textcoords="offset points"
        )

    ax.set_title(title)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")

    ax.grid(True)
    ax.axis("equal")

    plt.show()


if __name__ == "__main__":

    points = [
        Point(2, 3, 0),
        Point(5, 7, 1),
        Point(8, 2, 2),
        Point(4, 1, 3),
        Point(7, 6, 4),
        Point(1, 8, 5),
        Point(9, 9, 6)
    ]

    cells = brute_force_voronoi(points)

    plot_voronoi(
        points,
        cells,
        title="Brute-Force Voronoi Diagram"
    )