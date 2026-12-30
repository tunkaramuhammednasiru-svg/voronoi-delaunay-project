from src.geometry import Point
from src.convex_hull import (
    convex_hull_indices,
    hull_edges,
)


points = [
    Point(0, 0, 0),
    Point(5, 0, 1),
    Point(5, 5, 2),
    Point(0, 5, 3),
    Point(2, 2, 4),
    Point(3, 3, 5),
    Point(1, 4, 6),
]


hull = convex_hull_indices(points)

print("Hull vertex indices:")
print(hull)

print("\nHull coordinates:")

for index in hull:

    point = points[index]

    print(
        f"Index {index}: "
        f"({point.x}, {point.y})"
    )

print("\nHull edges:")

for edge in hull_edges(hull):

    print(edge)