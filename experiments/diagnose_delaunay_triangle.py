
import random
import math

from src.dc_delaunay import divide_conquer_delaunay
from src.voronoi import circumcenter


# Reproduce exactly the failing 25-point dataset.
n = 25
rng = random.Random(20261217 + n)

points = []
seen = set()

while len(points) < n:
    p = (
        round(rng.uniform(0, 1000), 6),
        round(rng.uniform(0, 1000), 6),
    )

    if p not in seen:
        seen.add(p)
        points.append(p)


triangle = (2, 10, 18)

print("Triangle vertices:")
for index in triangle:
    print(index, points[index])

# Calculate circumcenter.
center = circumcenter(
    points[triangle[0]],
    points[triangle[1]],
    points[triangle[2]],
)

radius_sq = (
    (center[0] - points[triangle[0]][0]) ** 2
    + (center[1] - points[triangle[0]][1]) ** 2
)

print("\nCircumcenter:", center)
print("Radius squared:", radius_sq)

print("\nChecking all other sites:")

violations = []

for i, point in enumerate(points):
    if i in triangle:
        continue

    distance_sq = (
        (center[0] - point[0]) ** 2
        + (center[1] - point[1]) ** 2
    )

    difference = radius_sq - distance_sq

    if difference > 1e-7:
        violations.append((i, difference))

    print(
        f"Site {i}: distance²={distance_sq:.8f}, "
        f"inside={distance_sq < radius_sq}"
    )

print("\nEMPTY CIRCUMCIRCLE CHECK")
print("Violating sites:", violations)
print("Triangle is Delaunay:", len(violations) == 0)

result = divide_conquer_delaunay(points)

print("\nTriangles containing both sites 10 and 18:")

for tri in result.triangles:
    if 10 in tri and 18 in tri:
        print(tri)
