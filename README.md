<<<<<<< HEAD
\# Constructing and Applying Voronoi Diagrams via Divide-and-Conquer



\## 1. Project Overview



This project implements and evaluates computational geometry algorithms for constructing Voronoi diagrams using a divide-and-conquer approach.



The project explores the relationship between Voronoi diagrams and Delaunay triangulations, evaluates their computational performance, and applies Delaunay triangulation to the Euclidean Minimum Spanning Tree (EMST) problem.



The implementation also includes geometric data structures, correctness tests, degeneracy handling, and experimental comparisons with alternative algorithms.



\## 2. Project Objectives



The main objectives are to:



\- Implement a divide-and-conquer algorithm for Delaunay triangulation.

\- Construct Voronoi diagrams using the dual relationship between Voronoi diagrams and Delaunay triangulations.

\- Represent geometric structures using a Doubly Connected Edge List (DCEL) or equivalent half-edge representation.

\- Compare the implementation against a brute-force Voronoi reference for small datasets.

\- Evaluate performance for input sizes of 100, 1,000, 10,000 and 100,000 points.

\- Apply Delaunay triangulation to construct Euclidean Minimum Spanning Trees using Kruskal's algorithm.

\- Compare Delaunay-based EMST construction with complete-graph Prim's algorithm.

\- Investigate numerical precision and geometric degeneracies.



\## 3. Technologies Used



\- Python 3.14.6

\- pytest 9.2.0

\- NumPy and other project dependencies, where applicable

\- Matplotlib for experimental visualization

\- PowerShell for project execution and testing



\## 4. Project Structure



```text

Voronoi\_Term\_Project/

│

├── src/

│   ├── geometry.py

│   ├── predicates.py

│   ├── convex\_hull.py

│   ├── base\_cases.py

│   ├── divide\_conquer.py

│   ├── dcel.py

│   ├── quadedge.py

│   ├── dc\_delaunay.py

│   ├── delaunay.py

│   ├── voronoi.py

│   ├── emst.py

│   └── validation.py

│

├── tests/

│

├── experiments/

│   ├── benchmark.py

│   ├── brute\_force\_reference.py

│   ├── correctness\_comparison.py

│   ├── emst\_benchmark.py

│   ├── analyze\_results.py

│   ├── plot\_results.py

│   └── results/

│

├── report/

│

├── README.md

└── test\_results.txt

```



The structure above describes the main project components. Some additional files may exist in individual directories.



\## 5. Algorithmic Implementation



\### 5.1 Divide-and-Conquer Delaunay Triangulation



The implementation recursively divides the input point set into smaller subsets, constructs triangulations for the subsets, and merges the results.



The expected recurrence is:



\\\[

T(n)=2T(n/2)+O(n)

\\]



Using the Master Theorem, the expected time complexity is:



\\\[

T(n)=O(n\\log n)

\\]



This bound assumes that the merge operation is linear in the size of the subproblems.



\### 5.2 Voronoi Diagram Construction



The Voronoi diagram is constructed from the Delaunay triangulation using their dual relationship.



The implementation:



\- Computes circumcenters of Delaunay triangles.

\- Uses shared Delaunay edges to identify adjacent Voronoi regions.

\- Constructs finite Voronoi edges between circumcenters.

\- Represents unbounded Voronoi edges as rays.

\- Handles duplicate sites and invalid geometric configurations through validation.



\### 5.3 DCEL / Half-Edge Representation



The project uses a half-edge representation to support geometric navigation.



The representation provides information about:



\- Origin vertices.

\- Twin half-edges.

\- Next and previous half-edges.

\- Incident faces.

\- Adjacent faces and opposite vertices.



\### 5.4 Euclidean Minimum Spanning Tree



The EMST implementation uses:



1\. Delaunay triangulation to generate candidate edges.

2\. Kruskal's algorithm to construct the minimum spanning tree.

3\. A Union-Find data structure to detect cycles efficiently.



The implementation is compared with Prim's algorithm operating on the complete Euclidean graph.



\## 6. Installation and Setup



Clone or download the project repository and navigate to its root directory.



Create a virtual environment:



```powershell

python -m venv .venv

```



Activate it:



```powershell

.\\.venv\\Scripts\\Activate.ps1

```



Install the project dependencies using the repository's dependency file, if provided:



```powershell

pip install -r requirements.txt

```



If no requirements file exists, install the dependencies used by the project and its experiments individually.



\## 7. Running the Tests



Run the complete test suite:



```powershell

python -m pytest -v

```



The project has achieved:



\*\*175 passing tests out of 175 tests.\*\*



This includes tests covering geometric predicates, Delaunay triangulation, Voronoi construction, DCEL navigation, degeneracies and EMST functionality.



Save the test output:



```powershell

python -m pytest -v > test\_results.txt

```



\## 8. Running Experiments



\### 8.1 Delaunay Performance Benchmark



Run:



```powershell

python -m experiments.benchmark

```



The benchmark evaluates input sizes of:



\- 100 points

\- 1,000 points

\- 10,000 points

\- 100,000 points



Each input size is evaluated using five trials.



The performance model is:



\\\[

T(n)=c n\\log\_2(n)

\\]



The recorded experimental fit is:



\\\[

T(n)=1.245387990554\\times10^{-5}n\\log\_2(n)

\\]



with:



\\\[

R^2=0.987067

\\]



These values describe the measured benchmark dataset and are not a guarantee of performance on other systems.



\### 8.2 EMST Benchmark



Run:



```powershell

python -m experiments.emst\_benchmark

```



This compares:



\- Delaunay triangulation followed by Kruskal's algorithm.

\- Prim's algorithm on the complete Euclidean graph.



The experiments evaluate input sizes from 50 to 500 points and compare the resulting MST weights.



\### 8.3 Experimental Analysis



Run:



```powershell

python -m experiments.analyze\_results

```



\### 8.4 Generate Performance Graphs



Run:



```powershell

python -m experiments.plot\_results

```



Generated experimental results and plots are stored in the experiments results directory.



\## 9. Experimental Findings



The Delaunay benchmark produced the following mean execution times:



| Input size | Mean execution time |

|---:|---:|

| 100 | 0.009315 seconds |

| 1,000 | 0.114778 seconds |

| 10,000 | 3.577121 seconds |

| 100,000 | 20.531720 seconds |



The fitted model produced an \\(R^2\\) value of 0.987067, indicating a strong fit to the measured data.



For the EMST comparison, the 500-point experiment recorded:



| Algorithm | Mean execution time |

|---|---:|

| Delaunay + Kruskal | 0.056791 seconds |

| Complete-graph Prim | 0.038829 seconds |



Although Delaunay triangulation significantly reduces the number of candidate edges, its construction overhead made the combined approach slower in the tested input sizes.



\## 10. Handling Geometric Degeneracies



The implementation and tests consider several geometric challenges:



\- Collinear point sets.

\- Cocircular point configurations.

\- Duplicate input points.

\- Non-finite coordinates.

\- Floating-point precision.

\- Degenerate triangles.



The implementation uses geometric predicates and validation to reduce errors caused by problematic configurations.



Floating-point arithmetic remains a limitation, particularly for nearly degenerate geometric inputs.



\## 11. Limitations and Future Improvements



Potential improvements include:



\- Adaptive-precision geometric predicates.

\- More extensive randomized correctness testing.

\- Improved handling of nearly cocircular configurations.

\- Further optimization of the divide-and-conquer merge operation.

\- Additional performance comparisons with Fortune's sweep-line algorithm.

\- Larger-scale memory and execution-time profiling.



\## 12. Conclusion



This project demonstrates the practical application of divide-and-conquer techniques in computational geometry.



It combines Delaunay triangulation, Voronoi diagram construction, half-edge data structures and Euclidean Minimum Spanning Trees.



The experimental evaluation investigates theoretical complexity against measured execution times, while the correctness tests provide evidence of implementation reliability across the tested configurations.



The project provides a foundation for further research and optimization in computational geometry.

=======
# voronoi-delaunay-project
Divide-and-Conquer Voronoi Diagrams and Delaunay Triangulation with Euclidean Minimum Spanning Tree Application.
>>>>>>> 1c4ea567448f942a6962fdcf6afb7d5b75161076
