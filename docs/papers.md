# Papers

The papers this library implements or depends on, with what each contributes. Links
go to the publisher or to an open copy published by the authors' institution. No paper
is redistributed here.

## Implemented

**J. Hershberger and S. Suri. A pedestrian approach to ray shooting: Shoot a ray, take
a walk.** *Journal of Algorithms* 18(3):403–431, 1995. Preliminary version in the
Proceedings of the 4th ACM-SIAM Symposium on Discrete Algorithms (SODA), 1993.
- Open copy: [DIMACS Technical Report 93-56](https://archive.dimacs.rutgers.edu/archive/TechnicalReports/abstracts/1993/93-56.html)
  ([PostScript](https://archive.dimacs.rutgers.edu/pub/dimacs/TechnicalReports/TechReports/1993/93-56.ps)).
- The whole library. Section numbers in the code and notes refer to this report.

## Building blocks the paper relies on

**B. Chazelle, H. Edelsbrunner, M. Grigni, L. Guibas, J. Hershberger, M. Sharir and
J. Snoeyink. Ray shooting in polygons using geodesic triangulations.** *Algorithmica*
12:54–68, 1994. [doi:10.1007/BF01377183](https://doi.org/10.1007/BF01377183);
[Princeton technical report](https://www.cs.princeton.edu/research/techreps/54).
- The balanced geodesic triangulation (Hershberger–Suri §2) and its O(log n)
  crossing property (Lemma 2.2).

**B. Chazelle. Triangulating a simple polygon in linear time.** *Discrete &
Computational Geometry* 6:485–524, 1991.
[doi:10.1007/BF02574703](https://doi.org/10.1007/BF02574703).
- The linear-time triangulation the paper assumes. It is not implemented here (see
  the README for why); a monotone-partition triangulation replaces it.

**L. Guibas and J. Hershberger. Optimal shortest path queries in a simple polygon.**
*Journal of Computer and System Sciences* 39(2):126–152, 1989.
- The shortest-path structure the paper uses for linear-time geodesics and tangents.
  Here the funnel algorithm on triangulation sleeves replaces it.

**D. T. Lee and F. P. Preparata. Euclidean shortest paths in the presence of
rectilinear barriers.** *Networks* 14(3):393–410, 1984.
- The funnel algorithm, used for geodesics.

**M. de Berg, O. Cheong, M. van Kreveld and M. Overmars. Computational Geometry:
Algorithms and Applications**, 3rd ed., Springer, 2008.
- Chapter 3: monotone partition and triangulation.
- Chapter 6: trapezoidal maps for point location.
- Both are followed in `triangulation.hpp` and `point_location.hpp`.

## Visibility polygons

**B. Joe and R. B. Simpson. Corrections to Lee's visibility polygon algorithm.** *BIT*
27:458–473, 1987. [doi:10.1007/BF01937271](https://doi.org/10.1007/BF01937271).
- Full version with pseudocode and proofs:
  [*Algorithms and correctness proofs for visibility polygon computations*](https://cs.uwaterloo.ca/research/tr/1987/CS-87-03.pdf),
  University of Waterloo report CS-87-03.
- `visibility.hpp` transcribes Algorithm 1 from this report, using its Section 5 for
  vertex viewpoints.

## Motivating application

**Y. Choi, S. Lee and H.-K. Ahn. Maximum-area and maximum-perimeter rectangles in
polygons.** *Computational Geometry: Theory and Applications* 94:101710, 2021.
[doi:10.1016/j.comgeo.2020.101710](https://doi.org/10.1016/j.comgeo.2020.101710);
conference version [arXiv:1910.08686](https://arxiv.org/abs/1910.08686).
- The O(n³ log n) algorithm for the largest rectangle in a polygon. It uses this ray
  shooting structure ("such as the one by Hershberger and Suri") to test whether
  candidate rectangles fit.
