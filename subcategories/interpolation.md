## Interpolation

* [One-Dimensional Splines and Piecewise Polynomials](#one-dimensional-splines-and-piecewise-polynomials) (9)
* [Multidimensional Gridded Interpolation](#multidimensional-gridded-interpolation) (4)
* [Scattered Data and Mesh Interpolation](#scattered-data-and-mesh-interpolation) (6)
* [Spherical Interpolation and Remapping](#spherical-interpolation-and-remapping) (4)
* [Mean-Preserving, Monotone, and Non-Oscillatory Interpolation](#mean-preserving-monotone-and-non-oscillatory-interpolation) (5)
* [Lagrange and Polynomial Interpolation](#lagrange-and-polynomial-interpolation) (3)
* [Other](#other) (3)

### One-Dimensional Splines and Piecewise Polynomials

[akima](https://github.com/andrewning/akima): 1-Dimensional Akima spline implementation with derivatives not only of the function, but also with respect to the original data points, by andrewnin. An Akima spline is a polynomial spline method that avoids overshooting issues common with many other splines (e.g., cubic splines), resulting in a more natural curve. 

[akima86](https://github.com/NRLMMD-GEOIPS/akima86): improved Akima method (Akima 1986) for 1-D piecewise polynomial interpolation, originally by H. Akima, updated by D. Ryglicki

[cubicsplines](https://github.com/thomasbiekoetter/cubicsplines): package for one-dimensional cubic spline interpolation, including evaluation of the function value, first derivative, and second derivative, by Thomas Biekötter. It is numerically robust and thread-safe.

[Fortran Library for Interpolating and Evaluating Splines (FLIES)](https://github.com/jkkr2/FLIES): spline library for operations on B-spline based shapes as e.g. wings or rotor blades, by jkkr2 and RiekeJ. It provides easy-to-use classes with high level interfaces.

[FortranConsoleSpline](https://github.com/ja72/FortranConsoleSpline): module for cubic spline interpolation, by John Alexiou

[interpolation](https://github.com/furstj/interpolation): Matlab/Octave-like interpolation functions such as linear and PCHIP (Piecewise Cubic Hermite Interpolating Polynomial), by Jiří Fürst

[PCHIP](https://github.com/jacobwilliams/PCHIP): piecewise cubic Hermite interpolation of data, by Jacob Williams. It features software to produce a monotone and "visually pleasing" interpolant to monotone data.

[pytspack](https://github.com/noaa-oar-arl/pytspack): Python wrapper by Barry Baker and Zachary Moon of Robert J. Renka's [TSPACK](http://www.netlib.no/netlib/toms/716), a curve-fitting package based on exponential tension splines with automatic selection of tension factors. TSPACK is a curve-fitting package based on exponential tension splines with automatic selection of tension factors.

[spline_interpolation_fortran](https://github.com/jlm785/spline_interpolation_fortran): spline subroutines written by Rondall E. Jones, modernized by José Luís Martins


### Multidimensional Gridded Interpolation

[bspline-fortran](https://github.com/jacobwilliams/bspline-fortran): Multidimensional B-Spline Interpolation of Data on a Regular Grid, by Jacob Williams

[finterp](https://github.com/jacobwilliams/finterp): performs multidimensional (1D-6D) linear interpolation of data on a regular grid, by Jacob Williams. The code is written in modern Fortran (2003/2008) and is object-oriented and thread safe.

[NdSpline](https://github.com/Takayuki-Miyagi/NdSpline): multidimensional spline interpolation based on the B-spline method, by Takayuki Miyagi. For details, see G. D. Knott, [Interpolating cubic splines](https://www.springer.com/us/book/9781461270928), Springer 2000.

[regridpack](https://github.com/jacobwilliams/regridpack): routines for interpolating values between one-, two-, three-, and four-dimensional arrays defined on uniform or nonuniform orthogonal grids, from Jacob Williams


### Scattered Data and Mesh Interpolation

[Delaunay Density Diagnostic (DDD)](https://github.com/LLNL/ddd): general purpose, computational approach to detecting the geometric scale of real-valued functions over a fixed domain using a deterministic interpolation technique from computational geometry. Associated paper: [Algorithm 1049: The Delaunay Density Diagnostic](https://dl.acm.org/doi/10.1145/3700134), by Andrew Gillette et al., ACM Transactions on Mathematical Software (2024).

[DelaunaySparse](https://github.com/vtopt/DelaunaySparse): interpolation in medium to high dimensions via a sparse subset of the Delaunay triangulation, from vtopt

[fortran-rbf](https://github.com/dongli/fortran-rbf): implementation of radial basis functions (RBF), by dongli

[grid_interpolation](https://github.com/ChristianSteger/grid_interpolation): interpolates between regular and unstructured grid (e.g. triangle mesh), by Christian Steger. The former interpolation is performed with bilinear interpolation, the latter with inverse distance weighting (IDW) and the application of a k-d tree to efficiently find the nearest neighobours.

[interpolation2d3d](https://github.com/arjenmarkus/interpolation2d3d): interpolation in two and three dimensions, by Arjen Markus. The packages srfpak, sphpak, qshep2d and qpshep3d implement an object-oriented interface to the interpolation packages by Robert Renka.

[SHEPPACK](https://github.com/vtopt/sheppack): modified Shepard algorithm for interpolation of scattered multivariate data, by William Thacker and Layne Watson. It is [Algorithm 905](https://dl.acm.org/doi/10.1145/1824801.1824812) of ACM Transactions on Mathematical Software.


### Spherical Interpolation and Remapping

[sosie](https://github.com/brodeau/sosie): SOSIE is Only a Surface Interpolation Environment, by brodeau

[spharm-interp](https://github.com/ahbarnett/spharm-interp): MATLAB and Fortran routines for interpolation from scattered points on the sphere via spherical harmonics, by Alex Barnett et al.

[sprint](https://github.com/dongli/sprint): Spherical Remapping and Interpolation library, from dongli

[stripy](https://github.com/underworldcode/stripy): Python interface from underworldcode to TRIPACK and STRIPACK Fortran code for (constrained) triangulation in Cartesian coordinates and on a sphere. Stripy is an object-oriented package and includes routines from SRFPACK and SSRFPACK for interpolation (nearest neighbor, linear and hermite cubic) and to evaluate derivatives.


### Mean-Preserving, Monotone, and Non-Oscillatory Interpolation

[HiPPIS](https://github.com/ouermijudicael/HiPPIS): polynomial-based data-bounded and positivity-preserving interpolation software for function approximation and mapping data values between structure (uniform and nonuniform) meshes. Associated preprint: [Algorithm xxxx: HiPPIS A High-Order Positivity-Preserving Mapping Software for Structured Meshes](https://arxiv.org/abs/2310.08818), by Timbwaoga A. J. Ouermi, Robert M Kirby, Martin Berzins (2023)

[Mean-preserving interpolation (mp-interp)](https://github.com/pjbartlein/mp-interp): implements four approaches for mean-preserving interpolation as might be applied, for example, to the interpolation of pseudo-daily values from monthly means, that when averaged, reproduce those monthly means, by Pat Bartlein

[newspline](https://github.com/ARVE-Research/newspline): mean-preserving spline interpolation scheme for interpolating one-dimensional data series into smaller time step, with additional options to impose lower, upper and/or percentage limit to interpolated values, by Jed O. Kaplan and Leo Lai

[Piecewise Polynomial Reconstruction (PPR)](https://github.com/dengwirda/PPR): high-order accurate piecewise polynomial reconstruction library, by Darren Engwirda

[WenOOF](https://github.com/Fortran-FOSS-Programmers/WenOOF): Weighted Essentially Non-Oscillatory (WENO) interpolation, from Fortran-FOSS-Programmers


### Lagrange and Polynomial Interpolation

[FOLLIA](https://github.com/giacrossi/FOLLIA): evaluation of Lagrange coefficients and interpolation on uniform and non-uniform one-dimensional grids, by giacrossi

[lagrange_interpolator](https://github.com/jlokimlin/lagrange_interpolator): OOP library for 1 and 2-dimensional Lagrange interpolation, by Jon Lo Kim Lin

[polynomial_interpolation](https://github.com/jlm785/polynomial_interpolation): Lagrange polynomial interpolation with derivatives and error indication, by José Luís Martins


### Other

[gf_int_node](https://github.com/gfell/gf_int_node): subroutines to find the index of the right interpolating node for each data point in an ordered array, by Giulio Fella. It speeds up computation by exploiting the ordering of both the array of interpolating nodes and of the array of data points.

[kernelyze-base](https://github.com/kernelyze/kernelyze-base): computes low-rank approximations of two-variable functions ("kernels").
For many practically useful two-variable functions ("sign-regular kernels"), KernelyzeBase can compute new approximations which numerically achieve the smallest possible worst-case error among all rank-n approximations.

[ttcross](https://github.com/savostyanov/ttcross): cross interpolation of high-dimensional arrays in tensor train format. An associated preprint is [Parallel cross interpolation for high-precision calculation of high-dimensional integrals](https://arxiv.org/abs/1903.11554) (2019), by Sergey Dolgov and Dmitry Savostyanov.
