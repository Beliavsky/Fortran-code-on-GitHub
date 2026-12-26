## Partial Differential Equations

* [Multigrid and Fast Elliptic Solvers](#multigrid-and-fast-elliptic-solvers) (7)
* [Hyperbolic Conservation Laws and Riemann Solvers](#hyperbolic-conservation-laws-and-riemann-solvers) (9)
* [Spectral and High-Order Methods](#spectral-and-high-order-methods) (7)
* [Integral Equation and Boundary Element Methods](#integral-equation-and-boundary-element-methods) (3)
* [PDE Frameworks and General Solvers](#pde-frameworks-and-general-solvers) (7)
* [Teaching Codes](#teaching-codes) (4)

### Multigrid and Fast Elliptic Solvers

[AFAC_solver](https://github.com/Maxhirt/AFAC_solver): Asynchronous Fast adaptive composite Grid solver for partial differential equations allowing variational formulation, using Coarrays for distributed memory parallelism, by Max Hirtenlehner

[cedar](https://github.com/cedar-framework/cedar): robust, variational multigrid library implementing Black Box Multigrid (BoxMG) on large scale parallel systems, by David Moulton, Luke N. Olson and Andrew Reisner

[fishpack](https://github.com/jlokimlin/fishpack): collection of Fortran programs and subroutines that solve 2nd- and 4th-order finite difference approximations to separable elliptic Partial Differential Equations (PDEs), by jlokimlin and t-bltg

[N-Dimensional Solver Multrigrid (NDSM)](https://github.com/sag2021/ndsm): computes the potential (current-free) magnetic field on a rectilinear mesh in a Cartesian box, given the normal component of the magnetic field on each boundary face. An associated paper is [Relative Magnetic Helicity Based on a Periodic Potential Field](https://iopscience.iop.org/article/10.3847/1538-4357/ab8810), by Kai E. Yang et al., Astophysical Journal (2020).

[Octree-mg](https://github.com/jannisteunissen/octree-mg): implements parallel geometric multigrid methods on quadtree/octree grids, which can be used to solve elliptic PDEs such as Poissons's equation. Associated paper: [A geometric multigrid library for quadtree/octree AMR grids coupled to MPI-AMRVAC](https://www.sciencedirect.com/science/article/abs/pii/S001046551930253X), by J. Teunissen and R. Keppens, Computer Physics Communications (2019).

[PoisFFT](https://github.com/LadaF/PoisFFT): solves the Poisson equation on a uniform Cartesian grid using the Fast Fourier Transform, by Vladimír Fuka and Javier Alejandro Acevedo Barroso. It calls the library FFTW3 and (if MPI is used) also PFFT.

[Sequential Software for the Robust Multigrid Technique](https://github.com/simartynenko/Robust_Multigrid_Technique_2020): code associated with book by S. I. Martynenko. Presents basic concepts of modern numerical methods for mathematical modeling of physical and chemical processes in the computational continuum mechanics (thermal conductivity, chemical hydrodynamics, convective heat transfer, electrodynamics, etc.). [Robust_Multigrid_Technique_2021_OpenMP](https://github.com/simartynenko/Robust_Multigrid_Technique_2021_OpenMP) is an OpenMP version.


### Hyperbolic Conservation Laws and Riemann Solvers

[Computational Hyperbolic PDE (chpde)](https://github.com/cpraveen/chpde): codes based on [Clawpack](https://github.com/clawpack/apps) and the books [Finite volume methods for hyperbolic problems (2002)](https://www.cambridge.org/core/books/finite-volume-methods-for-hyperbolic-problems/97D5D1ACB1926DA1D4D52EAD6909E2B9), by Randall J. LeVeque and [Riemann Problems and Jupyter Solutions: Theory and Approximate Solvers for Hyperbolic PDEs (2020)](https://www.clawpack.org/riemann_book/) by David I. Ketcheson, Randall J. LeVeque, and Mauricio J. del Razo

[forestclaw](https://github.com/ForestClaw/forestclaw): parallel, multi-block adaptive finite volume code for solving PDEs on a hierarchy of logically Cartesian meshes

[fortran-weno](https://github.com/dongli/fortran-weno): implements (WENO) weighted essentially non-oscillatory algorithms, by Li Dong and Zhou Lilong

[Generated Interpolations and Derivatives, Exact to Order N (GIDEON)](https://github.com/szaghi/GIDEON): finite-difference and finite-volume stencil operators for HPC: derivatives of order 1 to 6, values and derivatives at faces, conversions between cell averages and point values, centred and upwind, and the 3-D gradient, divergence, curl and Laplacian; flux-form dissipation, filters and compact (Padé) operators with their line solvers, by Stefano Zaghi

[PyClaw](https://github.com/clawpack/pyclaw): Python-based interface to the algorithms of Clawpack and SharpClaw. It also contains the PetClaw package, which adds parallelism through PETSc.

[pyranda](https://github.com/LLNL/pyranda): finite difference solver with Python drivers for arbitrary hyperbolic PDE systems, by Britton Olson. The PDE solver defaults to a 10th order compact finite difference method for spatial derivatives, and a 5-stage, 4th order Runge-Kutta scheme for temporal integration.

[riemann](https://github.com/clawpack/riemann): centralized location for all Clawpack-compatible Riemann solvers

[Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems (RUTH)](https://github.com/szaghi/RUTH): exact and approximate Riemann solvers for HPC: one pure, device-callable kernel per solver, the exact solution as the reference every approximate solver is tested against, no dynamic dispatch where the faces are swept, by Stefano Zaghi

[Smoothness-weighted ENO, TENO and Hybrids (SETH)](https://github.com/szaghi/seth): high-order non-oscillatory reconstruction and interpolation for HPC, by Stefano Zaghi. The successor of [WenOOF](https://github.com/Fortran-FOSS-Programmers/WenOOF): one pure, device-callable kernel per scheme, coefficients as compile-time constants, no dynamic dispatch where the cells are swept.


### Spectral and High-Order Methods

[ChiDG](https://github.com/nwukie/ChiDG): framework for solving sets of partial differential equations using the discontinuous Galerkin method on Chimera-overset grid, by Nathan A. Wukie et al.

[coral](https://github.com/BenMql/coral): spectral PDEs solver for the plane-layer geometry, written in modern Fortran and highly scalable, by BenMql. The name comes from the initial motivation, which was Convection in Rapidly rotating Layers (even though the code has now a much more general scope).

[heatcompact3d](https://github.com/tlestang/heatcompact3d): 3D heat equation solver based on 6th order compact finite differences schemes, by Thibault Lestang

[PadeOps](https://github.com/Howland-Lab/PadeOps): hybrid OpenMP/MPI derivative operators using Compact Difference (6th and 10th Order) and Spectral (Fourier and Chebyshev) Methods to solve PDEs, from Howland-Lab

[pdecheb](https://github.com/ivan-pi/pdecheb): Chebyshev polynomial software for elliptic-parabolic Systems of PDEs, by Ivan Pribec

[Spectral Element Libraries in Fortran (SELF)](https://github.com/FluidNumerics/SELF): object-oriented Fortran library that support the implementation of Spectral Element Methods for solving partial differential equations, by Joe Schoonover. The SELF API is designed based on the assumption that SEM developers and researchers need to be able to implement derivatives in 1-D and divergence, gradient, and curl in 2-D and 3-D on scalar, vector, and tensor functions using spectral collocation, continuous galerkin, and discontinuous galerkin spectral element methods.

[spherepack](https://github.com/jlokimlin/spherepack): computes common spherical differential operators including divergence, vorticity, latitudinal derivatives, gradients, the Laplacian of both scalar and vector functions, and the inverses of these operators, by Jon Lo Kim Lin. For example, given divergence and vorticity, the package can be used to compute velocity components, then the Laplacian inverse can be used to solve the scalar and vector Poisson equations.


### Integral Equation and Boundary Element Methods

[Andromeda](https://github.com/WildSmilodon/Andromeda): Boundary Element Method based code, which solves the Laplace and Stokes partial differential equations in 3D. An associated paper is [Analytical expressions for singular integrals arising from the 3D Laplace and Stokes kernels when using constant or linear triangular and quadrilateral boundary elements](https://www.sciencedirect.com/science/article/pii/S0955799723001133), by Jure Ravnik, <i>Engineering Analysis with Boundary Elements</i> (2023).

[boxcode2d-legacy](https://github.com/mrachh/boxcode2d-legacy): Fortran and Matlab wrapper by Manas Rachh et al. for running the 8th order box code by Greengard and Ethridge, from the paper [A new fast-multipole accelerated poisson solver in two dimensions](https://nyuscholars.nyu.edu/en/publications/a-new-fast-multipole-accelerated-poisson-solver-in-two-dimensions) SIAM Journal of Scientific Computing (2001)

[Surfaces](https://github.com/JamesCBremerJr/Surfaces): Code for discretizing certain singular integral operators given on surfaces, including single and double layer potentials, associated with paper [A Nyström method for weakly singular integral operators on surfaces](https://www.sciencedirect.com/science/article/pii/S002199911200174X), by James Bremer and Zydrunas Gimbutas, Journal of Computational Physics Volume 231, Issue 14, 20 May 2012, Pages 4885-4903


### PDE Frameworks and General Solvers

[ElliFEM](https://github.com/md861/ElliFEM): numerically solves the elliptic family of linear partial differential equations. Examples include the Poisson and Helmholtz equations. Reference: M. Drolia, et al. Enriched finite elements for initial-value problem of transverse electromagnetic waves in time domain. Computers & Structures, 182, 354-367, 2017.

[FOODIE, Fortran Object-Oriented Differential-equations Integration Environment](https://github.com/Fortran-FOSS-Programmers/FOODIE): numerical integration of Differential-equations such as Ordinary and Partial Differential Equations (ODE, PDE), from Fortran-FOSS-Programmers. FOODIE is tailored to the systems arising from the semi-discretization of PDEs, but it is not limited to them.

[lpm-v2](https://github.com/pbosler/lpm-v2): Lagrangian Particle Methods for PDEs. Associated paper: P. Bosler, J. Kent, R. Krasny, and C. Jablonowski. [A Lagrangian particle method with remeshing for tracer transport on the sphere](https://www.sciencedirect.com/science/article/pii/S002199911730253X), Journal of Computational Physics, Volume 340, (2017), Pages 639-654

[MORFEUS](https://github.com/sourceryinstitute/MORFEUS-Source): framework for the solution of partial differential equations (PDEs) written in modern Fortran, from sourceryinstitute. It is object oriented and attempts to provide useful abstractions for the solution of PDEs that are easy to use and performant.

[pigasus](https://github.com/ratnania/pigasus): generic Python package for solving (system of) Partial Differential Equations, by Ahmed Ratnani. Its core is written in Fortran. The aim of Pigasus is to discretize spatial differential operators, which makes it easier to write different time schemes thanks to the oriented object aspect of Python.

[sippp](https://github.com/nschloe/sippp): solves singularly perturbed parabolic problems, by Nico Schlömer. The library contains routines which handle the generation of meshes (in particular layer adapted meshes) when treating singularly perturbed problems as well as a wide range of A-stable Runge-Kutta methods.

[Unstructured Finite Volume Solver](https://github.com/komahanb/unstructured-finite-volume): unstructured Finite Volume Solver for Partial Differential Equations that is standard Fortran 2018, is object-oriented for separation of geometry, physics and solution, uses coarrays for distributed memory parallelism, and uses the pure, elemental, and do concurrent features for shared memory parallelism, by komahanb


### Teaching Codes

[Fortran-Heat-Equation-Solver](https://github.com/KyFaxTeam/Fortran-Heat-Equation-Solver): solves the heat equation in one spatial dimension with the implicit Euler method, spatial discretization by centered finite differences of order 2 and a conjugate gradient solver parallelized with MPI, by Yanel Aina and Elonm

[laplace-2D](https://github.com/TarasKuzyo/laplace-2D): solve Laplace (or Poisson) equation in 2D on a rectangular grid using OpenMP, by Taras Kuzyo

[Numerical Analysis Problems and Solutions](https://github.com/Papelbon/numerical-anal): codes to solve boundary value problems and the time-dependent (time-independent) heat equation over a one dimensional region, by Pavel Kureichyk

[ReCoDE-Turing-Patterns-and-Partial-Differential-Equations](https://github.com/ImperialCollegeLondon/ReCoDE-Turing-Patterns-and-Partial-Differential-Equations): non-linear partial differential equation (PDE) solver, designed to address both boundary value problems (BVP) and initial boundary value problems (IBVP) with temporal progression, by elliot-jamesb et al. It is a component of the Research Computing and Data Science Examples ([ReCoDE](https://www.imperial.ac.uk/admin-services/ict/self-service/research-support/rcs/service-offering/research-software-engineering/case-studies/recode/)) project.
