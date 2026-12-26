## Finite Elements

* [General-Purpose and Structural FEA Programs](#general-purpose-and-structural-fea-programs) (10)
* [FEM Frameworks and Libraries](#fem-frameworks-and-libraries) (7)
* [Shape Functions, Quadrature, Partitioning, and Tensors](#shape-functions-quadrature-partitioning-and-tensors) (7)
* [Specialized Methods (XFEM, Enriched, Boundary Element Coupling)](#specialized-methods-xfem-enriched-boundary-element-coupling) (5)
* [Other](#other) (1)

### General-Purpose and Structural FEA Programs

[CalculiX](https://github.com/Dhondtguido/CalculiX): 3D structural finite element program by Guido Dhondt and Klaus Wittig

[CEOS](https://github.com/josemthiesen/CEOS): non linear finite element code by josemthiesen and BrunoKlahr

[elmerfem](https://github.com/ElmerCSC/elmerfem): finite element software for numerical solution of partial differential equations. Elmer is capable of handling any number of equations and is therefore ideally suited for the simulation of multiphysical problems.

[feappv](https://github.com/sanjayg0/feappv): free personal version of the [FEAP](http://projects.ce.berkeley.edu/feap/) (A Finite Element Analysis Program), associated with the book [The Finite Element Method: Its Basis and Fundamentals, 7th ed.](https://www.elsevier.com/books/the-finite-element-method-its-basis-and-fundamentals/zienkiewicz/978-1-85617-633-0), by O.C. Zienkiewicz, R.L. Taylor and J.Z. Zhu, Elsevier, Oxford, 2013

[FEM](https://github.com/viktorrobin/FEM): finite element modelling in Fortran for structural problems, solid mechanics, geotechnic and artificially structured soil, by Victor Robin

[FrontISTR](https://github.com/FrontISTR/FrontISTR): Large-Scale Parallel FEM Program for Nonlinear Structural Analysis, by Naoki Morita et al.

[MYSTRAN](https://github.com/dr-bill-c/MYSTRAN): general purpose finite element analysis computer program for structures that can be modeled as linear (i.e. displacements, forces and stresses proportional to applied load), by dr-bill-c et al.

[NASTRAN-95](https://github.com/nasa/NASTRAN-95): NASA Structural Analysis System, a finite element analysis program (FEA) completed in the early 1970's

[OpenRadioss](https://github.com/OpenRadioss/OpenRadioss): industry-proven analysis solution that helps users evaluate and optimize product performance for highly nonlinear problems under dynamic loadings. For more than 30 years, organizations have used Altair Radioss to streamline and optimize the digital design process, replace costly physical tests with quick and efficient simulation, and speed up design optimization iterations.

[OpenSTAP](https://github.com/HaoguangYang/OpenSTAP): FEM solver by Haoguang Yang based on [STAP90](https://github.com/xzhang66/STAP90) by Xiong Zhang. Basic elements and some advanced elements and methods are added, as well as an Abaqus interface.


### FEM Frameworks and Libraries

[easifem-base](https://github.com/easifem/base): framework for developing finite element code in modern Fortran for solving PDEs, by vickysharma0812

[fem_solver](https://github.com/jchristopherson/fem_solver): library for building and solving finite element models, by Jason Christopherson. It includes formulations for thermal, electrical, electrostatic, and structural problems, backed by shared mesh, assembly, constraint, and solver tools.

[Finite Element Multiphysics PARallel solvers (FEMPAR)](https://github.com/fempar/fempar): scientific software for the simulation of problems governed by partial differential equations (PDEs). It provides a set of state-of-the-art numerical discretizations, including finite element methods, discontinuous Galerkin methods, XFEM, and spline-based functional spaces.

[fortfem](https://github.com/lazy-fortran/fortfem): library for finite-element and boundary-element methods, with structure-preserving (finite-element exterior calculus) discretisations, open-boundary operators and sparse direct solves, by Christopher Albert et al.

[hp3d](https://github.com/Oden-EAG/hp3d): scalable MPI/OpenMP hp-adaptive finite element software library for complex multiphysics applications, by Stefan Henneking et al.

[ParaFEM](https://github.com/ParaFEM/ParaFEM): open source parallel finite element analysis library that is documented by the text book "Programming the Finite Element Method"

[ParallelFEM-Fortran](https://github.com/chennachaos/PFEMFort): Parallel programming for Finite Element Analysis using Fortran and PETSc, by chennachaos. This code includes several parallel implementations for the Lapalace equation and linear elasticity in 2D and 3D.


### Shape Functions, Quadrature, Partitioning, and Tensors

[fortran_cubatures](https://github.com/willklausler/fortran_cubatures): numerical integration - primarily Gaussian integration - derived type for finite elements in 1 to 3 dimensions, by Will Klausler. Unit tests verify sum of weights, abscissae means, and polynomial integration.

[fortran_shapefuncs](https://github.com/willklausler/fortran_shapefuncs): interpolation function derived type for standard domains (Lagrange) and infinite domains for finite elements in 1 to 3 dimensions, providing the functions as well as first and second derivatives with respect to the natural coordinates, by Will Klausler.

[metis-fpm](https://github.com/gnikit/metis-fpm): Fortran API and a source repackaging by gnikit of [METIS](https://github.com/KarypisLab/METIS), a set of serial programs for partitioning graphs, partitioning finite element meshes, and producing fill reducing orderings for sparse matrices, from KarypisLab

[ParMETIS for fpm](https://github.com/gnikit/parmetis-fpm): Fortran API and a source repackaging by gnikit of [ParMETIS](https://github.com/KarypisLab/ParMETIS), an MPI-based library for partitioning graphs, serial programs for partitioning graphs, partitioning finite element meshes, and producing fill reducing orderings for sparse matrices, from KarypisLab

[rbf](https://github.com/nasa/rbf): mode shape interpolation via radial basis functions, by Steven J. Massey

[sam-lib](https://github.com/SAP/sam-lib): collection of FORTRAN 77 subroutines, originally by Kolbein Bell, for handling different tasks in finite element method solvers, such as the assembly of element matrices into their global counterparts, solving global linear systems of equations, solving eigenvalue problems, and some other lower-level matrix utilities

[tensor-algebra](https://github.com/CfKu/tensor-algebra): some frequently required methods for the implementation of problems in the field of continuum mechanics, e.g. tensor algebra, by CfKu. These methods are usually needed and used to implement user subroutines in finite element software written in Fortran.


### Specialized Methods (XFEM, Enriched, Boundary Element Coupling)

[calliope](https://github.com/mfeproject/calliope): project by N. N. Carlson to create general 1D, 2D, and 3D GWMFE reference codes, implemented in modern object-oriented Fortran, that will replace the original archaic Fortran 77 codes in [legacy-gwmfe](https://github.com/mfeproject/legacy-gwmfe), associated with paper N. N. Carlson and K. Miller, [Design and Application of a Gradient-Weighted Moving Finite Element Code II: in Two Dimensions](https://epubs.siam.org/doi/10.1137/S1064827594269561), SIAM J. Sci. Comput., 19(3), 766-798 (1998)

[HypFEM](https://github.com/md861/HypFEM): enriched finite element solution space based numerical solver for initial-boundary value problems in hyperbolic linear PDEs, by md861

[MultiFEBE](https://github.com/mmc-siani-es/MultiFEBE): associated with paper [MultiFEBE: A multi-domain finite element–boundary element solver for linear mixed-dimensional mechanical problems](https://www.sciencedirect.com/science/article/pii/S2352711022001832), by D.R. Bordón, G.M. Álamo, L.A. Padrón, J.J. Aznárez, O. Maeso, SoftwareX 20, 101265, 2022

[Nodal Position Finite Element Method (NPFEM)](https://github.com/PeachYao/NPFEM): robust approach for finite element analysis that uses nodal positions rather than displacements to evaluate element strain and strain energy, by Fuzhen Yao

[PhiPsi_XFEM_Fortran_Codes_Early_Version](https://github.com/PhiPsi-Software/PhiPsi_XFEM_Fortran_Codes_Early_Version): computational solid mechanics program, which involves the extended finite element method (XFEM), as well as the finite element method (FEM), by Shi Fang. Supported analysis types are 2D and 3D static analysis, 2D and 3D hydraulic fracturing analysis, 2D and 3D dynamic analysis, and 2D field problems analysis.


### Other

[simple Discrete Element Method (sDEM)](https://github.com/GongZheng-Justin/sDEM): simple parallel DEM code by Zheng Gong, with the following features: MPI parallelization by means of 2D Domain Decomposition, the ability to handle particles with different diameters, both linear and non-linear contact force models, and NBS-Munjiza (Non Binary Search - Munjiza) contact search algorithm
