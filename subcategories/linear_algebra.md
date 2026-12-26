## Linear Algebra

* [BLAS and LAPACK Implementations and Interfaces](#blas-and-lapack-implementations-and-interfaces) (20)
* [Dense Eigenvalue and SVD Solvers](#dense-eigenvalue-and-svd-solvers) (11)
* [Sparse Matrix Formats and Operations](#sparse-matrix-formats-and-operations) (8)
* [Sparse Direct Solvers](#sparse-direct-solvers) (7)
* [Iterative Solvers, Preconditioners, and Sparse Eigensolvers](#iterative-solvers-preconditioners-and-sparse-eigensolvers) (19)
* [Parallel and Distributed Linear Algebra](#parallel-and-distributed-linear-algebra) (15)
* [Low-Rank Approximation and Tensors](#low-rank-approximation-and-tensors) (7)
* [Least Squares](#least-squares) (5)
* [Matrix Functions and Matrix Equations](#matrix-functions-and-matrix-equations) (5)
* [General Matrix Libraries and Teaching Codes](#general-matrix-libraries-and-teaching-codes) (13)
* [Factorization Updates and Structured Matrices](#factorization-updates-and-structured-matrices) (6)
* [Other](#other) (4)

### BLAS and LAPACK Implementations and Interfaces

[Automatically Tuned Linear Algebra Software (ATLAS)](https://github.com/math-atlas/math-atlas): applies empirical techniques in order to provide portable performance. At present, it provides C and Fortran77 interfaces to a portably efficient BLAS implementation, as well as a few routines from LAPACK.

[blas-interface](https://github.com/awvwgk/blas-interface): interface declarations for basic linear algebra subprograms, by Sebastian Ehlert

[BLAS77Interface](https://github.com/foxtran/BLAS77Interface/): modules and wrappers for BLAS and LAPACK routines, by foxtran and acidicMercury8. The goal is to expose all BLAS/LAPACK interfaces through type-safe Fortran modules, enabling safer usage of BLAS/LAPACK and optional masking or renaming of BLAS/LAPACK symbols.

[blis-fortran](https://github.com/ivan-pi/blis-fortran): prototype bindings by Ivan Pribec for the [BLIS](https://github.com/flame/blis) (BLAS-like Library Instantiation Software) framework, that can be used to perform high-performance dense linear algebra operations via a BLAS-like API

[eplinalg](https://github.com/kyungminlee/eplinalg): automated type-migration pipeline for the classical numerical-linear-algebra stack — BLAS, BLACS, LAPACK, PBLAS, ScaLAPACK, MUMPS — retargeted from the standard DOUBLE PRECISION / DOUBLE COMPLEX working type to a wider arithmetic, by Kyungmin Lee

[FlexiBLAS](https://github.com/mpimd-csc/flexiblas): wrapper library that enables the exchange of the BLAS (Basic Linear Algebra System) and LAPACK (Linear Algebra PACKage) implementation used in an executable without recompiling or re-linking it, by Martin Köhler and Jens Saak

[ForBLAS](https://github.com/gha3mi/forblas): compile the BLAS and their drivers using the Fortran Package Manager, by Seyed Ali Ghasemi. [ForLAPACK](ForLAPACK) does so for LAPACK. 

[fortran-lapack](https://github.com/perazz/fortran-lapack): modern Fortran implementation of the Reference-LAPACK library, by Federico Perini. The reference Fortran 77 library is automatically downloaded from its master repository, and processed to create Modern Fortran modules with full explicit typing features.

[fortran-lapack-examples](https://github.com/perazz/fortran-lapack-examples): FortranCon 2025: Precision-Agnostic BLAS/LAPACK and Modern Linear Algebra API Presentation Materials and Examples, by Federico Perini et al.

[lapack](https://github.com/Reference-LAPACK/lapack): subroutines for solving the most commonly occurring problems in numerical linear algebra

[LAPACK95](https://github.com/scivision/LAPACK95): CMake and Meson enhanced mirror of Netlib LAPACK95, from SciVision

[LAPACK_Examples](https://github.com/numericalalgorithmsgroup/LAPACK_Examples): example programs showing how to call LAPACK driver and computational routines (Fortran double precision), from numericalalgorithmsgroup

[LIBXSMM](https://github.com/hfp/libxsmm): library for specialized dense and sparse matrix operations as well as for deep learning primitives such as small convolutions, from hfp

[linalg](https://github.com/jchristopherson/linalg): linear algebra library that provides a user-friendly interface to several BLAS and LAPACK routines, by jchristopherson

[linalg_fortran](https://github.com/Euler-37/linalg_fortran): interface to Lapack procedures that invert matrices, compute determinants, compute eigenvalues and eigenvectors of symmetric or Hermitian matrices, and compute U*A*U.T, by Euler-37

[LinAlgf90](https://github.com/Takayuki-Miyagi/LinAlgf90): modern Fortran wrappers for the eigenvalue functionality of Lapack, by Takayuki Miyagi

[M_blas](https://github.com/urbanjost/M_blas): Fortran BLAS library implemented as a free-format module, by urbanjost

[mfi](https://github.com/14NGiestas/mfi): modern Fortran Interfaces to BLAS and LAPACK, by 14NGiestas

[OpenBLAS](https://github.com/xianyi/OpenBLAS): optimized BLAS library based on GotoBLAS2 1.13 BSD version, by xianyi

[spag_lapack](https://github.com/urbanjost/spag_lapack): experimental WIP of LAPACK processed with plusFORT spag(1) and configured to build with FPM, by urbanjost


### Dense Eigenvalue and SVD Solvers

[Eigensolver_gpu](https://github.com/NVIDIA/Eigensolver_gpu): generalized eigensolver for symmetric/hermetian-definite eigenproblems with functionality similar to the DSYGVD/X or ZHEGVD/X functions available within LAPACK/MAGMA, by Josh Romero et al. This solver has less dependencies on CPU computation than comparable implementations within MAGMA, which may be of benefit to systems with limited CPU resources or to users without access to high-performing CPU LAPACK libraries.

[eigensolvers based on unitary core transformations (eiscor)](https://github.com/eiscor/eiscor): subroutines for accurately and efficiently solving matrix eigenvalue problems using essentially 2x2 unitary matrices. An associated paper is Jared L. Aurentz, Thomas Mach, Raf Vandebril, and David S. Watkins. [Fast and stable unitary QR algorithm](https://etna.math.kent.edu/volumes/2011-2020/vol44/abstract.php?vol=44&pages=327-341). Electronic Transactions on Numerical Analysis. Vol. 44, pp. 327-341. 2015.

[FLAPWxHZ](https://github.com/venovako/FLAPWxHZ): Hari-Zimmermann complex generalized hyperbolic SVD and EVD. Associated paper: [The LAPW Method with Eigendecomposition Based on the Hari--Zimmermann Generalized Hyperbolic SVD](https://epubs.siam.org/doi/10.1137/19M1277813), by Sanja Singer, Edoardo Di Napoli, Vedran Novaković, and Gayatri Čaklović, SIAM Journal on Scientific Computing, Vol. 42, Iss. 5 (2020)

[ForSVD](https://github.com/gha3mi/forsvd) provides functions and subroutines for calculating the singular value decomposition (SVD) of a matrix, calling LAPACK. [ForEig](https://github.com/gha3mi/foreig) calculates eigenvalues and eigenvectors using LAPACK or MKL. [ForPCA](https://github.com/gha3mi/forpca) does principal component analysis (PCA).

[HSSPACK](https://github.com/shengguolsg/HSSPACK): fast algorithms for the symmetric tridiagonal eigenvalue problems, the bidiagonal SVD and the banded DC problems, which are based on the hierarchically semiseparable (HSS) matrix techniques. Associated paper: [An improved divide-and-conquer algorithm for the banded matrices with narrow bandwidths](https://www.sciencedirect.com/science/article/pii/S0898122116301249), by Xiangke Liao et al., Computers & Mathematics with Applications (2016)

[JACSD](https://github.com/venovako/JACSD): utilities for the Jacobi-type (G/H)SVD algorithms and beyond, plus a Cosine-Sine Decomposition tester, by Vedran Novaković. Associated projects [here](https://github.com/venovako)

[JKogb](https://github.com/venovako/JKogb): software supplement for the paper [Kogbetliantz-type algorithm for the hyperbolic SVD](https://link.springer.com/article/10.1007/s11075-021-01197-4), by Vedran Novakovi & Sanja Singer, Numerical Algorithms (2022). Also [KogAcc](https://github.com/venovako/KogAcc), a portable Kogbetliantz-type SVD for general matrices

[keksipurkki-demos-qr](https://github.com/keksipurkki/keksipurkki-demos-qr): implicit QR method, by Elias Toivanen

[PROPACK](https://github.com/poulson/PROPACK): set of functions for computing the singular value decomposition of large and sparse or structured matrices  

[STCollection](https://github.com/oamarques/STCollection): contains matrices that have been used for testing LAPACK's symmetric tridiagonal eigensolvers and bidiagonal SVD algorithms. The collection includes symmetric tridiagonal matrices and (upper) bidiagonal matrices. The original set of matrices in the collection has been described in Marques, Demmel, Voemel, and Parlett, [A Testing Infrastructure for Symmetric Tridiagonal Eigensolvers](https://people.eecs.berkeley.edu/~demmel/Demmel_pubs_07_11_final/J82_Alg880_Testing_Infrastructure_for_LAPACK.pdf), ACM TOMS, 35:2008. 

[Zolo-SVD](https://github.com/shengguolsg/Zolo-SVD): implements QDWH-PD, QDWH-SVD, and Zolo-SVD algorithms. It uses the [ELPA](https://pure.mpg.de/rest/items/item_2029617/component/file_2030620/content) package to compute the eigendecompositions when computing SVD. A structured QR factorization algorithm is also included, which are modified from Scalapack routines and are usually faster. Associated paper: [A high performance implementation of Zolo-SVD algorithm on distributed memory systems](https://www.sciencedirect.com/science/article/abs/pii/S0167819118301807), by Shengguo Li et al., Parallel Computing (2019).


### Sparse Matrix Formats and Operations

[fortran_csr](https://github.com/cometscome/fortran_csr): library to construct and multiply a matrix in compressed sparse row (CSR) format, by Yuki Nagai

[FSPARSE](https://github.com/jalvesz/FSPARSE): object-oriented API for sparse matrices with some basic kernels and utility functions, such as conversion from dense matrices and matrix-vector products, by jalvesz. Supported sparse matrix types are COordinate Sparse format (COO), Compressed Sparse Row format (CSR), Compressed Sparse Column format (CSC), and [ELLPACK](https://people.math.sc.edu/Burkardt/data/sparse_ellpack/sparse_ellpack.html) (ELL).

[hello-sparse-blas](https://github.com/jfdev001/hello-sparse-blas): minimal sparse BLAS CMake project with Fortran and Intel MKL, demonstrating sparse matrix-vector multiplication, by Jared Frazier

[libsparse](https://github.com/jvdp1/libsparse): Fortran 2003 library that provides objects to create and handle rectangular and square sparse matrices using different formats: Linked List, COOrdinate storage (with elements stored using a hashing function), or Compressed Row Storage, by Jeremie Vandenplas. The library relies on different libraries, such as BLAS/LAPACK libraries, PARDISO (at this stage, Intel MKL PARDISO), and METIS 5. 

[spam: SPArse Matrix](https://github.com/cran/spam): set of R functions for sparse matrix algebra with underlying Fortran code. An associated paper is [Block Sparse Cholesky Algorithms on Advanced Uniprocessor Computers](https://epubs.siam.org/doi/10.1137/0914063), by Esmond G. Ng and Barry W. Peyton, SIAM Journal on Scientific Computing (1993).

[SParse matrices in Object-Oriented Fortran (SPOOF)](https://github.com/samharrison7/spoof): modern, object-oriented Fortran library for sparse matrix computations, by Sam Harrison. It largely draws on the SPARSKIT library, adding an object-oriented interface to improve usability.

[sparse_fortran](https://github.com/Euler-37/sparse_fortran): derived types for sparse matrices in COO and CSR format with functions for matrix multiplication, by Euler-37

[sparseSET](https://github.com/dorivalpiedadeneto/sparseSET): library for assembling sparse matrices, by Dorival Piedade Neto et al.


### Sparse Direct Solvers

[fortsparse](https://github.com/lazy-fortran/fortsparse): backend-pluggable sparse direct solver, by Christopher Albert. It solves square real or complex double systems `A x = b` through one public API, independent of the library that does the factorization. 

[lusol](https://github.com/jacobwilliams/lusol): sparse LU factorization for square and rectangular matrices A, with Bartels-Golub-Reid updates for column replacement and other rank-1 modifications, by Michael Saunders, updated by Jacob Williams

[MSOLV](https://github.com/TRIBO-Pprime/MSOLV): API for the direct sparse solvers [MUMPS](https://mumps-solver.org/index.php), [UMFPACK](https://en.wikipedia.org/wiki/UMFPACK), [SuperLU](https://github.com/xiaoyeli/superlu), and [MA48](http://www.hsl.rl.ac.uk/catalogue/ma48.html), by Arthur Francisco

[qdldl-fortran](https://github.com/jacobwilliams/qdldl-fortran): port of QDLDL, the sparse $LDL^T$ solver for quasi-definite matrices used inside the OSQP solver, by Jacob Williams. It comes with fill-reducing orderings (AMD and reverse Cuthill–McKee) and an object-oriented interface. 

[Sparse Parallel Robust Algorithm Library (SPRAL)](https://github.com/ralna/spral): library for sparse linear algebra and associated algorithms. It is primarily developed by the Numerical Analysis group at STFC Rutherford Appleton Laboratory.

[sparse-fortran](https://github.com/scivision/sparse-fortran): sparse array examples using MUMPS, Scalapack, BLACS, PARDISO with CMake and Meson, from SciVision

[SpLLT](https://github.com/NLAFET/SpLLT): sparse direct solver for computing the solution of symmetric positive definite linear systems, from NLAFET. The factorization phase, which is the most computationally intensive part, is based on a task-based Cholesky algorithm and the parallel code is implemented using a runtime system. 


### Iterative Solvers, Preconditioners, and Sparse Eigensolvers

[aldaas2021robust](https://github.com/prj-/aldaas2021robust): code asssociated with paper by Al Daas, Hussam and Jolivet, Pierre and Scott, Jennifer A., "A Robust Algebraic Domain Decomposition Preconditioner for Sparse Normal Equations", 2021, SIAM Journal on Scientific Computing

[amg4psblas](https://github.com/sfilippone/amg4psblas): Algebraic Multigrid Package based on PSBLAS (Parallel Sparse BLAS version 3.7), for the iterative solution of large and sparse linear systems, by sfilippone et al.

[arpack-ng](https://github.com/opencollab/arpack-ng): collection of Fortran77 subroutines designed to solve large scale eigenvalue problems, from opencollab

[ARPACK_PARPACK](https://github.com/KingJGod/ARPACK_PARPACK): solves large eigenvalue problems in double precision in standard Fortran 90, by KingJGod

[BLZPACK](https://github.com/oamarques/BLZPACK): set of subprograms to compute the eigenvalues and eigenvectors (x) of the "standard" eigenvalue problem or the "generalized" eigenvalue problem for sparse symmetric matrices, by Osni Marques

[diaglib](https://github.com/Molecolab-Pisa/diaglib): library of matrix-free iterative algorithms to compute a few eigenvalues and eigenvectors of large matrices, by Ivan Gianni et al. The available algorithms are locally optimal block preconditioned conjugate gradient and [Davidson-Liu](https://gqcg-res.github.io/knowdes/the-davidson-liu-diagonalization-method.html).

[Fortran_Davidson](https://github.com/NLESC-JCER/Fortran_Davidson): Modern Fortran implementation of the Davidson diagonalization algorithms, from NLESC-JCER

[Induced Dimension Reduction (IDRS-package)](https://github.com/mbvangijzen/IDRS-package): package for solving large and sparse nonsymmetric linear systems of equations, by Martin van Gijzen. An iteration parameter determines the amount of vector operations and storage required by the method.

[kiss](https://github.com/ivan-pi/kiss): Krylov-based iterative sparse solvers, by Ivan Pribec

[Lanczos_Iterator](https://github.com/lanczos-iterator/Lanczos_Iterator): Lanczos program for large sparse Hermitian matrices, by F. D. M. Haldane -- Fortran with a C99 interface. It obtains maximally-accurate low-lying eigenvalues and the corresponding orthonormal eigenvectors.

[LightKrylov](https://github.com/nekStab/LightKrylov): provides a simple set of Krylov-based techniques to study the spectral properties of the exponential propagator. Associated paper: R. S. Frantz, J.-Ch. Loiseau, and J.-Ch. Robinet. [Krylov methods for large-scale dynamical systems: applications in fluid dynamics.](https://asmedigitalcollection.asme.org/appliedmechanicsreviews/article-abstract/75/3/030802/1156502/Krylov-Methods-for-Large-Scale-Dynamical-Systems?redirectedFrom=fulltext) Appl. Mech. Rev., 2023.

[linear_system_solvers](https://github.com/M-Badri/linear_system_solvers): wrappers by M-Badri for libraries solving systems of linear equations, including [Lis: Library of Iterative Solvers for Linear Systems](https://www.ssisc.org/lis/index.en.html)

[minres](https://github.com/willdickson/minres): implementation of MINRES by Will Dickson based on the original Fortran 90 code by Chris Paige, Sou-Cheng Choi, and Michael Saunders, which solves sparse symmetric systems Ax = b

[pcgcoarray](https://github.com/jvdp1/pcgcoarray): Coarray Fortran library and programs for running some iterative solvers in parallel, by Jeremie Vandenplas. The iterative solvers currently implemented are Chebyshev, Conjugate Gradient (CG), Preconditioned CG (PCG), and Flexible PCG.

[PFLARE](https://github.com/stevendargaville/PFLARE): library to solve linear systems in parallel with PETSc, with interfaces in C, Fortran, and Python. An associated paper is [AIR multigrid with GMRES polynomials (AIRG) and additive preconditioners for Boltzmann transport](https://www.sciencedirect.com/science/article/pii/S0021999124005904), by Steven Dargaville et al., Journal of Computational Physics (2024).

[polynomial_arnoldi](https://github.com/loiseaujc/polynomial_arnoldi): polynomial Arnoldi preconditioner for GMRES, applied to the 2D Poisson equation, by Jean-Christophe Loiseau

[SOLVERS_BCGSTAB_GMRES](https://github.com/JNSresearcher/SOLVERS_BCGSTAB_GMRES): BiConjugate Gradient STABilization (BiCGSTAB) and Generalized Minimum RESidual (GMRES) methods for solving sparse linear systems, with an application to calculating of three-dimensional fields, by J. Sochor

[Sparse Iterative parallel linear solver](https://github.com/tueboesen/Sparse-iterative-parallel-linear-solver): developed in Fortran/OpenMP by Tue Bosen, and designed with focus on speed especially in parallel. The code uses a block-splitting of the linear system without any overlap. It is intended to be used on matrices which have already been reordered using a reverse Cuthill-Mckee reordering.

[transpose-free Quasi Minimal Resdiual library for GPUs (tfQMRgpu)](https://github.com/real-space/tfQMRgpu): solves linear equations for several right hand sides (RHSs) at a time using *vectorization* over CUDA threads, for block sparse matrices in BSR format, by Paul Baumeister et al. Written in CUDA C and callable from Fortran.


### Parallel and Distributed Linear Algebra

[bddcml](https://github.com/sistek/bddcml): massively parallel solver of systems of linear equations using Multilevel Balancing Domain Decomposition based on Constraints (BDDC), by sistek

[cosma_fortran_example](https://github.com/moritzleucke/cosma_fortran_example): minimal example of how to call Communication-Optimal-Matrix-Multiplication (COSMA) pxgemm from Fortran, by Moritz Leucke

[DBCSR](https://github.com/cp2k/dbcsr): Distributed Block Compressed Sparse Row matrix library, by cp2k

[DLA-Future-Fortran](https://github.com/eth-cscs/DLA-Future-Fortran): interface for [DLA-Future](https://github.com/eth-cscs/DLA-Future), a C++ task-based linear algebra library providing GPU-enabled distributed eigensolvers, by Rocco Meli et al.

[EigenExa](https://github.com/RIKEN-RCCS/EigenExa): high-performance parallel eigenvalue solver, from the [RIKEN Center for Computational Science](https://www.r-ccs.riken.jp/en/), that works on many cutting-edge HPC platforms, including the [K Computer](https://www.riken.jp/en/collab/resources/kcomputer/)

[Eigenvalue SoLvers for Petaflop-Applications (ELPA)](https://github.com/marekandreas/elpa): scalable eigensolver for dense, symmetric (Hermitian) matrices

[GEVP-PDHGEQZ](https://github.com/NLAFET/GEVP-PDHGEQZ): parallel ScaLAPACK-style package of routines for solving nonsymmetric real generalized eigenvalue problems, from NLAFET

[Monolis](https://github.com/nqomorita/monolis): Morita's non-overlapping / overlapping domain decomposition based linear equation solver. Has both a direct solver (LU) and many iterative solvers

[MPI_GEVP](https://github.com/sims-code/MPI_GEVP): Fortran 90+ program for solving the generalized eigenvalue problem on distributed computers, by sims-code

[PaScaL_TDMA](https://github.com/MPMC-Lab/PaScaL_TDMA): efficient and scalable computational procedure to solve many tridiagonal systems in multi-dimensional partial differential equations, from MPMC-Lab

[PSBLAS3](https://github.com/sfilippone/psblas3): Parallel Sparse Basic Linear Algebra Subroutines, from sfilippone

[PSMMA_Git](https://github.com/shengguolsg/PSMMA_Git): Parallel Structured Matrix Multiplication Algorithms for low-rank displacement matrices, including Toeplitz, Hankel, Cauchy and Vandermonde matrices, by Shengguo Li. 

[scalapack](https://github.com/Reference-ScaLAPACK/scalapack): library of high-performance linear algebra routines for parallel distributed memory machines. ScaLAPACK solves dense and banded linear systems, least squares problems, eigenvalue problems, and singular value problems.

[ScalapackFx](https://github.com/dftbplus/scalapackfx): modern Fortran 2003 wrappers for the routines of the ScaLAPACK library, by Ben Hourahine et al. Currently mostly the routines related to diagonalization are covered.

[SEVP-PDHSEQR-Alg953](https://github.com/NLAFET/SEVP-PDHSEQR-Alg953): parallel ScaLAPACK-style library for solving nonsymmetric standard eigenvalue problems, using the Hessenberg QR algorithm with aggressive early deflation on distributed memory HPC systems, from NLAFET


### Low-Rank Approximation and Tensors

[ButterflyPACK](https://github.com/liuyangzhuan/ButterflyPACK): software for rapidly solving large-scale dense linear systems that exhibit off-diagonal rank-deficiency, by liuyangzhuan

[Interpolative Decomposition Library (libid)](https://github.com/fastalgorithms/libid): a related preprint is [ID: a software package for low-rank approximation of matrices via interpolative decompositions](https://tygert.com/id_doc.4.pdf), by P. Martinsson et al. (2014)

[LRAP](https://github.com/sbudzinskiy/LRAP): subroutines for the constrained low-rank approximation of matrices and tensors: low-rank nonnegative matrix and tensor approximation, 
low-rank nonnegative matrix completion, and low-rank matrix and tensor approximation in the maximum norm, associated with paper [On the distance to low-rank matrices in the maximum norm.](https://www.sciencedirect.com/science/article/pii/S0024379524000570), by Stanislav Budzinskiy, Linear Algebra Appl (2024)

[MARIA-Fortran](https://github.com/sbudzinskiy/MARIA-Fortran): library for working with low-rank matrices and tensors: truncated SVD, truncated SVD with sketching, adaptive cross approximation with rook pivoting, cross approximation based on the maximum-volume principle, cross approximation based on the maximum-projective-volume principle, elements of Riemannian geometry of fixed-rank matrices, and tensor-train SVD, by Stanislav Budzinskiy

[Spectrum-Revealing CUR (SR-CUR)](https://github.com/Rioghasarig/sr-cur): tool for the low rank CUR decomposition of sparse matrices, by Onyebuchi Ekenta. SR-CUR implements a novel CUR decomposition method that allows it to scale to larger matrices and produce more accurate factorizations than previous methods.

[TensorTools](https://github.com/llamm-de/tensor_tools): modern Fortran library for tensor calculus, by Lukas Lamm

[tt-fort](https://github.com/oseledets/tt-fort): Fortran computing core of the TT-Toolbox. It also includes two slightly customized libraries for doing fast local solvers in eigenvalue and dynamical problems.


### Least Squares

[fortran_lsp](https://github.com/ivan-pi/fortran_lsp): Fortran routines from "Solving Least Squares Problems" by C. Lawson and R. Hanson, with improved interfaces, from ivan-pi

[LSMR](https://github.com/jacobwilliams/LSMR): code for sparse equations and least squares, originally by David Fong and Michael Saunders, updated by Jacob Williams

[LSQR](https://github.com/jacobwilliams/LSQR): Fortran 2008 edition of [LSQR](https://web.stanford.edu/group/SOL/software/lsqr/), a conjugate-gradient type method for solving sparse linear equations and sparse least-squares problems, by Jacob Williams.

[nnls](https://github.com/cuamll/nnls): non-negative least squares (NNLS) solver calling BLAS and LAPACK, by cuamll

[vanhuffel](https://github.com/ivan-pi/vanhuffel): partial total least squares routines from Sabine Van Huffel


### Matrix Functions and Matrix Equations

[expokit](https://github.com/rasmusgo/expokit): matrix exponential package

[Matrix Equations PACKage (MEPACK)](https://github.com/mpimd-csc/mepack): library for the solution of dense Sylvester-like matrix equations, by Martin Köhler. Martin Köhler

[Minimum Split Checkerboard Decomposition (MSCBDECOMP)](https://github.com/CaptainSifff/mscbdecomp): obtain sparse representations of the matrix exponential, by CaptainSifffl. Reference: Minimal Split Checkerboard Method for Exponentiating Sparse Matrices and Its Applications in Quantum Statistical Mechanics, by Che-Rung Lee, SIAM J. Sci. Comput. 35-2 (2013), pp. C143-C171, https://doi.org/10.1137/110838716

[NTPoly](https://github.com/william-dawson/ntpoly): massively parallel library for computing the functions of sparse matrices, by william-dawson

[psfun](https://github.com/Cirdans-Home/psfun): library under development focused on the computation of matrix-function vector products equation for large and sparse matrix in a distributed setting, by Fabio Durastante and Salvatore Filippone


### General Matrix Libraries and Teaching Codes

[Bolander-Linear-Algebra-Library](https://github.com/bolanderc/Bolander-Linear-Algebra-Library): implements several numerical linear algebra techniques for solving systems of equations, finding eigenvalues and decomposition techniques, by Christian Bolander

[ForDot](https://github.com/gha3mi/fordot): overloads the dot_product function to enable efficient dot product with/without coarrays, by Seyed Ali Ghasemi

[ForInv](https://github.com/gha3mi/forinv) calculates the inverse and pseudoinverse of a matrix.

[ForMatMul](https://github.com/gha3mi/formatmul): library that overloads the matmul function to enable efficient matrix multiplication with coarrays, by Seyed Ali Ghasemi

[Fortran GeneraL Math modules (fglm)](https://github.com/jordan4ibanez/fglm): defines types and operations for a 4x4 matrix and 3-element vectors, for `int32`, `real32`, and `real64` data, providing some functionality of the JOML – Java OpenGL Math Library, by jordan4ibanez

[fortran_lu_solver](https://github.com/fluman4u/fortran_lu_solver): high-performance library for performing LU matrix factorization and solving systems of linear equations, by fluman4u. It employs a partially pivoting algorithm to ensure numerical stability and includes a complete test suite and application examples.

[FortranMatrix](https://github.com/KNAnagnostop/FortranMatrix): code for matrix multiplication, trace, hermitianization, special matices, Pauli matrices, sorting, as well as more complicated calculations like computing eigenvalues, eigenvectors, determinants, Pfaffians, inverse of a matrix, and tensor products, calling Lapack and BLAS, by Konstantinos Anagnostopoulos

[Lin_Alg](https://github.com/Quentin-Marecat/Lin_Alg): pedagogical codes for Cholesky, QR, and Hessenberg decompositions, Gram-Schmidt orthonormalization, matrix inversion, RQ process diagonalization + shift method, Jacobi diagonalization, iterative power diagonalization + shift method, eigenvectors using iterative method, and A.x = b solution with residual improvement, by Quentin Marecat

[M_LA](https://github.com/urbanjost/M_LA): small collection of linear algebra routines, including reshaping an array, creating a [magic square](https://en.wikipedia.org/wiki/Magic_square) array, and computing the determinant and inverse of a matrix, by urbanjost

[Matran](https://github.com/Beliavsky/Matran): wrapper that implements matrix operations and computes matrix decompositions using Lapack and the Blas, by G. W. Stewart. Although Matran is not based on a formally defined matrix language, it provides the flavor and convenience of coding in matrix oriented systems like Matlab or Octave.

[minila](https://github.com/ghbrown/minila): lightweight, standalone set of common linear algebraic operations for vectors and matrices, by Gabriel Brown

[moa-fortran](https://github.com/wyphan/moa-fortran): Mathematics of Arrays library for modern Fortran, by Wileam Y. Phan

[Visual-Fortran-Solvers](https://github.com/Niceno/Visual-Fortran-Solvers): linear equation solvers, including preconditioned conjugagate gradient, by Bojan Niceno, adapted from [Numerical Analysis: Mathematics of Scientific Computing](https://web.ma.utexas.edu/CNA/NA3/), by David Kincaid & Ward Cheney, using OpenACC to access GPUs


### Factorization Updates and Structured Matrices

[Bidiagonal updating algorithms (BDUP)](https://github.com/johannesbrust/bdup): algorithms to use Givens rotations to restore the updated bidiagonal to new bidiagonal again and to use a compact representation of Householder reflectors, by Johannes J. Brust. A related preprint is [Fast and Accurate SVD-Type Updating in Streaming Data](https://arxiv.org/abs/2509.02840), by Johannes J. Brust and Michael A. Saunders.

[cyclic-banded-matrix](https://github.com/mostlyharmlessone/cyclic-banded-matrix): solves cyclic banded matrices, by mostlyharmlessone

[pfapack-sys-rs](https://github.com/Duumbo/pfapack-sys-rs): Rust bindings by Dimitri Bonanni-Surprenant to the Fortran library [pfapack](https://michaelwimmer.org/downloads.html), a library by Michael Wimmer for numerically computing the Pfaffian of a real or complex skew-symmetric matrix

[qrupdate-ng](https://github.com/mpimd-csc/qrupdate-ng): library for fast updating of QR, LU, and Cholesky decompositions, by Jaroslav Hajek, updated by M. Koehler and C. Himpe

[Sherman-Morrison](https://github.com/TREX-CoE/Sherman-Morrison): matrix-inversion algorithms based on the paper of P. Maponi, "The solution of linear systems by using the Sherman–Morrison formula", doi:10.1016/j.laa.2006.07.007, from TREX-CoE

[SpecialMatrices](https://github.com/loiseaujc/SpecialMatrices): simple package providing specialized routines for operations such as computing the determinant, inverse, singular value decomposition, and eigenvalues, for common structured matrix types, such as diagonal, bidiagonal, tridiagonal, symmetric tridiagonal, Poisson2D, by Jean-Christophe Loiseau


### Other

[chol-rev](https://github.com/imurray/chol-rev): reverse-mode routine written in FORTRAN 77, modeled after the fast LAPACK Cholesky routine DPOTRF, which uses blocked level-3 BLAS routines

[insitu_array](https://github.com/PaulStryck/insitu_array): in-place array transpose for Fortran, by Paul Stryck. Module uses a 1D array for storage and mimics differently shaped views to the same underlying data via pointer reassignment. 

[madrigal](https://github.com/octoflar/madrigal): matrix derivative tests for forward and reverse mode automatic differentiation, by R. Quast

[tri_indices](https://github.com/yymmt742/tri_indices): provides a mapping/inverse mapping from an index of an upper triangular matrix to an index of a one-dimensional array, by yymmt742
