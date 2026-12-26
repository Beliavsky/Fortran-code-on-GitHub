## Numerical Methods

* [General Numerical Libraries](#general-numerical-libraries) (19)
* [Classic Libraries and Book Codes](#classic-libraries-and-book-codes) (9)
* [Teaching Codes and Course Exercises](#teaching-codes-and-course-exercises) (8)
* [Numerical Differentiation and Finite Differences](#numerical-differentiation-and-finite-differences) (7)
* [Floating Point, Comparison, and Summation](#floating-point-comparison-and-summation) (9)
* [Number Theory, Primes, and Rational Numbers](#number-theory-primes-and-rational-numbers) (6)
* [Polynomials, Transforms, and Function Approximation](#polynomials-transforms-and-function-approximation) (9)
* [Vectors, Tensors, Fields, and Units](#vectors-tensors-fields-and-units) (4)
* [Interfaces to External Numerical Libraries](#interfaces-to-external-numerical-libraries) (5)
* [Other](#other) (2)

### General Numerical Libraries

[afnl](https://github.com/ramos/afnl): Fortran 90 numerical library with modules for numerical types, constants, error handling, integration, optimization, linear algebra, sorting and search, special functions, statistics, polynomials, root-finding, Fourier transforms, and dates and times, by Alberto Ramos

[DATAPLOT](https://github.com/usnistgov/dataplot): powerful and flexible program for performing scientific, engineering, statistical, mathematical, and graphical analysis, from usnistgov

[forlab](https://github.com/zoziha/forlab): module that provides a lot of functions for scientific computing mostly inspired by Matlab and Python's module NumPy, by zoziha

[fortnum](https://github.com/lazy-fortran/fortnum): library special functions, integration, quadrature, FFT, ODE solvers, root finding, interpolation, and random number generation, by Christopher Albert. 

[ForTran LIBrary for numerical analysis (FTLIB)](https://github.com/fradevita/FTLIB): some topics covered are numerical integration, root-finding, and fitting polynomials to surfaces, by fradevita

[fortran_toolkit](https://github.com/borjapetit/fortran_toolkit): modules for statistics, linear algebra, optimization and other topics, by Borja Petit

[fortranpack](https://github.com/jacobwilliams/fortranpack): numerical and scientific programming package that combines many FPM packages, covering interpolation, optimization, CSV file I/O, directed acyclic graphs, ODEs, machine constants, searching and sorting, JSON files, RNG, nonlinear equations, numerical differentiation, root-finding, plotting, numerical integration, and spline approximation, by Jacob Williams

[library](https://github.com/alexander-mead/library): code for array operations, numerical differentiation and integration, mathematical and physical constants, FFTs, interpolation, optimization, ODEs, finding roots, random number generation, sorting, statistics, strings, and other topics, by Alexander Mead

[Modern Fortran Utilities (ModForUtils)](https://github.com/rweed/ModForUtils): variety of tasks including computing binomial coefficients, factorials, routines for checking for NaN and Infinity floating point exceptions, root finders, random number utils and array sorters, and findloc, by Richard Weed. Future releases will expand on these utilities and add interpolation routines and other utilities.

[monolis_utils](https://github.com/nqomorita/monolis_utils): utilities for monolithic library of numerical simulation, by Naoki Morita. There are modules for I/O, data processing, algebraic computations, memory allocation and release, MPI, tabular data, bounding boxes, Kd-trees, and hashing.

[NAFPack](https://github.com/Minard-Jules/NAFPack): numerical analysis package, offering a comprehensive set of algorithms for diverse numerical computations, by Jules Minard. These computations include Fast Fourier Transform, linear system solving, and eigenvalue/eigenvector calculations.

[Numeric Modern Fortran (numfor)](https://github.com/numericfor/numfor): has submodules <b>Utils</b> with basic, non-specific, functionality used in many scientific programs, <b>Array_utils</b> with basic functionality to work with arrays, including generation of grids, search of elements and sorting, <b>Interpolate</b> with routines to perform interpolation, fitting of data, and some work on polynomials, and <b>Integrate</b> with routines to perform integration of real and complex functions, and of sampled data.

[NumericalHUB](https://github.com/jahrWork/NumericalHUB): set of modern Fortran numerical libraries covering: zeroes of Systems of Equations, Lagrange Interpolation, Finite Differences, Cauchy Problems, Boundary Value Problems, and Initial Boundary Value Problems, associated with book [How to learn Applied Mathematics through modern FORTRAN](https://www.amazon.com/Applied-Mathematics-through-modern-FORTRAN/dp/B0851LN6HT) 

[NumFort](https://github.com/AnthonyKalaitzis/NumFort): numerical library for FORTRAN that includes quadpack, lapack, PLplot and Matplotlib source code, by Anthony Kalaitzis and Curtis Abell. It enables the use of handy mathematical macros such as linspace.

[numfort](https://github.com/richardfoltyn/numfort): library implementing a subset of NumPy and SciPy, by Richard Foltyn. Has modules for creating grids, numerical integration, interpolation, optimization, finding roots, and regression.

[SciFort](https://github.com/Beliavsky/scifort): almost all algorithms of SciPy, by Beliavsky. It provides probability distributions, special functions, statistical methods, and numerical tools for integration, interpolation, optimization, linear algebra, and signals.

[SciFortran](https://github.com/QcmPlab/SciFortran): A library of fortran modules and routines for scientific calculations (*in a way* just like scipy for python), from QcmPlab

[SciJit](https://github.com/Shmuel-Gilbaum/SciJit): SciPy-equivalent numerical routines callable from inside numba @njit code, backed by the same Fortran packs SciPy wraps, by Shmuel Gilbaum. It includes FITPACK splines, MINPACK/L-BFGS-B/SLSQP/PRIMA optimization, and QUADPACK/ODEPACK integration. 

[ToolboxFortran](https://github.com/aledinola/ToolboxFortran): code to replicate basic Matlab functions, sort, interpolate, optimize, find roots, and perform other numerical tasks, by Alessandro Di Nola. Also code to read and write multidimensional arrays.


### Classic Libraries and Book Codes

[antia_numerical_methods](https://github.com/Beliavsky/antia_numerical_methods): codes from "Numerical methods for scientists and engineers, 3rd ed." (2012), by H. M. Antia

[Burkardt-Fortran-90-codes](https://github.com/Beliavsky/Burkardt-Fortran-90-codes): codes for cluster analysis, combinatorics, computational geometry, eigenvalues, FFTs, graph algorithms, interpolation and approximation, dense and sparse linear algebra, nonlinear equations and nonlinear least squares, uniform and non-uniform random number generation, quasirandom number generation, optimization, probability distributions, numerical integration, root-finding, sorting, special functions, wavelet transforms, and other topics, by John Burkardt. Codes from his older site are [here](https://github.com/Beliavsky/Burkardt-Fortran-90-codes-SC).

[Computer Methods for Mathematical Computations](https://github.com/Beliavsky/Computer-Methods-for-Mathematical-Computations): code from the [book](https://www.pdas.com/fmm.html) by Forsythe, Malcolm, and Moler, translated to Fortran 90 by Ralph Carmichael

[Library of Numerical Analysis - Moscow State University](https://github.com/VadimAnIsaev/Library-of-Numerical-Analysis-MSU): Translation of subroutines into modern Fortran (Fortran90 or higher) from Fortran 66. Original website: http://num-anal.srcc.msu.ru/lib_na/cat/cat0.htm

[Naval Surface Warfare Center (NSWC) Library of Mathematics Subroutines](https://github.com/Beliavsky/nswc): modernization of NSWC, by Beliavsky. Subroutines are available in the following areas: elementary operations, geometry, special functions, polynomials, vectors, matrices, large dense systems of linear equations, banded matrices, sparse matrices, eigenvalues and eigenvectors, L1 solution of linear equations, least-squares solution of linear equations, optimization, transforms, approximation of functions, curve fitting, surface fitting, manifold fitting, numerical integration, integral equations, ordinary differential equations, partial differential equations, and random number generation.

[Naval Surface Warfare Center (NSWC) Mathematical Library](https://github.com/jacobwilliams/nswc): collection of Fortran 77 routines specializing in numerical mathematics.  Subroutines are available in the following areas: elementary operations, geometry, special functions, polynomials, vectors, matrices, large dense systems of linear equations, banded matrices, sparse matrices, eigenvalues and eigenvectors, L1 solution of linear equations, least-squares solution of linear equations, optimization, transforms, approximation of functions, curve fitting, surface fitting, manifold fitting, numerical integration, integral equations, ordinary differential equations, partial differential equations, and random number generation.

[NCAR-Classic-Libraries-for-Geophysics](https://github.com/NCAR/NCAR-Classic-Libraries-for-Geophysics): **FFTPACK**: A library of fast Fourier transforms; **FISHPACK**: subprograms for solving separable elliptic partial differential equations (PDEs); **FISHPACK 90**: FISHPACK subprograms with a Fortran 90 interface; **MUDPACK**: Multigrid subprograms for solving separable and non-separable elliptic PDEs; and **SPHEREPACK**: A library for modeling geophysical processes

[SLATEC](https://github.com/MehdiChinoune/SLATEC): comprehensive software library containing over 1400 general purpose mathematical and statistical routines, translated to modern Fortran by Mehdi Chinoune

[SLATEC](https://github.com/Zaneham/SLATEC): modernization of the SLATEC Common Mathematical Library, by Zane Hambly


### Teaching Codes and Course Exercises

[fortran-numerical-methods](https://github.com/c4rlosr4ul/fortran-numerical-methods): implements methods for solving ordinary differential equations, numerical interpolation, finding roots of equations, and other topics, by Carlos Raúl

[Numerical methods in Fortran](https://github.com/planelles20/numerical-methods-fortran): solving linear, nonlinear equations, integral, ordinary differential equations, ... using numerical methods in Fortran, by Carlos Planelles Alemany 

[Numerical methods in Fortran](https://github.com/mrtkp9993/Numerical-Methods-in-Fortran): numerical analysis and statistics algorithms, by Murat Koptur

[numerical-analysis](https://github.com/JeffIrwin/numerical-analysis): exercises from the textbook [Introduction to numerical analysis](https://link.springer.com/book/10.1007/978-0-387-21738-3) by J. Stoer and R. Bulirsch, by Jeff Irwin

[Numerical-Methods](https://github.com/Manan-Rawat/Numerical-Methods): codes for course in numerical methods, including linear equations, finding roots, eigenvalue problems, interpolation and approximation, numerical integration and differentiation, random numbers, and Monte Carlo, by Manan Rawat and H. M. Antia. Codes from Antia's book are [here](https://www.tifr.res.in/~antia/nmse3.html) and archived [here](https://github.com/Beliavsky/antia_numerical_methods).

[Numerical_Methods](https://github.com/Dario-Maglio/Numerical_Methods): numerical methods with specific applications to classical, statistical and quantum physics, including root-finding, minimization and integration, diagonalizing NxN matrices, methods for ordinary, stochastic and partial differential equations, Monte Carlo simulations and pseudo-random number generators, and path integral and quantum systems simulations, by Dario Maglio

[Numerical_Methods](https://github.com/brito-leonardo/Numerical_Methods): useful numerical methods applied to simple problems, which are a starting point to solving physical problems, implemented in Fortran 90 and Python 3, by brito-leonardo

[NumLib](https://github.com/ebrooker/NumLib): Numerical Library: Demonstration of various numerical methods/recipes, by ebrooker


### Numerical Differentiation and Finite Differences

[fctables](https://github.com/mfontanaar/fctables): computes FC-Gram tables, by Mauro Fontana and sabian2008, using the MPFUN2020 library for arbitrary precision floating point arithmetic. The algorithm is described in the paper [Fourier continuation method for incompressible fluids with boundaries](https://www.sciencedirect.com/science/article/abs/pii/S0010465520302265?via%3Dihub)

[findiff](https://github.com/PunchesMalone/findiff): finite differencing code for derivative approximation, by PunchesMalone

[finite_difference](https://github.com/jlr581/finite_difference): package to calculate the finite difference weighting coefficients for arbitrary sets of points, by Jason Roberts. The method uses a self-contained arbitrary precision library and Taylor series acceleration via hyper-dual numbers.

[ForDiff](https://github.com/gha3mi/fordiff): numerical differentiation using the complex step method or finite differences, by Seyed Ali Ghasemi

[HDMod](https://github.com/atmmod/HDMod): hyperdual number based calculations, from atmmod

[NumDiff](https://github.com/jacobwilliams/NumDiff): modern Fortran numerical differentiation library, by Jacob Williams

[Numerical_differentiation](https://github.com/theysy/Numerical_differentiation): numerical differentiation performed using the finite difference method, complex step method, or hyper-Dual numbers, by Seongyong Yoon


### Floating Point, Comparison, and Summation

[compare](https://github.com/tcanich/compare): module to aid in comparison of real or complex numbers, by Tom Canich and Magnus Hagdorn. The module specifies a tolerance when making the comparisons to determine equality or inequality.

[faiNumber-Fortran](https://github.com/kevinhng86/faiNumber-Fortran): fast, flexible, and secure numerical library for Fortran with fast number parsing as one of its features

[fast_math](https://github.com/jalvesz/fast_math): collection of functions for fast number crunching, including a fast and precise sum and dot_product for 1D arrays, a reciprocal square root, the logarithm, and trigonometric functions, by jalvesz

[fastmath](https://github.com/perazz/fastmath): library for fast, approximate math functions: exp, log, 1/sqrt, by Federico Perini. These functions provide fast, approximate evaluations of the exponential, logarithm and normalization functions in 64-bit precision.

[fortran-approx](https://github.com/suzuyuyuyu/fortran-approx): enables approximate comparisons, defining custom operators such as .aeq., .ane., .alt., .ale., .agt., and .age. that perform comparisons that take the specified tolerance into account, by Yuta Suzuki

[ieee_class_fortran](https://github.com/DSCF-1224/ieee_class_fortran): additional functions for [ieee_class_type](https://www.ibm.com/docs/en/xl-fortran-linux/16.1.1?topic=constants-ieee-class-type), by DSCF-1224

[Numeric Library for Modern Fortran (fortran-numeric)](https://github.com/degawa/fortran-numeric): deals with integers (handling integer constants, digits, convert to string with format), reals (handling real constants, convert to string with format), and NaN (handling quiet NaN and positive/negative inf as constants, check whether an array of floating-point numbers has at least one quiet nan, positive/negative inf value), by Tomohiro Degawa

[Numerical_utilities](https://github.com/osada-yum/Numerical_utilities): Kahan algorithms for the sum, variance, and covariance, using MPI, by osada-yum

[Precision, Compression, and Stochasticity (PCS)](https://github.com/MartinKarp/pcs): library to enable experimentation with different floating point formats, compression, and introducing randomness/stochasticity in codes based on C++ and Fortran, by Martin Karp and Timofey Mukha. An associated paper is [CPFloat: A C Library for Simulating Low-precision Arithmetic](https://dl.acm.org/doi/10.1145/3585515), by Massimiliano Fasi and Mantas Mikaitis,  
ACM Trans. Math. Softw. (2023).


### Number Theory, Primes, and Rational Numbers

[fortran-primes](https://github.com/perazz/fortran-primes): library to return the nth prime number, the prime numbers in a range, test if a number is prime, return the nth prime number greater than a specified number, and factor a number into primes, by Federico Perini, based in part on codes by Michal Forisek, David Deley and Primes.jl

[fortran_rationals](https://github.com/willklausler/fortran_rationals): implements rationals number as a numeric type, useful for lossless computations, by Will Klausler. Arithmetic procedures are all pure and elemental.

[knuth-eve-algorithm](https://github.com/ammrat13/knuth-eve-algorithm): implements the preprocessing ("encoder") portion of the Knuth-Eve algorithm, by Ammar Ratnani. The algorithm aims to minimize the number of operations required to evaluate a some fixed polynomial at an arbitrary real number. 

[OEIS-Search-GCD-reduced](https://github.com/HugoPfoertner/OEIS-Search-GCD-reduced): extended search in the On-Line Encyclopedia of Integer Sequences (OEIS) with GCD reduction and data variants, by Hugo Pfoertner

[rational_number](https://github.com/art-rasa/rational_number): procedures for rational numbers, such as arithmetic operations, conversion to and from real variables, and conversion to a string, by art-rasa

[Warton Legacy](https://github.com/daoudclarke/wartonlegacy): RSA code scrambling and unscrambling, code generating via robust prime construction, code breaking and secret sharing, by Robert Warton. Routines in number theory and algebraic numbers exist both within programs and separately.


### Polynomials, Transforms, and Function Approximation

[arithmetic_geometric_mean_fortran](https://github.com/DSCF-1224/arithmetic_geometric_mean_fortran): library for computing the arithmetic-geometric mean (AGM) of two non-negative floating-point numbers, by DSCF-1224. There are two interfaces:
fast lightweight functions that return only the final AGM value, and type-bound methods with iteration history storage for convergence analysis.

[chebpak](https://github.com/saridut/chebpak): routines for Chebyshev polynomials, derivative matrices, and interpolation, by Sarit Dutta

[ectrans](https://github.com/ecmwf-ifs/ectrans): global spherical harmonics transforms library, extracted from the [IFS](https://www.ecmwf.int/en/forecasts/documentation-and-support/changes-ecmwf-model), by Sam Hatfield et al. It contains both CPU and GPU (Nvidia) code-paths.

[exponential_sum_approximations](https://github.com/Alexey-Kuznetsov-math/exponential_sum_approximations): code associated with paper [Approximating functions on R+ by exponential sums](https://www.sciencedirect.com/science/article/abs/pii/S0377042726003985), by Alexey Kuznetsov and Armin Mohammadioroojeh, Journal of Computational and Applied Mathematics (2026)

[Fast Bessel Transform](https://github.com/UCLA-TMD/Ogata): performing fast Bessel transforms of Transverse Momentum Distributions using Ogata quadrature, by John Terry et al.

[fastconv](https://github.com/gronki/fastconv): simple library for 1D and 2D convolutions, by Dominik Gronkiewicz

[lookup_table_fortran](https://github.com/jannisteunissen/lookup_table_fortran): module for linear lookup tables, by jannisteunissen. Supports multiple columns and various ways to read values from the table 

[Pade_approximants](https://github.com/JohanSchott/Pade_approximants): perform analytical continuation using Pade approximants, in Python and Fortran, by Johan Schott. Also [NNLS_NNT_MEM](https://github.com/JohanSchott/NNLS_NNT_MEM), which does analytical continuations using non-negative least squares, non-negative Tikhonov, or the maximum entropy method

[polylogarithm](https://github.com/Expander/polylogarithm): C, C++ and Fortran implementations of various polylogarithms, including the real and complex dilogarithm, trilogarithm, and standard Clausen functions, by Alexander Voigt. The implementations have been fully tested against the literature and many other implementations and are highly optimized for fast numerical evaluation.


### Vectors, Tensors, Fields, and Units

[Field Abstract Calculus Type Usable and Aesthetic Library (FACTUAL)](https://github.com/cmacmackin/factual): provides abstract types to represent mathematical fields in Fortran, by Chris MacMackin. These are both scalar and vector fields. It also contains (at present) one concrete implementation of these types, using a pseudo-spectral approach and tracking field values at Chebyshev collocation points.

[FURY](https://github.com/szaghi/FURY): Fortran Units (environment) for Reliable phYsical math, by Stefano Zaghi

[Tensor Toolbox for Modern Fortran (ttb)](https://github.com/adtzlr/ttb)

[VecFor](https://github.com/szaghi/VecFor): Object-Oriented designed API for handling vectors in a (3D) three dimensional frame of reference, by szaghi and pdebuyl. It exposes (among others) the object Vector that posses a far complete set of overloaded operators for performing vectorial calculus algebra.


### Interfaces to External Numerical Libraries

[fgsl](https://github.com/reinh-bader/fgsl): Fortran interface to the GNU Scientific Library, by reinh-bader

[forSISL](https://github.com/rweed/forSISL): Modern Fortran interfaces to the [SINTEF Spline Library (SISL)](https://github.com/SINTEF-Geometry/SISL), by Richard Weed

[ForTrilinos](https://github.com/trilinos/ForTrilinos): provides Fortran interfaces for the following capabilities of the C++ [Trilinos](https://trilinos.github.io/) library: Parameter lists and XML parsers (through Teuchos); Distributed linear algebra object including sparse graphs, sparse matrices, and dense vectors (through Tpetra); Linear solvers and preconditioners (through Stratimikos, Ifpack2, Belos, MueLu); and Eigen solvers (through Anasazi).

[NVIDIA Performance Libraries Samples (NVPLSamples)](https://github.com/NVIDIA/NVPLSamples): collection of high performance mathematical libraries optimized for the NVIDIA Grace Armv9.0-A Neoverse-V2 architecture. These CPU-only libraries have no dependencies on CUDA or CTK, and are drop in replacements for standard C and Fortran mathematical APIs allowing HPC applications to achieve maximum performance on the Grace platform.

[rgsafemath](https://github.com/OmniPotentRPC/rgsafemath): interface to a Rust numerical library providing compensated and reproducible summation and dot products, error-bounded matrix multiplication using the Ozaki scheme, and accurate elementary and special functions, by Rohit Goswami


### Other

[libslam](https://github.com/Space-Systems/libslam): algorithms used for space applications, such as [NEPTUNE](https://github.com/Space-Systems/neptune), by Christopher Kebschull et al. `src/math` has code for interpolation, linear algebra, mathematics, random number generation, sorting, and statistics.

[rpn-calc-fortran](https://github.com/scivision/rpn-calc-fortran): Fortran 2018 Reverse Polish Notation (RPN) calculator from scivision. Over 100 functions not in standard Fortran
