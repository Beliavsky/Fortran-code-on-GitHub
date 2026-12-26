## Optimization

* [Unconstrained and Bound-Constrained Optimization](#unconstrained-and-bound-constrained-optimization) (13)
* [Constrained Nonlinear Programming](#constrained-nonlinear-programming) (11)
* [Derivative-Free Optimization](#derivative-free-optimization) (11)
* [Evolutionary, Swarm, and Annealing Methods](#evolutionary-swarm-and-annealing-methods) (14)
* [Global and Multiobjective Optimization](#global-and-multiobjective-optimization) (7)
* [Linear and Quadratic Programming](#linear-and-quadratic-programming) (11)
* [Nonlinear Least Squares](#nonlinear-least-squares) (8)
* [Combinatorial and Network Optimization](#combinatorial-and-network-optimization) (3)
* [Nonsmooth Optimization](#nonsmooth-optimization) (3)
* [Frameworks, Wrappers, and Test Problems](#frameworks-wrappers-and-test-problems) (7)
* [Other](#other) (1)

### Unconstrained and Bound-Constrained Optimization

[fOptimize](https://github.com/volpatto/fOptimize): 1-D optimization methods of Bisection, Golden Ratio, Newton, and Secant, and N-D methods of Gradient (Cauchy), Newton, Self-scaling Davidon--Fletcher--Powell (DFP), Self-scaling Broyden--Fletcher--Goldfarb--Shanno (BFGS), Self-scaling Broyden family (DFP+BFGS), Box Method (Direct coordinate search), and Hooke & Jeeves, by Diego Volpatto

[fortopt](https://github.com/lazy-fortran/fortopt): differentiable optimization algorithms, by Christopher Albert. Adam, AdamW, Adagrad, dense BFGS, bound-constrained L-BFGS-B, Levenberg-Marquardt, Gauss-Newton, a trust-region Newton–Krylov method and Newton-MR are implemented. 

[Generalized PROgram for OPTimization (GPROPT)](https://github.com/iarlopes/GPROPT): generic tool to minimize a user-defined objective function, by Igor A. R. Lopes. Several classical methods are implemented along with a genetic algorithm.

[L-BFGS-B](https://github.com/jonathanschilling/L-BFGS-B): limited-memory quasi-Newton code for bound-constrained optimization, i.e., for problems where the only constraints are of the form l <= x <= u. It is intended for problems in which information on the Hessian matrix is difficult to obtain, or for large dense problems.

[L-BFGS-B](https://github.com/scivision/L-BFGS-B): code for L-BFGS-B, modernized by scivision

[L-BFGS-B_wrapper_f90](https://github.com/snljty/L-BFGS-B_wrapper_f90): Fortran 90 wrapper of L-BFGS-B local minimization routine, by Mingda Zhang

[lbfgs](https://github.com/jmbr/lbfgs): L-BFGS Software for Large-scale Unconstrained Optimization by Jorge Nocedal

[lbfgsb](https://github.com/jacobwilliams/lbfgsb): limited memory code for solving bound constrained optimization problems, by Jorge Nocedal and Jose Luis Morales 

[Minimization](https://github.com/BramvandePut/Minimization): numerical minimization of n-dimensional mathematical functions, by BramvandePut

[minimize](https://github.com/ryokbys/minimize): minimization routines such as steepest descent, conjugate gradient, and quasi-Newton methods with line search method such as quadratic interpolation and golden section, by ryokbys

[minuit](https://github.com/ramos/minuit): Fortran 77 library for function minimization and error Analysis by F. James

[ucminf](https://github.com/hdakpo/ucminf): R package by Hervé Dakpo with Fortran code originally by Robert Schnabel et al. for general-purpose unconstrained non-linear optimization. The algorithm is of quasi-Newton type with BFGS updating of the inverse Hessian and soft line search with a trust region type monitoring of the input to the line search algorithm. A Fortran 90 version of uncmin by John Burkardt is [here](https://people.math.sc.edu/Burkardt/f_src/nms/nms.html).

[vc-sqnm](https://github.com/moritzgubler/vc-sqnm): implements the vc-sqnm and stabilized quasi Newton method (SQNM) optimization algorithms in C++, Fortran and Python. The SQNM is a fast and reliable optimization method that is well adapted to find local minima on the potential energy surface. Associated preprint: [Efficient variable cell shape geometry optimization](https://arxiv.org/abs/2206.07339), by Moritz Gubler, Marco Krummenacher, Hannes Huber, and Stefan Goedecker.


### Constrained Nonlinear Programming

[conmax](https://github.com/jacobwilliams/conmax): general nonlinearly constrained function minimization, by Edwin H. Kaufman, Jr. et al., updated by Jacob Williams

[conmin](https://github.com/jacobwilliams/conmin): subroutine for the solution of linear or nonlinear constrained optimization problems, by G. N. Vanderplaats, updated by Jacob Williams

[FilterSD](https://github.com/jacobwilliams/FilterSD): Fortran 77 subroutines for solving nonlinear programming problems and linearly constrained problems in continuous optimization

[FortranFilterSLP](https://github.com/ERGO-Code/FortranFilterSLP): for a particular class of non-convex nonlinear programming problems, this implementation of FilterSLP by jajhall uses sequential linear programming to find a (local) optimal solution.

[lcmin](https://github.com/johngardenghi/lcmin): code by John L. Gardenghi associated with the paper [On the solution of linearly constrained optimization problems by means of barrier algorithms](https://link.springer.com/article/10.1007/s11750-020-00559-w), The Operations Research journal (2021). Also [ar4](https://github.com/johngardenghi/ar4) associated with the paper [On the use of third-order models with fourth-order regularization for unconstrained optimization](https://link.springer.com/article/10.1007/s11590-019-01395-z), Optimization Letters (2020), [mgh](https://github.com/johngardenghi/mgh), updated (from [Moré et al.](https://dl.acm.org/doi/pdf/10.1145/355934.355936)) Fortran routines for testing unconstrained optimization software with derivatives up to third-order, and [bglcovering](https://github.com/johngardenghi/bglcovering) associated with the paper "Asymptotic bounds on the optimal radius when covering a set with minimum radius identical balls", Mathematics of Operations Research (2024).

[Method of Moving Asymptotes (MMA-in-Fortran)](https://github.com/jeffreyguevaracorzo/MMA-in-Fortran): subroutines by Jeffrey Guevara-Corzo that are adaptations/translations of Matlab code associated with the paper [A class of globally convergent optimization methods based on conservative convex separable approximations](https://epubs.siam.org/doi/abs/10.1137/S1052623499362822?download=true&journalCode=sjope8), by Krister Svanberg, SIAM Journal of Optimization (2002)

[optgra](https://github.com/jacobwilliams/optgra): optimization algorithm specifically designed for near-linear constrained problems, which commonly occur in trajectory optimization, developed and implemented by Johannes Schoenmaekers, and modernized by Jacob Williams

[psqp](https://github.com/jacobwilliams/psqp): sequential quadratic programming algorithm, with simple bounds on variables and general nonlinear constraints, by Ladislav Luksan, modernized by Jacob Williams. Other optimization codes are at Luksan's [site](https://www.cs.cas.cz/~luksan/subroutines.html).

[pyoptgra](https://github.com/esa/pyoptgra): Python package wrapping OPTGRA, an optimization algorithm in Fortran by Johannes Schoenmaekers designed for near-linear constrained problems, which commonly occur in trajectory optimization

[slsqp](https://github.com/jacobwilliams/slsqp): Modern Fortran edition of the [SLSQP](https://citeseerx.ist.psu.edu/viewdoc/download?doi=10.1.1.512.2567&rep=rep1&type=pdf) optimizer, by Jacob Williams

[sqpopt](https://github.com/jacobwilliams/sqpopt): modular sequential quadratic programming solver for large, sparse nonlinear optimization problems, by Jacob Williams


### Derivative-Free Optimization

[DFL](https://github.com/DerivativeFreeLibrary/DFL): Derivative-Free Linesearch algorithm for mixed-integer black-box problems by Giampaolo Liuzzi et al. Also [DDFSA](https://github.com/DerivativeFreeLibrary/DDFSA), a derivative-free simulated annealing global optimizer for bound constrained global optimization problems, [ACRS](https://github.com/DerivativeFreeLibrary/ACRS), A Controlled Random Search algorithm for bound constrained global optimization, [DIRDFN](https://github.com/DerivativeFreeLibrary/DIRDFN), derivative-free optimizer for constrained global nonlinear programming, [DIRMIN](https://github.com/DerivativeFreeLibrary/DIRMIN), A [DIRECT-based approach](https://link.springer.com/article/10.1007/s10898-020-00952-6) exploiting local minimizations for the solution of large-scale global optimization problems, [MODIR](https://github.com/DerivativeFreeLibrary/MODIR), derivative-free optimizer for inequality constrained multiobjective global optimization problems, [SDMINMAX](https://github.com/DerivativeFreeLibrary/SDMINMAX), Derivative-Free Algorithm for Linearly Constrained Finite Minimax Problems, [TESTGO](https://github.com/DerivativeFreeLibrary/TESTGO) which has bound constrained problems for global optimization, and [TESTMO](https://github.com/DerivativeFreeLibrary/TESTMO) which has multi-objective test problems

[dfo](https://github.com/jacobwilliams/dfo): package for solving general nonlinear optimization problems that have the following characteristics: they are relatively small scale (less than 100 variables) and their objective function is relatively expensive to compute and derivatives of such functions are not available, from COIN-OR

[fmin](https://github.com/jacobwilliams/fmin): derivative-free 1D function minimizer in modern Fortran, by Jacob Williams

[MJDP_software](https://github.com/ralna/MJDP_software): Fortran 77 optimization codes by M. J. D. Powell -- bobyqa, cobyla, lincoa, newuoa, tolmin, and uobyqa. The modernized reference implementation is [PRIMA](https://github.com/libprima/prima).

[nonlinear-optimization-algorithms-multilang](https://github.com/rgolubtsov/nonlinear-optimization-algorithms-multilang): unconstrained minimization algorithms (Hooke-Jeeves and Nelder Mead) in Fortran and other languages, by Radislav Golubtsov

[PDFO](https://github.com/pdfo/pdfo): Powell's Derivative-Free Optimization solvers is a cross-platform package by Zhang Zaikun and Tom M. Ragonneau,
providing interfaces for using the late M. J. D. Powell's derivative-free optimization solvers, including UOBYQA, NEWUOA, BOBYQA, LINCOA, and COBYLA.

[PowellOpt](https://github.com/jacobwilliams/PowellOpt): collection of derivative-free optimization algorithms by M.J.D. Powell. 

[PRIMA](https://github.com/libprima/prima): Reference Implementation for Powell's methods with Modernization and Amelioration, by Zhang Zaikun. PRIMA provides a modern-Fortran implementation of Powell's derivative-free optimization methods, namely COBYLA, UOBYQA, NEWUOA, BOBYQA, and LINCOA.

[subplex](https://github.com/kingaa/subplex): solves unconstrained optimization problems using a simplex method on subspaces. The method is well suited for optimizing objective functions that are noisy or are discontinuous at the solution.

[Trust Region Derivative-Free algorithm (TRDF)](https://github.com/fsobral/trdf): by F. N. C. Sobral. Reference: P. D. Conejo, E. Karas, and L. G. Pedroso, [A trust-region derivative-free algorithm for constrained optimization](https://www.tandfonline.com/doi/abs/10.1080/10556788.2015.1026968), Optim. Methods Softw., vol. 30, no. 6, pp. 1126–1145, Nov. 2015. Also [vkpss](https://github.com/fsobral/vkpss): algorithm based on sampling approaches for building models in derivative-free trust-region optimization problems, [skinny](https://github.com/fsobral/skinny): derivative-free direct search algorithm for constrained problems, [fird](https://github.com/fsobral/fird): solves general derivative-free constrained optimization problems in which the derivatives of the objective function are not available

[zuprima](https://github.com/pedrobtz/zuprima): R package calling Fortran to minimize a function of several variables from its values alone, with Powell’s five derivative-free solvers as [PRIMA](https://github.com/libprima/prima) implements them, by Pedro Baltazar


### Evolutionary, Swarm, and Annealing Methods

[Differential Evolution Parallel Program (DEPP)](https://github.com/gbertoldo/DEPP): designed to solve non-linear optimization problems of real-valued functions (objective functions) constrained to boxed domains, by gbertoldo. Additionally, this software is gradient-free, it is not code-invasive, i.e., objective function is treated as a "black-box", it is tolerant to failures, to poor precision calculated or noisy objective functions, it uses parallelization, that is particularly useful for handling computationally expensive objective functions, and it allows a Response Surface Methodology-Differential Evolution hybridization for convergence acceleration.

[differential-evolution_f95](https://github.com/ian-mmm/differential-evolution_f95): basic differential evolution optimization algorithm, by Ian Morrall

[Diver](https://github.com/diveropt/Diver): fast parameter sampler and optimiser based on differential evolution, by Pat Scott et al.

[evortran](https://gitlab.com/thomas.biekoetter/evortran): library designed to implement genetic algorithms for optimization problems, by Thomas Biekötter. With evortran, users can quickly apply genetic algorithms to a wide
range of problems, from parameter optimization to complex search tasks, parameter scans or parameter reconstruction from nosiy data, all within a high-performance environment.

[Fortran Differential Evolution (FDE)](https://github.com/jklebes/fDE): differential evolution and other parallel samplers, by Jason Klebes, using the algorithm from the paper [Differential Evolution Markov Chain with snooker updater and fewer chains](https://link.springer.com/article/10.1007/s11222-008-9104-9), by Cajo J. F. ter Braak and Jasper A. Vrugt, Statistics and Computing (2008)

[Genetic Algorithm Library (ga_lib)](https://github.com/dacarnazzola/ga_lib): genetic algorithm solver, by dacarnazzola

[libga](https://github.com/ramos/libga): genetic algorithm optimisation library by Alberto Ramos

[Open source Fortran Simulated Annealing Module (OpenFSAM)](https://github.com/nfherrin/OpenFSAM): module that can be generally assigned to solve a simulated annealing optimization problem, by Nicholas Herring. A user can easily add this module to any existing modern Fortran program since the module is self contained and sufficiently abstracted.

[OptimusPrime](https://github.com/RWatson54/OptimusPrime): population-based optimisation schema, with modules for Evolutionary Strategy optimisation, genetic algorithm optimisation, and simulated annealing, by Rob Watson

[Particle Swarm Optimization (PSO) code in Fortran 95](https://github.com/zaman13/Particle-Swarm-Optimization-Fortran-95): general code that can be used with any fitness function, by Mohammad Asif Zaman

[pikaia](https://github.com/jacobwilliams/pikaia): Modern Fortran Edition of the Pikaia Genetic Algorithm by Jacob Williams

[pso](https://github.com/Konrad1991/pso): particle swarm optimization in Fortran, by Konrad1991

[simulated-annealing](https://github.com/jacobwilliams/simulated-annealing): Simulated Annealing with Modern Fortran by Jacob Williams

[StochOptim](https://github.com/keurfonluu/StochOptim): object-oriented routines to sample a parameter model space and optimize objective functions:
Metropolis-Hastings algorithm, Differential Evolution, Particle Swarm Optimization, Competitive Particle Swarm Optimization, and Covariance Matrix Adaptation - Evolution Strategy, by Keurfon Luu. Also [EvoSeis](https://github.com/keurfonluu/EvoSeis), a software package for earthquake seismology using evolutionary algorithms as optimization methods.


### Global and Multiobjective Optimization

[Fortran-Grid-Search](https://github.com/JonBMay/Fortran-Grid-Search): simple serial grid search algorithm, by simple serial grid search algorithm

[hyperBOB](https://github.com/maxEntropyProd/hyperBOB): Optimization using MPI parallel Latin hypercube sampling and BOBYQA, by maxEntropyProd

[qnstop](https://github.com/vtopt/qnstop): suite of serial and parallel Fortran 95/2003 codes for deterministic global optimization and stochastic optimization by Layne Watson.

[scipydirect](https://github.com/andim/scipydirect): Python wrapper to the DIRECT global optimization algorithm with scipy.optimize compatible call syntax, by andim et al.

[TikTak](https://github.com/serdarozkan/TikTak): multistart global optimization algorithm, described in the [paper](https://fguvenendotcom.files.wordpress.com/2019/09/agk2019-september-nber-submit.pdf) "Benchmarking Global Optimizers", by Antoine Arnoud, Fatih Guvenen, and Tatjana Kleineberg (2019)

[VTDIRECT95](https://github.com/vtopt/vtdirect95): implementation of D. R. Jones' deterministic global optimization algorithm called DIRECT, which is widely used in multidisciplinary engineering design, biological science, and physical science applications, by Layne T. Watson and Masha Sosonkina. The package includes both a serial code and a data-distributed massively parallel code for different problem scales and optimization (exploration vs. exploitation) goals.

[VTMOP: Solver for Blackbox Multiobjective Optimization Problems](https://github.com/vtopt/VTMOP): package containing a robust, portable solver and a flexible framework for solving MOPs, by Tyler Chang and Layne Watson. Designed for for efficiency and scalability to an arbitrary number of objectives, VTMOP attempts to generate uniformly spaced points on a (possibly nonconvex) Pareto front with minimal cost function evaluations.


### Linear and Quadratic Programming

[daqp-fortran](https://github.com/jacobwilliams/daqp-fortran): port of [DAQP](https://github.com/darnstrom/daqp), the dual active-set solver for dense convex quadratic programs by Daniel Arnström, with an object-oriented interface, by Jacob Williams. It is suitable for small and medium dense QPs (up to a few hundred variables) where the Hessian is factored once per QP, and the working set's factorization is updated, not recomputed, at each iteration and for sequences of similar QPs (model predictive control, SQP) where new data can be given without refactoring, and each solve starts from the previous working set.

[DualSimplex](https://github.com/thchang/DualSimplex) Fortran 90 module for solving linear programs of the form max c^T x s.t. A x <= b where, c is a cost vector and A x <= b is a system of linear inequality constraints, by Tyler Chang

[EMSOL](https://github.com/ERGO-Code/EMSOL): primal simplex linear programming solver

[fast_critical_line_algorithm](https://github.com/afniedermayer/fast_critical_line_algorithm): fast implementation of Markowitz's Critical Line Algorithm with bindings in Matlab and Python, by Andras Niedermayer

[Jlp22](https://github.com/juhalappi/Jlp22): software for mathematical and statistical computations, with special reference to linear programming in forestry, by Juha Lappi

[LightConvex](https://github.com/loiseaujc/LightConvex): convex programming solvers that provide an easy-to-use API for solving both dense and sparse convex programs, by Jean-Christophe Loiseau

[limSolve](https://cran.r-project.org/web/packages/limSolve/index.html): R package with Fortran code for finding the minima of linear or quadratic functions subject to linear equality and inequality constraints, by Karline Soetaert et al.

[linprog](https://github.com/loiseaujc/linprog): simplex solver for linear programming, by Jean-Christophe Loiseau

[osqp-fortran](https://github.com/osqp/osqp-fortran): Fortran wrapper for OSQP: the Operator Splitting QP Solver

[Quadprog](https://github.com/loiseaujc/Quadprog): code for convex quadratic programs by Jean-Christophe Loiseau, updating code by Berwin Turlach

[quadprog](https://github.com/pedro-ricardo/quadprog): quadratic programming routine based on R Package sources, by Pedro Ricardo C. Souza. Changed to have a Matlab like interface and usage examples in C and Fortran.


### Nonlinear Least Squares

[gadfit](https://github.com/raullaasner/gadfit): global nonlinear curve fitting, based on a modified Levenberg-Marquardt algorithm, by Raul Laasner. Global fitting refers to fitting many datasets simultaneously with some parameters shared among the datasets. The fitting procedure is very fast and accurate thanks to the use of automatic differentiation.

[libdogleg-f](https://github.com/ivan-pi/libdogleg-f): Fortran bindings to libdogleg - a large-scale nonlinear least-squares optimization library, by Ivan Pribec. Currently only the dense optimizer calls are supported.

[Minpack](https://github.com/certik/minpack): library for solving nonlinear equations and nonlinear least squares problems, with CMake makefiles and examples by certik et al.

[Minpack](https://github.com/jacobwilliams/minpack): modernization of the original Fortran 77 code, by Jacob Williams

[nonlin](https://github.com/jchristopherson/nonlin): solves systems of nonlinear equations, by jchristopherson

[PyDQED](https://github.com/ReactionMechanismGenerator/PyDQED): Python wrapper for the DQED Fortran code that solves bounded and constrained least squares and nonlinear equations, by Richard Hanson and Fred Krogh, updated to Fortran 90 by John Burkardt

[RALFit](https://github.com/ralna/RALFit): non-linear least squares solver that is primarily developed by the Numerical Analysis group at STFC Rutherford Appleton Laboratory. 

[Robust-Gauss-Newton-Algorithm](https://github.com/eachonly/Robust-Gauss-Newton-Algorithm): RGN algorithm introduces three heuristics to enhance its performance on nonlinear least squares problems: (i) the large sampling scale scheme to capture large-scale features of the objective function, (ii) the best-sampling point scheme to take advantage of free information, and (iii) the null-space jump scheme to escape near-flat regions. An associated paper is [A robust Gauss-Newton algorithm for the optimization of hydrological models: From standard Gauss-Newton to robust Gauss-Newton](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2017WR022488), by Youwei Qin et al., <i>Water Resources Research</i> (2018).


### Combinatorial and Network Optimization

[mknapsack](https://github.com/jmyrberg/mknapsack): algorithms for solving knapsack problems with Python, calling Fortran code from the book [Knapsack problems: algorithms and computer implementations](https://dl.acm.org/doi/book/10.5555/98124) (1990), by Silvano Martello and Paolo Toth

[QAP](https://github.com/mhahsler/qap): R package with Fortran code implementing heuristics for the Quadratic Assignment Problem, by Michael Hahsler

[rrelaxiv](https://github.com/josherrickson/rrelaxiv): R interface for [RELAX-IV](https://www.mit.edu/~dimitrib/RELAX4_doc.pdf) minimum cost flow solver in FORTRAN by Dimitri P. Bertsekas and Paul Tseng


### Nonsmooth Optimization

[Clustering via Nonsmooth Optimization](https://github.com/SnTa2019/Clustering-via-Nonsmooth-Optimization):  codes of optimization based clustering algorithms described in the book [Partitional Clustering via Nonsmooth Optimization](http://napsu.karmitsa.fi/) by Adil M. Bagirov, Napsu Karmitsa and Sona Taheri, Springer, 2020.

[L-BFGS-B-NS](https://github.com/wilmerhenao/L-BFGS-B-NS): code for thesis by Wilmer Henao, [An L-BFGS-B-NS optimizer for non-smooth functions](https://cs.nyu.edu/~overton/mstheses/henao/msthesis.pdf)

[LMBM](https://github.com/wilmerhenao/LMBM): Limited Memory Bundle Method for general, possible nonconvex, nonsmooth (nondifferentiable) large-scale minimization, by Napsu Karmitsa. Her [site](http://napsu.karmitsa.fi/) has other codes for nonsmooth optimization, clustering, regression, and imputation


### Frameworks, Wrappers, and Test Problems

[CUTEst](https://github.com/ralna/CUTEst): Constrained and Unconstrained Testing Environment with safe threads for optimization software

[ForTimize](https://github.com/fedebenelli/ForTimize): aims to standarize the way to call optimization functions to ease the process of selecting algorithms to optimize problems, by Federico E. Benelli. The gradient descent and Nelder-Mead algorithms are implemented.

[GALAHAD](https://github.com/ralna/GALAHAD): library of modern Fortran modules for nonlinear optimization

[nlopt-f](https://github.com/awvwgk/nlopt-wrap): Fortran bindings for the NLopt library, by awvwgk. While the NLopt library supports Fortran by using implicit interface calling conventions, those are not type-safe. 

[PYthon OPTimization Framework (pyOpt)](https://github.com/madebr/pyOpt): object-oriented framework for formulating and solving nonlinear constrained optimization problems, calling Fortran codes

[schittkowski-test-problems](https://github.com/jacobwilliams/schittkowski-test-problems): an associated book is [More Test Examples for Nonlinear Programming](https://link.springer.com/book/10.1007/978-3-642-61582-5), by Klaus Schittkowski, Springer (1987)          

[SEISCOPE optimization toolbox wrapper](https://github.com/ofmla/seiscope_opt_toolbox_w_ctypes): demonstrates how to use the [SEISCOPE optimization toolbox](https://seiscope2.osug.fr/SEISCOPE-OPTIMIZATION-TOOLBOX?lang=en) from Python. The original code is public domain and was written by Ludovic Métivier and Romain Brossier.


### Other

[libdlfind](https://github.com/digital-chemistry-laboratory/libdlfind): C-API and Python interface to the [DL-FIND](https://chemshell.org/dl-find/) geometry optimization library. It is mainly intended for use in high-level libraries as an optimization backend.
