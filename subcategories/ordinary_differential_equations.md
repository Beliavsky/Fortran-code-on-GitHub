## Ordinary Differential Equations

* [Runge-Kutta Methods](#runge-kutta-methods) (7)
* [Multistep and Stiff Solvers (ODEPACK, VODE, CVODE)](#multistep-and-stiff-solvers-odepack-vode-cvode) (10)
* [Differential-Algebraic Equations](#differential-algebraic-equations) (3)
* [Delay, Boundary Value, and Continuation Problems](#delay-boundary-value-and-continuation-problems) (3)
* [Object-Oriented ODE Frameworks](#object-oriented-ode-frameworks) (5)
* [Other](#other) (6)

### Runge-Kutta Methods

[dop853](https://github.com/jacobwilliams/dop853): modern Fortran (2003/2008) implementation of Hairer's DOP853 ODE solver, by Jacob Williams. The original FORTRAN 77 code has been extensively refactored, and is now object-oriented and thread-safe, with an easy-to-use class interface. DOP853 is an explicit Runge-Kutta method of order 8(5,3) due to Dormand & Prince (with stepsize control and dense output).

[easydop853](https://github.com/GasinAn/easydop853): modern implementation of Hairer's DOP853 ODE solver by Jiachen An, simplifying that of Jacob Williams. A much-easier-to-use subroutine interface has been created by using the original easy-to-use class interface, however, for simplicity, users can only set the ODE and the initial condition, and cannot set other parameters, such as error tolerance parameters, which can be set by using the original implementation.

[generic_rk](https://github.com/cbcoutinho/generic_rk): modularize solvers for ordinary differential equations (ODEs) in Fortran, by cbcoutinho

[RKAdaptiveMethods](https://github.com/kayejlli/RKAdaptiveMethods): implements adaptive Runge-Kutta methods rk54Sharp, rk54Dormand, rk65Dormand, rk87Dormand, rk87EnrightVerner, rk108Feagin, rk109Legendre, rk1210Feagin, rk1211Peter, rk1412Long, and rk1412Feagin and tests them on the Pleiades problem, a 7 body 2-dimensional gravitational system, by kayejlli. Can be called by Python via f2py or by a Fortran main program.

[rkf45](https://github.com/zoziha/rkf45): Fehlberg fourth-fifth order Runge-Kutta method, adapted by zoziha from the code at Netlib

[rklib](https://github.com/jacobwilliams/rklib): Fixed and variable-step Runge-Kutta solvers in Modern Fortran, by Jacob Williams

[rksuite](https://github.com/jacobwilliams/rksuite): Runge-Kutta methods for the numerical solution of the initial value problem for a first order system of ordinary differential equations


### Multistep and Stiff Solvers (ODEPACK, VODE, CVODE)

[ddeabm](https://github.com/jacobwilliams/ddeabm): modern object-oriented Fortran implementation of the DDEABM Adams-Bashforth-Moulton ODE solver, by Jacob Williams and web-flow

[divalib](https://github.com/jacobwilliams/divalib): DIVA, the variable order Adams method ODE solver by Fred T. Krogh, modernized by Jacob Williams. It is an efficient, full-featured solver for non-stiff ordinary differential equations.

[dvode](https://github.com/jacobwilliams/dvode): Modern Fortran Edition of the [DVODE](https://computing.llnl.gov/projects/odepack) ODE Solver, by Jacob Williams

[fvode](https://github.com/jacobwilliams/fvode): translation of the CVODE ODE integrator from SUNDIALS v7.9.0, by Jacob Williams. CVODE is a solver for stiff and nonstiff ordinary differential equation (ODE) systems (initial value problem) given in explicit form.

[Hairer-Wanner solvers for stiff ODE problems (hwode)](https://github.com/cpmech/hwode): code from the books Hairer, Norsett and Wanner (1993): [Solving Ordinary Differential Equations. Nonstiff Problems. 2nd edition](https://link.springer.com/book/10.1007/978-3-540-78862-1). Springer Series in Comput. Math. and Hairer and Wanner (1996): [Solving Ordinary Differential Equations. Stiff and Differential-Algebraic Problems. 2nd edition](https://link.springer.com/book/10.1007/978-3-642-05221-7). Springer Series in Comput. Math.

[ODEPACK](https://github.com/jacobwilliams/odepack): collection of solvers for the initial value problem for ordinary differential equation systems

[ODEPACK](https://github.com/cfinch/odepack): re-packaging of the ODEPACK differential equation library, with improved HTML documentation, by cfinch

[odepack](https://github.com/Nicholaswogan/odepack): Modern Fortran interface by Nick Wogan for the LSODA and LSODAR routines in ODEPACK, which is for solving ordinary differential equation initial value problems. This repository contains a modified version of ODEPACK which is threadsafe.

[stiff3](https://github.com/ivan-pi/stiff3): subprogram for solving stiff autonomous systems of ordinary differential equations (ODE's) using a semi-implicit Runge-Kutta method with three steps (SIRK3), by Ivan Pribec and Sebastian Ehlert. The stiff3 source code was originally published in the following book: Villadsen, J., & Michelsen, M. L. (1978). [Solution of differential equation models by polynomial approximation](http://www.gbv.de/dms/ilmenau/toc/011270667.PDF). Prentice-Hall, Inc.

[sundials_cuda_fortran](https://github.com/VictoriaGuenter/sundials_cuda_fortran): interfaces for the NVector and Magma Dense SUNMatrix for [Sundials](https://github.com/LLNL/sundials), by Victoria Guenter. An associated talk is [GPU Acceleration of the SUMMA-SUNDIALS Land Model](https://agu.confex.com/agu/agu24/meetingapp.cgi/Paper/1659173).


### Differential-Algebraic Equations

[dae4py](https://github.com/JonasBreuling/dae4py): Python wrappers by Jonas Breuling for the daskr, daspk, dassl, pside, and radau Fortran codes

[daskr](https://github.com/davidpfister/daskr): differential-algebraic system solver with rootfinding, by P. N. Brown et al. It includes options for both direct and iterative (Krylov) methods for the solution of the linear systems arising at each (implicit) time step.

[daskr](https://github.com/HugoMVale/daskr): modernized version of DASKR, a differential-algebraic system solver with root-finding, by HugoMVale


### Delay, Boundary Value, and Continuation Problems

[AUTO](https://github.com/auto-07p/auto-07p): software for continuation and bifurcation problems in ordinary differential equations originally written in 1980 and widely used in the dynamical systems community

[dde_solver](https://github.com/WarrenWeckesser/dde_solver): update by Warren Weckesser of Shampine and Thompson's DDE_SOLVER, a Fortran library for delay differential equations

[twopnt](https://github.com/perazz/twopnt): modern Fortran translation by Federico Perini of the [TWOPNT](https://citeseerx.ist.psu.edu/document?repid=rep1&type=pdf&doi=dcf780dafc70adedeff9a9348d5e5e2225031326) program for boundary value problems


### Object-Oriented ODE Frameworks

[diffeq](https://github.com/jchristopherson/diffeq): library providing an object-oriented approach to solving ordinary differential equations, by Jason Christopherson. Available ODE solvers are 4th Order Runge-Kutta and Adams-Bashforth-Moulton (fixed step) and Dormand-Prince Runge-Kutta 5th/4th Order
and Bogacki-Shampine Runge-Kutta 3rd/2nd Order (variable step).

[FATODE](https://github.com/ComputationalScienceLaboratory/FATODE): set of integrators to solve ordinary differential system y'=f(t,y) with capabilities of direct and adjoint sensitivity analysis, from ComputationalScienceLaboratory

[Fortran Library for numerical INTegration of differential equations (FLINT)](https://github.com/princemahajan/FLINT): modern object-oriented fortran library that provides four adaptive step-size explicit Runge-Kutta (ERK) methods of order 5, 6, 8, and 9 along with dense-output and multiple event-detection support for each of the methods, by Bharat Mahajan. The code is written such that any other ERK method can be implemented by including its coefficients with minimum changes required in the code. 

[FORTRAN-ODE-Toolbox](https://github.com/bryand4140/FORTRAN-ODE-Toolbox): codes for solving linear and non-linear ordinary differential equations using the RK4, RK4 adaptive, and Dormand-Prince RK5 adaptive step methods, by Bryan Durham

[odeint](https://github.com/thomasbiekoetter/odeint): library for integrating ordinary differential equations (ODEs), by Thomas Biekötter. Provides fixed-step Euler and fourth-order Runge-Kutta (RK4) integrators, plus an adaptive Cash-Karp Runge-Kutta method (RK45) with automatic step-size control, all behind a uniform interface.


### Other

[fortran-xtfc](https://github.com/neuralXray/fortran-xtfc): Extreme Theory of Functional Connections (X-TFC) algorithm to solve ordinary differential equations (ODEs) as initial value problems, applied to Robertson's problem in chemical kinetics, by neuralXray

[n-dimensional-scalar](https://github.com/murdock-aubry/n-dimensional-scalar): computes a basis of the solution space of n^th order scalar equations, time-independent of the magnitude and complexity of the coefficient functions, associated with preprint [The Levin approach to the numerical calculation of phase functions](https://arxiv.org/abs/2308.03288) (2023), by Murdock Aubry and James Bremer

[ode-solvers-fortran](https://github.com/Gio137/ode-solvers-fortran): one-step methods for the scalar initial-value problem in Fortran 2018, by Giovanni Baccarin. Explicit Euler, implicit Euler, Crank-Nicolson, Heun, and classical Runge-Kutta 4 share one interface and are checked against exact solutions for order and stiff stability.

[Parareal-Lorenz](https://github.com/KyFaxTeam/Parareal-Lorenz): implements both sequential RK4 and parallel Parareal solvers to efficiently simulate four dynamic regimes (non-walker, regular walker, chaotic walker, oscillations), from KyFaxTeam

[Stage-wise Evolution Library for Accelerators and HPC (SELAH)](https://github.com/szaghi/SELAH): time-evolution operators for block-structured field solvers, by Stefano Zaghi and Giacomo Rossi. Successor of [FOODIE](https://github.com/szaghi/FOODIE): verified scheme tableaux, bandwidth-bound kernels over the caller's arrays, and a stepper the caller drives one stage at a time, with no dynamic dispatch where the cells are swept.

[SymplecF](https://github.com/tmfss/SymplecF): library of symplectic integrators for separable and non-separable Hamiltonian flows, by Timóteo Fassoni. Implements structure-preserving integration schemes whose discrete flow maps satisfy the symplectic condition $$ M^T J M = J $$ obeying Liouville's theorem and bounding energy errors to small, non-drifting oscillations around a modified (shadow) Hamiltonian.
