## Computational Fluid Dynamics

* [General-Purpose CFD Frameworks](#general-purpose-cfd-frameworks) (13)
* [Compressible Flow and Gas Dynamics](#compressible-flow-and-gas-dynamics) (19)
* [Aerodynamics, Airfoils, and Panel Methods](#aerodynamics-airfoils-and-panel-methods) (16)
* [Turbulence: DNS and LES](#turbulence-dns-and-les) (25)
* [High-Order Methods: DG, Spectral Element, Flux Reconstruction](#high-order-methods-dg-spectral-element-flux-reconstruction) (7)
* [Lattice Boltzmann Methods](#lattice-boltzmann-methods) (11)
* [Multiphase and Particle-Laden Flows](#multiphase-and-particle-laden-flows) (14)
* [Particle, SPH, and Vortex Methods](#particle-sph-and-vortex-methods) (6)
* [Magnetohydrodynamics and Rotating Convection](#magnetohydrodynamics-and-rotating-convection) (7)
* [Educational and Simple Solvers](#educational-and-simple-solvers) (15)
* [CFD Utilities, Data Formats, and Coupling](#cfd-utilities-data-formats-and-coupling) (6)
* [Stability, Adjoint, and Sensitivity Analysis](#stability-adjoint-and-sensitivity-analysis) (5)
* [Free-Surface, Marine, and Environmental Flows](#free-surface-marine-and-environmental-flows) (4)
* [Other](#other) (5)

### General-Purpose CFD Frameworks

[asimov-ccs](https://github.com/asimovpp/asimov-ccs): CFD and combustion code designed to scale to large numbers of cores. It follows a "separation of concerns' design that separates interfaces from implementations, and physics from parallelisation.

[code_saturne](https://github.com/code-saturne/code_saturne): CFD software handling either incompressible or expandable flows with or without heat transfer and turbulence

[FEST-3D](https://github.com/FEST3D/FEST-3D): solves Navier-Stokes equations on a structured grid using state of the art finite-volume numerical methods. It is a modular, multiblock finite-volume code developed to solve compressible flow problems encountered in the field of aerodynamics.

[Flexible Aerodynamic Solver Technology (FAST)](https://github.com/onera/Fast): set of Python modules implementing HPC solvers for computational fluid dynamics, calling Fortran code, from ONERA, the French Aerospace Lab

[fluidity](https://github.com/FluidityProject/fluidity): open source, general purpose, multiphase computational fluid dynamics code capable of numerically solving the Navier-Stokes equation and accompanying field equations on arbitrary unstructured finite element meshes in one, two and three dimensions

[Fortran Environment for Numerics (FEN)](https://github.com/fradevita/FEN): environment for performing numerical simulations, including a finite difference solver for the incompressible Navier-Stokes equations, fast direct solver for the solution of the Poisson equation, volume of Fluid solver (MTHINC) for multiphase simulations, 
direct forcing immersed boundary method for simulation of flow around solid objects, and computational parallelism by MPI, by Francesco De Vita

[fosolvers](https://github.com/mianzhi/fosolvers): suite of free and open source solvers, created with the goals of solving practical engineering problems and being easy to hack, by mianzhi

[freeCappuccino](https://github.com/nikola-m/freeCappuccino): three-dimensional fully unstructured finite volume code for Computational Fluid Dynamics which comes in serial and parallel version, by nikola-m. FreeCappuccino is also a Fortran library for manipulation of discrete tensor fields, defined over polyhedral meshes.

[NGA2](https://github.com/desjardi/NGA2): high performance computing research library that provides a variety of finite volumes/finite difference solvers for typical fluid-related partial differential equations, by Olivier Desjardins and Austin Han

[O2-Project](https://github.com/kgpolitis/O2-Project): framework for CFD oriented scientific code development in Modern Fortran, by kgpolitis

[OFF](https://github.com/szaghi/OFF): solve, numerically, the Navier-Stokes equations of fluid dynamics by means of Finite Volume technique, by szaghi and giacrossi 

[phasta](https://github.com/PHASTA/phasta): Parallel Hierarchic Adaptive Stabilized Transient Analysis of compressible and incompressible Navier Stokes equations

[Turbulent Flows (T-Flows)](https://github.com/DelNov/T-Flows): computational fluid dynamics program originally developed at Delft University of Technology, the Netherlands. It features second order accurate, unstructured, cell-centered, finite volume discretization of incompressible Navier-Stokes equations with heat transfer and species transport. It is written in Fortran 90 and uses Message Passing Interface (MPI) for parallel execution.


### Compressible Flow and Gas Dynamics

[2DEulerSolver](https://github.com/FrostyNip/2DEulerSolver): numerically solve the Euler equations over a channel with a bump using Jameson scheme finite volume analysis, by FrostyNip

[astr](https://github.com/astr-code/astr): high-order finite-difference flow solver for compressible turbulence research, by Jian Fang et al.

[CloverLeaf_ref](https://github.com/UK-MAC/CloverLeaf_ref): solves the compressible Euler equations on a Cartesian grid, using an explicit, second-order accurate method, from UK-MAC. Each cell stores three values: energy, density, and pressure. 

[Compressible-Flow](https://github.com/obdwinston/Compressible-Flow): Riemann solver for the Euler equations on an unstructured triangular mesh using the finite volume method, by Winston Ong. The HLLC fluxes are computed by solving the x-split Riemann problem at each face, taking advantage of the rotational invariance of the flux vectors. Also [Incompressible-Flow](https://github.com/obdwinston/Incompressible-Flow) which implements Chorin's projection method to solve the incompressible Navier-Stokes equations on an unstructured triangular mesh using the finite volume method.

[contur](https://github.com/aldorona/contur): code in Appendix D of J.C. Sivells, [A computer program for the aerodynamic design of axisymmetric and planar nozzles for supersonic and hypersonic wind tunnels](https://apps.dtic.mil/sti/citations/ADA062944), ARO Inc., a Sverdrup Corporation Company, ADEC TR 78 63, December 1978.
The code uses a combination of analytical solutions, the method of  characteristics, and centerline distributions in order to calculate the divergent section of a convergent-divergent de Laval nozzle.

[CUBic Equation of state Navier-Stokes (CUBENS)](https://github.com/pcboldini/CUBENS): massively-parallel GPU-accelerated high-order solver for direct numerical simulations of non-ideal wall-bounded flows, by 
Pietro Carlo Boldini

[euler2D-kfvs-Fortran2003](https://github.com/truongd8593/euler2D-kfvs-Fortran2003): compressible Euler equations solver using kinetic flux vector splitting (KFVS) scheme, by truongd8593

[EulerFV](https://github.com/ackirby88/EulerFV): 2D unstructured finite volume Euler equation solver, by Andrew C. Kirby

[fvm-source-wb](https://github.com/hanveiga/fvm-source-wb): finite volume method code for Euler equations with source and well balancedness, by Maria Veiga. Also [1d-dg-nn](https://github.com/hanveiga/1d-dg-nn), a 1D discontinuous Galerkin code integrated with a neural net.

[GATT_DNS](https://github.com/marlonsmathias/GATT_DNS): Direct Numerical Simulation code for the compressible Navier-Stokes equations, associated with the thesis of Marlon Sproesser Mathias, [Computational study of the hydrodynamic stability of gaps and cavities in a subsonic compressible boundary layer](https://www.teses.usp.br/teses/disponiveis/18/18161/tde-29032022-085318/en.php) (2021)

[IBM_TENO](https://github.com/FallenCastle/IBM_TENO): GPU-accelerated solver for simulating supersonic flows using a combination of the Immersed Boundary Method (IBM) and Targeted Essentially Non-Oscillatory (TENO) schemes, by FallenCastle. It is designed to handle complex geometries efficiently on CUDA-enabled GPUs. Also [MHD_GDDC_GPU](https://github.com/FallenCastle/MHD_GDDC_GPU), a GPU-accelerated code based on the TENO and Gradient Descent Divergence Cleaning method (GDDC) to solve the ideal magnetohydrodynamics equations.

[Inverse-gas-dynamic-tables-and-codes](https://github.com/anillals/Inverse-gas-dynamic-tables-and-codes): programs and input data files for finding the Mach number through inverses of supersonic area ratio, subsonic area ratio, and Prandtl-Meyer angle, by anillals

[LNS3D compressible Navier-Stokes Solver](https://github.com/sscollis/lns3d): part of the [Flow Physics & Simulation](https://flow-physics-simulation.github.io/flow-physics-simulation/) code suite of fluid mechanics analysis codes to explore linear and nonlinear phenomena, primarily for compressible flows, by S. Scott Collis

[MovingEB_CNSAMReX](https://github.com/nataraj2/MovingEB_CNSAMReX): implementation of a moving embedded boundary algorithm for compressible flows within the compressible Navier-Stokes (CNS) framework in AMReX, by Mahesh Natarajan. Also [AxisymmetricJet](https://github.com/nataraj2/AxisymmetricJet), a flow solver for compressible, axisymmetric, cylindrical, nozzle jets.

[multimat_1drdg](https://github.com/lanl/multimat_1drdg): 1D discontinuous Galerkin solver for multi-material flows, associated with the paper [Multi-material hydrodynamics with algebraic sharp interface capturing](https://www.sciencedirect.com/science/article/abs/pii/S0045793020303741), by Aditya K. Pandare et al., <i>Computers & Fluids</i> (2021)

[OUxSBLI](https://github.com/htymjun/OUxSBLI): GPU-accelerated CFD code with Python API written in CUDA Fortran, by Jun Hatayama et al. It employs explicit high-order finite-difference schemes on a rectilinear grid (3D and 2D solvers) and a curvilinear grid.

[Supersonic TuRbulEnt Accelerated navier stokes Solver (STREAMS)](https://github.com/matteobernardini/STREAmS): performs Direct Numerical Simulations of compressible turbulent flows in Cartesian geometry solving the unsteady, fully compressible Navier-Stokes equations for a perfect gas, by matteobernardini et al. Currently, three canonical wall-bounded flows can be simulated: compressible turbulent channel flow, compressible zero-pressure-gradient turbulent boundary layer, and supersonic oblique shock-wave/turbulent boundary-layer interaction.

[UCNS3D](https://github.com/ucns3d-team/UCNS3D): unstructured compressible CFD code

[uranos-gpu](https://github.com/uranos-gpu/uranos-gpu): code associated with paper [URANOS: A GPU accelerated Navier-Stokes solver for compressible wall-bounded flows](https://www.sciencedirect.com/science/article/pii/S0010465523000620?via%3Dihub), by Francesco De Vanna et al., Computer Physics Communications (2023)


### Aerodynamics, Airfoils, and Panel Methods

[adflow](https://github.com/mdolab/adflow): flow solver developed by the MDO Lab at the University of Michigan. It solves the compressible Euler, laminar Navier–Stokes and Reynolds-averaged Navier–Stokes equations using structured multi-block and overset meshes.

[AerOpt](https://github.com/DrBenEvans/AerOpt): aerodynamic optimisation code based on control node parameterisation, by Ben Evans et al.

[C81-Interface](https://github.com/cibinjoseph/C81-Interface): parses and creates C81 formatted airfoil tables, by Cibin Joseph

[CFL3D](https://github.com/nasa/CFL3D): structured-grid, cell-centered, upwind-biased, Reynolds-averaged Navier-Stokes (RANS) code, by Chris Rumsey et al. It can be run in parallel on multiple grid zones with point-matched, patched, overset, or embedded connectivities.

[CMPLXFOIL](https://github.com/mdolab/CMPLXFOIL): version of Mark Drela's [XFOIL](https://web.mit.edu/drela/Public/web/xfoil/) code for the design and analysis of subsonic isolated airfoils with the GUI features removed and gradient computation implemented with the [complex-step method](https://mdolab.engin.umich.edu/wiki/guide-complex-step-derivative-approximation), from mdolab

[KatzPlotkin](https://github.com/cibinjoseph/KatzPlotkin): Fortran programs provided by Joseph Katz and Allen Plotkin in their book [Low-Speed Aerodynamics](https://www.amazon.com/Low-Speed-Aerodynamics-Second-Cambridge-Aerospace/dp/0521665523)

[Multi-order Approach to Calculating High-speed Linear aerodynamics (MachLine)](https://github.com/usuaero/MachLine): modern, unstructured, subsonic/supersonic flow solver currently being developed by the AeroLab. It is a linear panel method based on the Prandtl-Glauert equation. Also [MachUp](https://github.com/usuaero/MachUp), a Numerical Lifting-Line Algorithm

[PROFOIL](https://github.com/m-selig/PROFOIL): program for the inverse design of isolated airfoils, by Michael S. Selig

[Propeller Panel Method (PROPAN)](https://github.com/joaomrbaltazar/PROPAN): panel code for the calculation of steady and unsteady potential flow around foils, open and ducted propellers, and wind and marine current turbines. PROPAN was developed by MARETEC (Marine and Environmental Technology Research Centre) at Instituto Superior Técnico (IST), which belongs to Lisbon University.

[pyAVL](https://github.com/joanibal/pyAVL): stripped-down version by Josh Anibal of Mark Drela and Harold Youngren's famous Athena Vortex Lattice (AVL) code wrapped in python with f2py. This allows one to more easily conduct large parameter sweeps in AVL or to include AVL into a larger model.

[pyTSFoil](https://github.com/swayli94/pyTSFoil): Python interface of TSFOIL2, an inviscid transonic small-disturbance (TSD) solver for ﬂow past lifting airfoils, by Runze Li. It solves the transonically-scaled perturbation potential, and similarity variables that lead to the computation of the pressure coeﬃcient distribution, Cp, along the airfoil surface, that can then be integrated to yield lift and drag coeﬃcients.

[ransfoil](https://github.com/sdhzhs/ransfoil): console to simulate airflow around an airfoil based on RANS approach

[TLNS3D](https://github.com/nasa/TLNS3D): solves Reynolds-averaged Navier-Stokes Equations to simulate turbulent, viscous flows over three-dimensional configurations, from NASA. A general multiblock grid approach is used to model complex configurations.

[Xfoil-for-Mac](https://github.com/nolankucd/Xfoil-for-Mac): tweaks by nolankucd of the [Xfoil](https://web.mit.edu/drela/Public/web/xfoil/) aerodynamics
engine to allow installation on MacOS 11 with gfortran

[Xoptfoil](https://github.com/montagdude/Xoptfoil): airfoil optimization code using the [Xfoil](https://web.mit.edu/drela/Public/web/xfoil/) aerodynamics
engine, by montagdude and Geoff Sokoll

[Xoptfoil2](https://github.com/jxjo/Xoptfoil2): optimizes an airfoil based on its aerodynamic characteristics, by Jochen Guenzel. It follows an approach to airfoil design that could be called 'design by polars' - in contrast to the classic design methods such as 'inverse design' or 'direct design'.


### Turbulence: DNS and LES

[Advanced Finite Difference flow solver with Multiple Resolution and Phase-Field implementations (AFiD-MuRPhFi)](https://github.com/chowland/AFiD-MuRPhFi): highly parallel application for simulating canonical flows in a channel domain, by Chris Howland

[Canonical Large-Eddy Simulation (CaLES)](https://github.com/soaringxmc/CaLES): GPU-accelerated finite-difference solver designed for large-eddy simulations (LES) of incompressible wall-bounded flows in massively parallel environments, built upon the existing direct numerical simulation (DNS) solver CaNS, by Pedro Costa et al.

[CaNS](https://github.com/CaNS-World/CaNS): fast, massively-parallel direct numerical simulations (DNS) of canonical flows, by p-costa and nscapin. Also [CaNS-Fizzy](https://github.com/CaNS-World/CaNS-Fizzy) for fast, massively-parallel simulations of two-phase flows with heat transfer

[channel](https://github.com/davecats/channel): direct numerical simulation of an incompressible turbulent channel flow with two dimensional parallelization, by Davide Gatti

[Channel3d](https://github.com/GongZheng-Justin/Channel3d): efficient second- /fourth-order finite-difference direct numerical simulation (DNS) solver with versatile viscous treatments, also with the ability to handle different boundary conditions, by GongZheng-Justin

[DesignTurb](https://github.com/YYgroup/DesignTurb): offers a versatile method for constructing the vorticity of vortex tubes with customizable centerline topology, differential twist, and variable thickness. An associated paper is [Role of internal structures within a vortex in helicity dynamics](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/role-of-internal-structures-within-a-vortex-in-helicity-dynamics/5D9EA732FBF63696BA498525BA35D113), by Weiyu Shen et al., Journal of Fluid Mechanics (2023).

[FLUSI](https://github.com/pseudospectators/FLUSI): Fluid-Structure-Interaction / MHD Research Code, from pseudospectators. Relies on Fourier transforms for derivatives and the volume penalization method to include obstacles.

[Geophysical High-Order Suite for Turbulence (GHOST)](https://github.com/pmininni/GHOST): accurate and highly scalable pseudospectral code that solves a variety of PDEs often encountered in studies of turbulent flows. It is mainly developed by Pablo Mininni and Duane Rosenberg, with contributions from many users.

[HIT36](https://github.com/aroccon/HIT36): pseudo-spectral code for Direct Numerical Simulation (DNS) of homogenous isotropic turbulence, by Alessio Roccon

[Homogeneous Isotropic Turbulence in 3D (hit3d)](https://github.com/schumakov/hit3d): pseudo-spectral DNS code for simulation of homogeneous isotropic incompressible turbulence in three dimensional space, associated with the paper [Scaling properties of subgrid-scale energy dissipation](https://pubs.aip.org/aip/pof/article-abstract/19/5/058104/256754/Scaling-properties-of-subgrid-scale-energy), by Sergei G. Chumakov, <i>Physics of Fluids</i> (2007)

[Incompact3d](https://github.com/xcompact3d/Incompact3d): Fortran-MPI based, finite difference high-performance code for solving the incompressible Navier-Stokes equation and as many as needed scalar transport equations

[lesgo](https://github.com/lesgo-jhu/lesgo): solves the filtered Navier-Stokes equations in the high-Reynolds number limit on a Cartesian mesh, from the Turbulence Research Group at Johns Hopkins University. Originally designed to simulate flow in the atmospheric boundary layer, LESGO has been extended and used to simulate flow over tree canopies, wall-mounted cubes, and wind turbine arrays, among other things.

[Mapped Legendre Spectral Method Code (MLegS)](https://github.com/UCBCFD/MLegS): code package based on a modernized and parallelized spectral method for vortical (swirling) flow simulations in an unbounded domain. An associated paper is [Linear stability analysis of wake vortices by a spectral method using mapped Legendre functions](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/linear-stability-analysis-of-wake-vortices-by-a-spectral-method-using-mapped-legendre-functions/F0742ACF5E8A1E776381BDF7DAEB27C3), by Sangjoon Lee and Philip S. Marcus, Journal of Fluid Mechanics (2023).

[Multi Grid Large Eddy Turbulence (mglet-base)](https://github.com/kmturbulenz/mglet-base): incompressible Navier-Stokes flow solver, a subset of the commercial product MGLET from [KM Turbulenz GmbH](https://km-turbulenz.de/)

[osinco3d](https://github.com/jojoledemago/osinco3d): code designed to solve the 3D Navier-Stokes equations for incompressible flow using a high-order finite difference method, using Chorin's projection method. by jojoledemago

[Polymer_DNS](https://github.com/ryankellybp11/Polymer_DNS): direct numerical simulation code for channel/boundary layer flows with an external force field, and optional passive scalar and polymer additives, by Ryan Kelly

[ps3d](https://github.com/matt-frey/ps3d): pseudo-spectral code for turbulent flows in 3D, associated with the paper [The stability of inviscid Beltrami flow between parallel free-slip impermeable boundaries](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/stability-of-inviscid-beltrami-flow-between-parallel-freeslip-impermeable-boundaries/B34AC971DD2262386BB10E9E76E7646C), by David Dritschel and Matthias Frey, Journal of Fluid Mechanics (2023)

[rbsolve](https://github.com/jhardenberg/rbsolve): code for Rayleigh-Benard (natural convection) problem simulation with Boussinesq approximation. An associated paper is [Generation of Large-Scale Winds in Horizontally Anisotropic Convection](https://arxiv.org/abs/1501.07308), by J. von Hardenberg et al., Phys. Rev. Lett. (2015).

[rdshellmodel](https://github.com/nicholasmr/rdshellmodel): Rathmann and Ditlevsen (2016) helical shell model of turbulence (http://arxiv.org/abs/1602.02553)

[SNaC](https://github.com/p-costa/SNaC): multi-block solver for massively parallel direct numerical simulations (DNS) of fluid flows, by p-costa and 
nscapin

[Special Periodic Continuation Turbulence Solver (SPECTER)](https://github.com/mfontanaar/SPECTER): performs numerical integration in 3D space for a set of PDEs usually found in fluid dynamics, by Mauro Fontana and Pablo Mininni. A pseudo-spectral method is used to compute spatial derivatives, coupled with an adjustable order Runge-Kutta time stepping.

[Synthetic Eddy Method (SEM)](https://github.com/blackcata/SEM): code associated with paper [Extended synthetic eddy method to generate inflow data for turbulent thermal boundary layer](https://www.sciencedirect.com/science/article/abs/pii/S0017931018332289), by Geunwoo Oh et al., International Journal of Heat and Mass Transfer, 2019. A related project is [Synthetic-Eddies](https://github.com/Niceno/Synthetic-Eddies) by Bojan Niceno.

[Synthetic-Eddy-Method-KCX2013](https://github.com/AkshayPatil1994/Synthetic-Eddy-Method-KCX2013): serial implementation by Akshay Patil of the Synthetic Eddy Method described in the paper [Divergence-free turbulence inflow conditions for large-eddy simulations with incompressible flow solvers](https://www.sciencedirect.com/science/article/abs/pii/S0045793013002132), by Yusik Kim et al., Computers & Fluids (2013).

[tlab](https://github.com/turbulencia/tlab): Tools to simulate and analyze turbulent flows in 2D and 3D configurations, from turbulencia. The numerical schemes are based on compact finite differences with structured meshes, where grid stretching allowed. Time advancement in based on Runge-Kutta schemes.

[WABBIT](https://github.com/adaptive-cfd/WABBIT): Wavelet Adaptive Block-Based solver for Interactions with Turbulence, from adaptive-cfd


### High-Order Methods: DG, Spectral Element, Flux Reconstruction

[flexi](https://github.com/flexi-framework/flexi): High-Order Unstructured Discontinuous Galerkin Fluid Dynamics Solver

[fluxo](https://github.com/project-fluxo/fluxo): solves linear and nonlinear advection diffusion equations, for example the compressible Navier-Stokes equations, the resistive magneto-hydrodynamic equations and others

[Glenn Flux Reconstruction (GFR)](https://github.com/nasa/GFR): high-order computational fluid dynamics code for large-eddy simulations, by scspiegel and Jason Duley. It is based on the simple and efficient flux reconstruction method and accurate to arbitrary order through a user-supplied input parameter.

[HORSES3D High-Order (DG) Spectral Element Solver](https://github.com/loganoz/horses3d): multiphysics environment where the compressible Navier-Stokes equations, the incompressible Navier–Stokes equations, the Cahn–Hilliard equation and entropy–stable variants are solved. Arbitrary high–order, p–anisotropic discretisations are used, including static and dynamic p–adaptation methods (feature-based and truncation error-based).

[Nek5000](https://github.com/Nek5000/Nek5000): fast and scalable high-order solver for computational fluid dynamics.  Applications span a wide range of fields, including fluid flow, thermal convection, combustion and magnetohydrodynamics.

[NekIBM](https://github.com/YunchaoYang/NekIBM): implementation of Immersed Boundary Method for for exascale simulation of multiphase flow based on the Spectral Element Method Nek5000/CMTnek code, by Yunchao Yang

[Neko](https://github.com/ExtremeFLOW/neko): portable framework for high-order spectral element flow simulations, by Niclas Jansson et al. It adopts an object-oriented approach, allowing multi-tier abstractions of the solver stack and facilitating various hardware backends ranging from general-purpose processors, CUDA and HIP enabled accelerators to SX-Aurora vector processors.


### Lattice Boltzmann Methods

[AMR-LBM-OpenMP-2D](https://github.com/AbbasHub/AMR-LBM-OpenMP-2D): Adaptive Mesh Refinement (AMR) technique utilized with the Lattice-Boltzmann Method (LBM) for numerical simulation of multiphase flows, by AbbasHub. OpenMP is used for parallelization of the code on share-memory machines.

[BGK2D_GPU](https://github.com/gamati01/BGK2D_GPU): 2D CFD Lattice Boltzmann Method code developed to 1) give an efficient implementation of LBM 2) Exploit mulithreading 3) Assess performance using (different) GPUs, by Giorgio Amati. Also [BGK3D_GPU](https://github.com/gamati01/BGK3D_GPU).

[EOF](https://github.com/parkeryang69/EOF): simulation of electro-osmotic flow by Lattice Boltzmann method, by parkeryang69

[Fortran LBM](https://github.com/samieeme/Fortran-LBM-MSc-2013): Lattice Boltzmann solver for fluid flows, by Mehdi Samiee

[FSILBM3D](https://github.com/gaoak/FSILBM3D): fluid-structure interaction solver based on Lattice Boltzmann method, by Ankang Gao

[IMEXLB-1.0](https://github.com/lucaso19891019/IMEXLB-1.0): Lattice Boltzmann Method (LBM) proxy application code-suite for heterogeneous platforms (such as ThetaGPU). A ProxyApp, by definition, is a proxy for a full-fledged application code that simulates a wider array of problems.

[Improved_Phase-Field_LBM_2D](https://github.com/AbbasHub/Improved_Phase-Field_LBM_2D): Improved conservative phase-field LBM code for multiphase flows in a 2D periodic domain, by Abbas Fakhari. It is a sample Lattice-Boltzmann solver for two-phase flows.

[LBcuda](https://github.com/copmat/LBcuda): CUDA Fortran code to solve Lattice Boltzmann equations of a multi-component flow interacting with rigid spherical particles, by Fabio Bonaccorso et al.

[lbm2d_opencl](https://github.com/LKedward/lbm2d_opencl): D2Q9 BGK Lattice Boltzmann code written in OpenCL and Modern Fortran, by Laurence Kedward

[MF-LBM](https://github.com/lanl/MF-LBM): Portable, Scalable and High-performance Lattice Boltzmann Code for DNS of Flow in Porous Media, from LANL

[MGLC](https://github.com/cheryli/MGLC): multi-GPU parallel implementation of LBM(Lattice Boltzmann Method), using OpenACC to accelerate codes on single GPU and MPI for inter-GPU communication


### Multiphase and Particle-Laden Flows

[cemfDEM](https://github.com/hamidrezanorouzi/cemfDEM): code corresponding to the book [Coupled CFD-DEM Modeling: Formulation, Implementation and Application to Multiphase Flows](https://www.wiley.com/en-us/Coupled+CFD+DEM+Modeling%3A+Formulation%2C+Implementation+and+Application+to+Multiphase+Flows-p-9781119005292) by Hamid Reza Norouzi et al.

[CP3d](https://github.com/GongZheng-Justin/CP3d): code associated with Z. Gong, Z. Wu, C. An, B. Zhang, X. Fu, CP3d: [A comprehensive Euler-Lagrange solver for direct numerical simulation of particle-laden flows](https://journals.scholarsportal.info/details/00104655/v286icomplete/nfp_cacesfdnsopf.xml), Computer Physics Communications, 286 (2023) 108666.

[Drops](https://github.com/nikoscham/Drops): simulation code for predicting the equilibrium shape of a droplet on a structured substrate by solving the Young-Laplace equation of capillary hydrostatics. An associated paper is [Enabling efficient energy barrier computations of wetting transitions on geometrically patterned surfaces](https://pubs.rsc.org/en/content/articlelanding/2013/sm/c3sm51377g), by Nikolaos T. Chamakos et al., <i>Soft Matter</i> (2013).

[FLOW36](https://github.com/MultiphaseFlowLab/FLOW36): pseudo-spectral code for direct numerical simulation of multiphase turbulence based on a phase-field model approach. An associated paper is [FLOW36: A Spectral solver for phase-field based multiphase turbulence simulations on heterogeneous computing architectures](https://www.sciencedirect.com/science/article/pii/S0010465525001420), by Alessio Roccon et al., <i>Computer Physics Communications</i> (2025).

[Fluid Transport Accelerated Solver (FluTAS)](https://github.com/Multiphysics-Flow-Solvers/FluTAS): modular, multiphysics code for multiphase fluid dynamics simulations. The code is written following a "functional programming" approach and aims to accommodate various independent modules. One of the main purposes of the project is to provide an efficient framework able to run both on many-CPUs (MPI) and many-GPUs (MPI+OpenACC+CUDA-Fortran).

[jCODE](https://github.com/jessecaps/jCODE): high-performance multiphase/multi-physics flow solver from the Jesse Capecelatro research group. The code is capable of solving the multi-component compressible Navier-Stokes equations on structured curvilinear meshes using a class of high-order energy-stable finite difference operators. 

[Lubrication-Dynamics-Biviscous](https://github.com/BCAM-CFD/Lubrication-Dynamics-Biviscous): code for suspensions in Newtonian and biviscous matrices with a lubrication dynamics model, associated with paper [Numerical investigation of the rheological behavior of a dense particle suspension in a biviscous matrix using a lubrication dynamics method](https://www.sciencedirect.com/science/article/abs/pii/S037702572030080X), by S.S. Prasanna Kumar et al., Journal of Non-Newtonian Fluid Mechanics (2020).

[MHIT36](https://github.com/MultiphaseFlowLab/MHIT36): code for direct numerical simulation of Navier-Stokes equation coupled with a phase-field method, Allen-Cahn Diffuse Interface (ACDI), for interface description, by Alessio Roccon et al. There is a multi-GPU version of MHIT36 using cuDecomp (Nvidia only).

[Multi-component Flow Code (MFC)](https://github.com/MFlowCode/MFC): parallel simulation software for multi-component, multi-phase, and bubbly flows, by Spencer Bryngelson et al. [MicroFC](https://github.com/MFlowCode/MicroFC) is a mini-app for Baer-Nunziato-like models, interface capturing schemes, finite-volume WENO reconstruction, HLLC Riemann solvers, and large-scale OpenACC offloading of (multi-component) compressible fluid dynamics

[NCAR Turbulence with Lagrangian Particles (NTLP)](https://github.com/RichterLab/NTLP): simulates turbulent flows  using Lagrangian particle tracking to model complex fluid element trajectories, from RichterLab

[ppiclF](https://github.com/dpzwick/ppiclF): applications include element-based particle-in-cell simulations, such as Euler-Lagrange mutliphase flow simulation, immersed boundary methods, and even atomistic-scale modeling. An associated paper [ppiclF: A Parallel Particle-In-Cell Library in Fortran](https://joss.theoj.org/papers/10.21105/joss.01400), by David Zwick, <i>Journal of Open Source Software</i> (2019).

[Rocflupicl](https://github.com/thierrydaoud/Rocflupicl): solves the three-dimensional time-dependent compressible Navier-Stokes equations
on moving and/or deforming unstructured grids, by Thierry Daoud and ATCouture

[SIMS_MHT](https://github.com/rafaelgabler/SIMS_MHT): numerical simulation of multibody suspensions of magnetic particles using Langevin and Stokesian Dynamics,  optimized for magnetic hyperthermia simulations. Associated paper: [The influence of hydrodynamic effects on the complex susceptibility response of magnetic fluids undergoing oscillatory fields: New insights for magnetic hyperthermia], by Guimaraes, A. B. ; Cunha, F. R., and Gontijo, R. G., Physics of Fluids, v. 32, p. 012008-012008-17, 2020.

[unified-bubble-theory](https://github.com/fslab-heu/unified-bubble-theory): code associated with paper [A unified theory for bubble dynamics](https://pubs.aip.org/aip/pof/article/35/3/033323/2882023/A-unified-theory-for-bubble-dynamics), by A-Man Zhang et al., Physics of Fluids (2023)


### Particle, SPH, and Vortex Methods

[EPIC](https://github.com/matt-frey/epic): Elliptical Parcel-in-Cell model for fluid dynamics, by Matt Frey

[fvortex](https://github.com/slitvinov/fvortex): implements vortex method, with applications to Elliptic Lamb–Oseen vortex and Melander, McWilliams, and Zabusky vortex, by Sergey Litvinov

[LPPM](https://github.com/pbosler/LPPM): Lagrangian Particle-Panel Method for solving the barotropic vorticity equation and the advection equation on the sphere and in the plane. Associated paper: P. Bosler, L. Wang, R. Krasny, and C. Jablonowski, 2014, [A Lagrangian particle/panel method for the barotropic vorticity equation on a rotating sphere](https://iopscience.iop.org/article/10.1088/0169-5983/46/3/031406), Fluid Dynamics Research, 46 : 031406.

[Smoothed Particle Hydrodynamics（SPH)](https://github.com/zoziha/SPH): uses code from the book [Smooth Particle hydrodynamics - A Meshfree Particle Method](https://www.worldscientific.com/worldscibooks/10.1142/5340) as a starting point, by zoziha

[SPH_fractional](https://github.com/BCAM-CFD/SPH_fractional): code for simulating fluids using the SPH integral viscoelastic method, associated with the paper [Smoothed Particle Hydrodynamics simulations of integral multi-mode and fractional viscoelastic models](https://www.sciencedirect.com/science/article/abs/pii/S037702572400051X), by Luca Santelli et al., Journal of Non-Newtonian Fluid Mechanics (2024)

[VortoNeX](https://github.com/CPimentelMx/VortoNeX): code associated with paper [The Full Non-linear Vortex Tube-Vorton Method: the pre-stall condition](https://github.com/CPimentelMx/VortoNeX), by Jesus Carlos Pimentel-Garcia, <i>Advances in Aerodynamics</i>, (2024) 


### Magnetohydrodynamics and Rotating Convection

[Exact_Riemann_Solver](https://github.com/bgiacoma/Exact_Riemann_Solver): code associated with [The exact solution of the Riemann problem in relativistic magnetohydrodynamics](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/exact-solution-of-the-riemann-problem-in-relativistic-magnetohydrodynamics/96301C50DDB8E673859CF715B0813F3B), by B. Giacomazzo and L. Rezzolla, Journal of Fluid Mechanics 562, 223 (2006)

[MagIC](https://github.com/magic-sph/magic): simulates fluid dynamics in a spherical shell. MagIC solves for the Navier-Stokes equation including Coriolis force, optionally coupled with an induction equation for Magneto-Hydro Dynamics (MHD), a temperature (or entropy) equation and an equation for chemical composition under both the anelastic and the Boussinesq approximations.

[OpenMHD](https://github.com/zenitani/OpenMHD): one/two-dimensional magnetohydrodynamic (MHD) codes, by zenitani

[pencil-code](https://github.com/pencil-code/pencil-code): high-order finite-difference code for compressible hydrodynamic flows with magnetic fields and particles

[Rayleigh - dynamo in spherical geometry](https://github.com/geodynamics/Rayleigh): 3-D convection code designed for the study of dynamo behavior in spherical geometry. It evolves the incompressible and anelastic MHD equations in spherical geometry using a pseudo-spectral approach. 

[SFEMaNS](https://github.com/jean-luc-guermond/SFEMaNS): code to solve the MHD equations in axi-symmetric domains, by Jean-Luc Guermond et al.

[TM](https://github.com/victowne/TM): full MHD code used for simulating the tearing mode instability in slab geometry, by victowne


### Educational and Simple Solvers

[2DHydro](https://github.com/sudarshanphy/2DHydro): solve 2D Euler equations for simple systems and create videos of the simulations with Python, by Sudarshan Neopane. [Wave_2D_MPI_HDF5](https://github.com/sudarshanphy/Wave_2D_MPI_HDF5) solves the wave equation with a source term in 2D, using the finite difference method in parallel, with output written in hdf5 format.

[4A2_CFD](https://github.com/fancliff/4A2_CFD): codes for a course in computational fluid dynamics, by Freddie Ancliff

[CFD](https://github.com/brli3/CFD): basic CFD schemes implemented in Fortran using Finite-Volume and Finite-Difference Methods, by brli3. Sample simulations and figures are provided.

[Couette-Poiseuille-Flow](https://github.com/anand-me/Couette-Poiseuille-Flow): computation of Couette-Poiseuille flow with a mixing-length model of turbulence, by Akshay Anand

[flop](https://github.com/degawa/flop): operator-oriented library for two-dimensional incompressible fluid flow simulation, by Tomohiro Degawa

[Flow81](https://github.com/corygoates/Flow81): basic CFD solvers by corygoates

[Fluid2d](https://github.com/pvthinker/Fluid2d): versatile Python-Fortran CFD code that solves a large class of 2D flows, by Guillaume Roullet et al. It is designed to be used easily by Students learning Fluid Mechanics or Geophysical Fluid Dynamics and by their professors willing to illustrate their course and to organize numerical practicals. 

[incomp3D](https://github.com/hirotori/incomp3D): Incompressible Fluid FLow Solver For Equal-Spaced Rectilinear Mesh, by hirotori

[ISBN9784274224706-fortran](https://github.com/DSCF-1224/ISBN9784274224706-fortran): code from the book [Learning Computational Fluid Dynamics in Python](https://www.ohmsha.co.jp/book/9784274224706/) (2020) by Takazo Fujii and Tomoaki Tachikawa translated by DSCF-1224

[Navier_Stokes_Spectral_Method](https://github.com/Minard-Jules/Navier_Stokes_Spectral_Method): Navier Stokes simulation using the spectral method, visualized with [gtk-fortran](https://github.com/vmagnin/gtk-fortran), by Jules Minard

[NavierStokes-2D-ChannelFlow](https://github.com/MRLintern/NavierStokes-2D-ChannelFlow): 2D Navier-Stokes equation solver, discretized using Finite Differences and solved via the successive over-Relaxation (SOR) method, by Matthew Lintern-Monro

[NTUSTCFDLAB](https://github.com/HSUAN221/NTUSTCFDLAB): code for 3D flow using projection method with FVM, by HSUAN221. Navier Stokes equations are solved for velocity and pressure fields. 

[PixelFlow](https://github.com/nobu-n2002/PixelFlow): deals with incompressible fluids and implements the collocated grid Marker-and-Cell (MAC) method using a regular orthogonal grid. Associated paper: [A novel approach for wall-boundary immersed flow simulation (proposal of modified Navier-Stokes equation)](https://www.jstage.jst.go.jp/article/jfst/18/4/18_2023jfst0034/_article), by Nobuyuki Oshima, Journal of Fluid Science and Technology (2023).

[simple-2d-ns](https://github.com/kevzhong/simple-2d-ns): A "Hello World" for incompressible Navier-Stokes, featuring two-dimensional flow, second-order finite difference, staggered grid, fully-Explicit Euler time integration, fractional-step, pressure-Poisson equation solved via FFTs, uniform grid spacing, and OpenMP acceleration, by kevzhong

[Simple-Fortran-DG](https://github.com/L1ssandra/Simple-Fortran-DG): uses the Discontinuous Galerkin method to solve the 2D Euler Equation with the Isentropic Vortex initial value, by L1ssandra. The author has [Freljord-CFD-arsenal](https://github.com/L1ssandra/Freljord-CFD-arsenal) and other CFD projects with Fortran code.


### CFD Utilities, Data Formats, and Coupling

[CFD Utility Software Library (CFDTOOLS)](https://github.com/nasa/cfdtools): contains nearly 30 numerical analysis libraries and close to 100 utility applications built upon those libraries. These utilities were developed over a rougly fifty year span to support aerospace research and development activities at NASA Ames Research Center (ARC).

[CGNS](https://github.com/CGNS/CGNS): the CFD General Notation System (CGNS) provides a standard for recording and recovering computer data associated with the numerical solution of fluid dynamics equations

[FortranVortexIdentify](https://github.com/RickXie43/FortranVortexIdentify): identifies discrete vortices from the velocity field data, using MPI, which are the result of a [DaVis PIV](https://www.lavision.de/en/products/davis-software/) process, by RickXie43

[interpolate-fields](https://github.com/p-costa/interpolate-fields): interpolates DNS data to a new grid using linear interpolation, by Pedro Costa. It can run and store the interpolated data in a massively-parallel setting using MPI I/O. For now, it assumes two regular Cartesian grids with the file format of CaNS.

[preCICE fortran-module](https://github.com/precice/fortran-module): interface to [preCICE](https://precice.org/), an open-source coupling library for partitioned multi-physics simulations, including, but not restricted to fluid-structure interaction and conjugate heat transfer simulations

[SmartRedis-MPI](https://github.com/soaringxmc/smartredis-mpi): provides subroutines that facilitate communication between Computational Fluid Dynamics (CFD) solvers and Redis databases, by Maochao Xiao et al. Built on top of the SmartRedis library and Message Passing Interface (MPI), this library simplifies the process of storing and retrieving data from Redis databases in parallel computing environments.


### Stability, Adjoint, and Sensitivity Analysis

[Broadcast](https://github.com/onera/Broadcast): discretises the compressible Navier-Stokes equations and then extracts the linearised N-derivative operators through Algorithmic Differentiation (AD), providing a toolbox for laminar flow dynamics. Associated paper: [BROADCAST: A high-order compressible CFD toolbox for stability and sensitivity using Algorithmic Differentiation](https://www.sciencedirect.com/science/article/abs/pii/S0010465522002764), by Arthur Poulain et al., Computer Physics Communications, Volume 283, 2023, 108557. 

[cruna-toolkit](https://github.com/cruna-toolkit/public): (aero)acoustic solver that can find, reconstruct, or optimize sound sources with impedance boundary conditions, by Lewis Stein and Mathias Lemke. The solver utilizes adjoint-based optimization techniques and includes the full non-linear Euler and Navier-Stokes equations in a finite-difference time-domain approach.

[LSA_Rayleigh_Fortran](https://github.com/abelokoj/LSA_Rayleigh_Fortran): analysis code and data behind the dissertation "Global Linear Stability Analysis of Capillary-Driven Interfacial Instability: A Jacobian-Free Approach", by Abel Okojunu

[nekStab](https://github.com/nekStab/nekStab): toolbox based on Krylov methods for highly parallel global linear stability analysis of incompressible flow problems for Nek5000, with theoretical framework described in [Krylov Methods for Large-Scale Dynamical Systems: Application in Fluid Dynamics](https://asmedigitalcollection.asme.org/appliedmechanicsreviews/article-abstract/75/3/030802/1156502/Krylov-Methods-for-Large-Scale-Dynamical-Systems), by R. A. S. Frantz, J.-Ch. Loiseau, J.-Ch. Robinet, Appl. Mech. Rev. May 2023, 75(3).

[nuwtun](https://github.com/cpraveen/nuwtun): adjoint code for 1-D and 2-D Euler equations are developed using automatic differentiation tool [Tapenade](http://tapenade.inria.fr:8080/tapenade/index.jsp), by cpraveen. A piecemeal approach is used in which the subroutines in the flow solver are differentiated individually and used in an adjoint iterative solver.


### Free-Surface, Marine, and Environmental Flows

[Nemoh](https://github.com/LHEEA/Nemoh): Boundary Element Methods (BEM) code dedicated to the computation of first order wave loads on offshore structures (added mass, radiation damping, diffraction forces). Typical use is estimation of dynamic response of floating structures or performance assessment of wave energy converters.

[Non-HydrostaticWave Model (NHWAVE)](https://github.com/MartinHu1997/NHWAVE): three-dimensional shock-capturing model which solves the incompressible Navier-Stokes equations in terrain and surface-following sigma coordinates. The model predicts instantaneous surface elevation and 3D flow field and is capable of resolving coastal wave processes (shoaling, refraction, diffraction, breaking etc.) as well as tsunami wave generation by landslide.

[ParaTC](https://github.com/GongZheng-Justin/ParaTC): high order finite difference solver for simulations of turbidity currents with high parallel efficiency, by Zheng Gong

[shyfem](https://github.com/SHYFEM-model/shyfem): System of HydrodYnamic Finite Element Modules


### Other

[afivo-streamer](https://github.com/MD-CWI/afivo-streamer): code for fluid simulations of streamer discharges, from Multiscale Dynamics - CWI. It is based on the [afivo](https://github.com/MD-CWI/afivo) framework, which provides adaptive mesh refinement (AMR) and a multigrid solver for Poisson's equation.

[CO2GraVISim](https://github.com/ajobutler/CO2GraVISim): reduced physics model of the flow of CO2 injected into a porous reservoir, by ajobutler

[flowmol](https://github.com/edwardsmith999/flowmol): molecular dynamics solver for molecular fluid dynamics simulation, by David Trevelyan and Ed Smith

[HeatFlow](https://github.com/ExeQuantCode/HeatFlow): software package for modelling dynamical heat transport in systems using finite difference methods, by Harry Mclean et al. The software is primarily designed to utilise the Cattaneo method, but the Fourier method can be used instead.

[MUltiScale Simulation Tribology (MUSST)](https://github.com/TRIBO-Pprime/MUSST): implements the finite element method on Reynolds' equation, by Noël Brunetière and Arthur Francisco. It can solve a large variety of problems with standard geometries like sliders, bearings and pockets.
