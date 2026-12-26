## Plasma Physics

* [Gyrokinetics, Turbulence, and Transport](#gyrokinetics-turbulence-and-transport) (6)
* [Particle-in-Cell, Kinetic, and Orbit Codes](#particle-in-cell-kinetic-and-orbit-codes) (7)
* [Equilibrium, MHD, and Stellarator Design](#equilibrium-mhd-and-stellarator-design) (6)
* [Waves, Heating, and Dispersion Relations](#waves-heating-and-dispersion-relations) (7)
* [Edge Plasma and Plasma Chemistry](#edge-plasma-and-plasma-chemistry) (4)
* [Other](#other) (1)

### Gyrokinetics, Turbulence, and Transport

[gacode](https://github.com/gafusion/gacode): collection of serial and HPC turbulence and transport codes, developed by the Theory Group at [General Atomics](https://www.ga.com/magnetic-fusion/) which researches magnetic fusion. An associated paper is [A high-accuracy Eulerian gyrokinetic solver for collisional plasmas](https://www.sciencedirect.com/science/article/abs/pii/S0021999116303400), by Jeff Candy et al., Journal of Computational Physics (2016).

[gkvp](https://github.com/GKV-developers/gkvp): Vlasov simulation code based on delta-f gyrokinetic equations in a local flux-tube geometry. The code has been developed for analyzing plasma turbulence in magnetized plasmas, such as magnetic fusion and magnetosphere.

[Gyrokinetic Advanced Collision Moment Solver (gyacomo)](https://github.com/Antoinehoff/gyacomo): MPI code that solves the nonlinear gyrokinetic Boltzmann equation in the delta-f flux-tube limit with a moment-based approach derived from a Hermite-Laguerre velocity space representation. An associated paper is [Gyrokinetic moment-based simulations of the Dimits shift](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/gyrokinetic-momentbased-simulations-of-the-dimits-shift/8413B588DBE2DAAF5C8AD9D6EE1A1FB1), by A.C.D. Hoffmann et al., <i>Journal of Plasma Physics</i> (2023).

[KiNetic Orbit-averaging SOlver for Stellarators (KNOSOS)](https://github.com/joseluisvelasco/KNOSOS): calculates neoclassical transport in low-collisionality plasmas of three-dimensional magnetic confinement devices by solving the radially local drift-kinetic and quasineutrality equations, by José Luis Velasco. It relies on orbit-averaging to solve the drift-kinetic equation very fast. 

[stella](https://github.com/stellaGK/stella): solves the gyrokinetic-Poisson system of equations in the local limit using an operator-split, implicit-explicit numerical scheme, by Denis St-Onge et al. It is capable of evolving electrostatic fluctuations with fully kinetic electrons and an arbitrary number of ion species in general magnetic geometry, including stellarators.

[Stellarator Fokker-Planck Iterative Neoclassical Conservative Solver (SFINCS)](https://github.com/landreman/sfincs): computes neoclassical effects in nonaxisymmetric or axisymmetric toroidal plasmas, such as stellarators and tokamaks, by Matt Landreman et al. The code solves a drift-kinetic equation for the distribution function of each species. 


### Particle-in-Cell, Kinetic, and Orbit Codes

[Angular Momentum model Of Relativistic Electron beam transport (AMoRE)](https://github.com/michaeltouati/AMoRE): code parallelized using OpenMP for fast simulations of laser-generated relativistic electron beam transport in solid or dense plasma targets, by Michaël J. Touati. It computes the two first angular moments of the relativistic Vlasov-Fokker-Planck-Belaiev-Budker kinetic equation completed with the Minerbo maximum angular entropy closure and coupled with target Magneto-Hydrodynamic equations considering time scales during which the return current has already set up.

[EDIPIC-2D](https://github.com/PrincetonUniversity/EDIPIC-2D): 2D version of [EDIPIC](https://github.com/PrincetonUniversity/EDIPIC), a particle-in-cell code developed for low temperature plasma applications, by Dmytro Sydorenko et al..

[EPOCH](https://github.com/Warwick-Plasma/epoch): particle-in-cell code for plasma physics simulations. An associated paper is [Contemporary particle-in-cell approach to laser-plasma modelling](https://iopscience.iop.org/article/10.1088/0741-3335/57/11/113001), by T. D. Arber et al., <i>Plasma Physics and Controlled Fusion</i> (2015). Also [Cylindrical EPOCH](https://github.com/Warwick-Plasma/cylindrical_epoch), a version of EPOCH re-written using cylindrical co-ordinates, for quasi-3D laser-plasma simulations.

[Guiding-center ORbit Integration with Local Linearization Approach (GORILLA)](https://github.com/itpplasma/GORILLA): computes guiding-center orbits for charged particles of given mass, charge and energy in toroidal fusion devices with three-dimensional field geometry. This guiding-center orbit code is designed to be used in scientific plasma physics simulations in the field of magnetic confinement fusion.

[HYPIC](https://github.com/DrMYWu/HYPIC): code associated with paper [HYPIC: A fast hybrid EM PIC-MCC code for ion cyclotron resonance energization in cylindrical coordinate system](https://www.sciencedirect.com/science/article/abs/pii/S0010465524001309), by Mingyang Wu et al., <i>Computer Physics Communications</i> (2024)

[KORC](https://github.com/ORNL-Fusion/KORC): Kinetic Orbit Runaway Code, from ORNL-Fusion. [PARVMEC](https://github.com/ORNL-Fusion/PARVMEC) is a 3D Equilibrium solver with nested flux surfaces, [LIBSTELL](https://github.com/ORNL-Fusion/LIBSTELL) is the main stellarator resource library, [DIV3D](https://github.com/ORNL-Fusion/DIV3D) is a field line followning and intersection code, [BOOZ_XFORM](https://github.com/ORNL-Fusion/BOOZ_XFORM) converts VMEC coordinates to Boozer coordinates, [MAKEGRID](https://github.com/ORNL-Fusion/MAKEGRID) precomputes vacuum fields, [V3RFUN](https://github.com/ORNL-Fusion/V3RFUN) computes magnetic diagnostic response functions, [SURFACE](https://github.com/ORNL-Fusion/SURFACE) computes vector potential at wall structures, and [DESCUR](https://github.com/ORNL-Fusion/DESCUR) uses a steepest descent algorithm to find a least squares approximation to an arbitrary 3-d space curve. [BMW](https://github.com/ORNL-Fusion/BMW) is a code for extending fields belond the VMEC domain in a manner that ensures divergence free fields. BMW does a Biot-Savart volume integration of of the equilibrium current density to obtain a continous vector potential everywhere on the mgrid grid. [PoinBabel](https://github.com/ORNL-Fusion/PoinBabel) generates Poincare sections using KORC methods and different field interpolation options. [Stellgap](https://github.com/ORNL-Fusion/Stellgap) calculates the shear Alfven gap structure for 3D configurations (stellarators, RFPs, 3D tokamaks). [AE3D](https://github.com/ORNL-Fusion/AE3D) calculates shear Alfven eigenmodes for 3D configurations (stellarators, RFPs, 3D tokamaks). [PENTA](https://github.com/ORNL-Fusion/PENTA) calculates the neoclassical parallel flows, radial particle and energy fluxes, and the radial electric field for a surface given the plasma profiles (n, T), surface geometry information (from VMEC) and the monoenergetic transport coefficients (from DKES). [p2f](https://github.com/ORNL-Fusion/p2f) computes a particle to distribution function.

[PArticle Numerical Tool for non-Equilibrium Reacting Aerodynamics (PANTERA)](https://github.com/vonkarmaninstitute/pantera-pic-dsmc): software for the simulation of nonequilibrium gas and plasma flows based on the Direct Simulation Monte Carlo and Particle-in-Cell methods, parallelized for distributed memory machines, by Pietro Parodi et al.


### Equilibrium, MHD, and Stellarator Design

[Flexible Optimized Coils Using Space curves (FOCUS)](https://github.com/PrincetonUniversity/FOCUS): nonlinear optimization code for designing 3D coils. Its sibling, FAMUS, can be use to design permanent magnets.

[Galerkin Variational Equilibrium Code (GVEC)](https://github.com/gvec-group/gvec): generates 3D magnetohydrodynamic (MHD) equilibria. An associated paper is [Computing MHD equilibria of stellarators with a flexible coordinate frame](https://iopscience.iop.org/article/10.1088/1361-6587/adba11), by Florian Hindenlang et al., <i>Plasma Physics and Controlled Fusion</i> (2025).

[I2MEX: ideal 2-d Magnetohydrodynamic Equilibrium on Xplasma](https://github.com/PrincetonUniversity/i2mex): by providing a standard equilibrium representation, allows stability codes to obtain metric information from a variety of equilibrium sources. These include GEQDSK (EFIT format), INP1/inp1.cdf (CHEASE), eqdsk.cdf (JSOLVER) as well as TRANSP run data stored on local file system or in the MDSPlus tree.

[milca](https://github.com/itpplasma/milca): research code for plasma equilibrium, stability and kinetic models. Current work prioritizes drift-kinetic and neoclassical transport, plus axisymmetric and three-dimensional MHD equilibria and stability, by Christopher Albert. Current work prioritizes drift-kinetic and neoclassical transport, plus axisymmetric and three-dimensional MHD equilibria and stability.

[SCENE](https://github.com/PlasmaFAIR/SCENE): tokamak equilibrium solver which can generate equilibria in a variety of file formats, from PlasmaFAIR

[STELLOPT](https://github.com/PrincetonUniversity/STELLOPT): stellarator optimization code, from PrincetonUniversity. A stellarator is a plasma device that relies primarily on external magnets to confine a plasma.


### Waves, Heating, and Dispersion Relations

[Advanced LOwer Hybrid Antenna (ALOHA)](https://github.com/jhillairet/ALOHA): coupling code for Lower Hybrid Current Drive antennas facing tokamak magnetized fusion plasma, by Julien Hillairet. This coupling code is based on the linear coupling theory.

[aorsa3d](https://github.com/ORNL-Fusion/aorsa3d): solves for the wave electric field and heating in a 3-D stellerator plasma heated by radio frequency waves using an all orders spectral algorithm, by Naoto Tsujii and David L. Green

[Arbitrary Linear Plasma Solver (ALPS)](https://github.com/danielver02/ALPS): parallelised numerical code that solves the Vlasov-Maxwell dispersion relation in hot (even relativistic) magnetised plasma, associated with paper [ALPS: the Arbitrary Linear Plasma Solver](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/alps-the-arbitrary-linear-plasma-solver/B05A3FFAA8875A37A1BDB128DEB58EA1) by Verscharen, D., Klein, K. G., Chandran, B. D. G., Stevens, M. L., Salem, C. S., and Bale, S. D.: , J. Plasma Phys. (2018)

[New Hampshire Dispersion relation Solver (NHDS)](https://github.com/danielver02/NHDS): solves the linear hot-plasma dispersion relation based on the Vlasov-Maxwell set of equations, by Daniel Verscharen

[Plasma in a Linear Uniform Magnetized Environment (PLUME)](https://github.com/kgklein/PLUME): numerical code that solves the Vlasov-Maxwell dispersion relation in a hot magnetised plasma, by Kristopher Gregory Klein

[Quasilinear Electromagnetic Oscillations (QLEO)](https://github.com/pastfalk/QLEO): code based on the quasilinear kinetic equation which self-consistently describes how a given velocity distribution function of a homogeneous gyrotropic plasma evolves in time in the presence of an unstable spectrum of parallel propagating, electromagnetic linear eigenmodes, by Patrick Astfalk. The implemented formalism is based on the quasilinear kinetic equations given in, e.g., 'Methods in Nonlinear Plasma Theory' by R. C. Davidson (1972).

[RAYS](https://github.com/ORNL-Fusion/RAYS): plasma ray tracing code from ORNL-Fusion. The primary objective is to provide a starting point for discussion of what a modern ray tracing code, built on a green-field site might look like.


### Edge Plasma and Plasma Chemistry

[Onion-Skin Modeling + EIRENE + DIVIMP for edge analysis (OEDGE)](https://github.com/ORNL-Fusion/OEDGE): OEDGE/DIVIMP/LIM plasma edge simulation codes for fusion reactor applications, from ORNL-Fusion

[Reactive Multifluid and Kinetic Transport in 1D (ReMKiT1D)](https://github.com/ukaea/ReMKiT1D): framework for building 1D multi-fluid models of the tokamak Scrape-Off Layer with support for kinetic electron effects and collisional-radiative modelling, by Stefan Mijin and Alfie Adhemar

[UEDGE](https://github.com/LLNL/UEDGE): 2D time-dependent fluid simulation code of plasma and neutrals in magnetic fusion devices, from Lawrence Livermore National Laboratory

[Zero-Dimensional Plasma Kinetics solver (ZDPlaskin)](https://github.com/Hemadityamalla/ZDPlaskin): module designed to follow the time evolution of the species densities and gas temperature in a non-thermal plasma with an arbitrarily complex chemistry


### Other

[bia_3d_gpu](https://github.com/shun-ichi-oikawa/bia_3d_gpu): accelerates three-dimensional N-body simulations by decomposing pairwise interactions into analytical two-body Keplerian/Coulomb orbits (ALG: ellipse, parabola, hyperbola) or adaptive 6-stage, 5th-order Runge–Kutta–Fehlberg (RKF) integrations [Fehlberg, 1969] on NVIDIA GPUs in strict FP64 precision, by shun-ichi-oikawa
