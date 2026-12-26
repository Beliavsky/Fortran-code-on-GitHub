## Quantum Chemistry and Electronic Structure

* [Plane-Wave and Solid-State DFT Codes](#plane-wave-and-solid-state-dft-codes) (21)
* [Molecular Quantum Chemistry Packages](#molecular-quantum-chemistry-packages) (8)
* [Hartree-Fock, Integrals, and Teaching Codes](#hartree-fock-integrals-and-teaching-codes) (10)
* [Correlated Wavefunction Methods](#correlated-wavefunction-methods) (8)
* [Quantum Monte Carlo](#quantum-monte-carlo) (5)
* [GW, Many-Body Perturbation Theory, and Spectroscopy](#gw-many-body-perturbation-theory-and-spectroscopy) (7)
* [DMFT and Quantum Impurity Solvers](#dmft-and-quantum-impurity-solvers) (5)
* [Tight-Binding and Semiempirical Methods](#tight-binding-and-semiempirical-methods) (11)
* [Interatomic and Machine-Learning Potentials](#interatomic-and-machine-learning-potentials) (7)
* [Atomic Structure and Relativistic Methods](#atomic-structure-and-relativistic-methods) (9)
* [Post-Processing, Analysis, and Interfaces](#post-processing-analysis-and-interfaces) (22)
* [Wannier Functions and Brillouin-Zone Tools](#wannier-functions-and-brillouin-zone-tools) (4)
* [Solvation, Embedding, and Dispersion Corrections](#solvation-embedding-and-dispersion-corrections) (7)
* [Electronic Structure Libraries and Solvers](#electronic-structure-libraries-and-solvers) (4)
* [Chemical Dynamics, Kinetics, and Molecular Spectra](#chemical-dynamics-kinetics-and-molecular-spectra) (9)
* [Other](#other) (3)

### Plane-Wave and Solid-State DFT Codes

[abinit](https://github.com/abinit/abinit): atomic-scale simulation software suite

[amdkiit](https://github.com/AMDKIIT/amdkiit): density functional theory program package based on plane-wave basis sets for performing ab initio molecular dynamics at higher rungs of density functionals, by Paramita Ghosh et al.

[CONQUEST](https://github.com/OrderN/CONQUEST-release): density functional theory (DFT) code designed for large-scale calculations, with excellent parallelisation, by David Bowler et al. It gives a consistent, exact diagonalisation approach for systems from 1 to 10,000+ atoms, and brings the possibility of linear scaling calculations on over 1,000,000 atoms.

[cp2k](https://github.com/cp2k/cp2k): quantum chemistry and solid state physics software package that can perform atomistic simulations of solid state, liquid, molecular, periodic, material, crystal, and biological systems

[exciting](https://github.com/exciting/exciting): all-electron full-potential computer package for first-principles calculations, based on (linearized) augmented planewave + local orbital [(L)APW+lo] methods, by Stephan Sagmeister. This family of basis sets is known as the most precise numerical scheme to solve the Kohn-Sham equations of density-functional theory (DFT), reaching up to micro-Hartree precision.

[Full-potential Linearized Augmented Plane Wave code (FLEUR)](https://github.com/JuDFTteam/FLEUR): FLAPW (full-potential linearized augmented planewave) code, based on density-functional theory, from JuDFTteam. The FLAPW-Method is an all-electron method which within density functional theory is universally applicable to all atoms of the periodic table and to systems with compact as well as open structures.

[Hefei Order-N Packages for Ab initio Simulations (HONPAS)](https://github.com/xmqin/HONPAS): ab-initio electronic structure calculation software package for linear scaling first-principles density functional theory (DFT) calculations of large-scale systems with standard norm-conserving pseudopotentials and numerical atomic orbitals (NAOs) under the periodic boundary conditions, by xmqin

[JuKKR](https://github.com/JuDFTteam/JuKKR): full-potential Korringa-Kohn-Rostoker Green function code, by Philipp Rüßmann et al. The most important features of the Jülich KKR codes include the possibility to perform relativistic calculations, predict scattering effects, and treat finite-sized clusters or very large systems.

[MuST](https://github.com/mstsuite/MuST): Multiple Scattering Theory code for first principles calculations, from mstsuite. Ab initio electronic structure calculation software package, with petascale and beyond computing capability, for the first principles study of quantum phenomena in disordered materials.

[Orthogonalized Linear Combination of Atomic Orbitals (olcao)](https://github.com/UMKC-CPG/olcao): all-electron density functional theory (DFT) based method that uses local atomic orbitals in the basis expansion, associated with book [Electronic Structure Methods for Complex Materials: The orthogonalized linear combination of atomic orbitals](https://academic.oup.com/book/34699), by Wai-Yim Ching, Paul Rulis, Oxford University Press (2012)

[Plane Wave Density Functional Theory (PWDFT)](https://github.com/ebylaska/PWDFT): PW-DFT development for [NWChemEx](https://www.exascaleproject.org/research-project/nwchemex/), by Eric Bylaska et al.

[pseudopotential](https://github.com/jlm785/pseudopotential): modernized atomic configuration and pseudopotential generation code, associated with the paper [Efficient pseudopotentials for plane-wave calculations](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.43.1993), by Norm Troullier and José Luís Martins, <i>Physical Review B</i> (1991). Also [cpw2000](https://github.com/jlm785/cpw2000), a density functional theory pseudopotential plane-wave code.

[Pseudopotential Algorithm of Real-Space Electronic Structure Calculation (PARSEC)](https://github.com/PARSEC-real-space-code/PARSEC): solves the Kohn-Sham equations by expressing electron wave-functions directly in real space, without the use of explicit basis sets, by Anil Damle and Zhao Tang. An associated paper is [Numerical methods for electronic structure calculations of materials](https://epubs.siam.org/doi/abs/10.1137/060651653), by Y. Saad et al., SIAM Review (2010).

[q-e](https://github.com/QEF/q-e): Quantum ESPRESSO suite of codes (ESPRESSO: opEn-Source Package for Research in Electronic Structure, Simulation, and Optimization)

[qe-gipaw](https://github.com/dceresoli/qe-gipaw): GIPAW code for Quantum-Espresso, by dceresoli

[qe-gpu](https://github.com/fspiga/qe-gpu): GPU-accelerated Quantum ESPRESSO using CUDA Fortran, by Filippo Spiga

[rslmtoasa](https://github.com/rslmtoasa/rslmtoasa): ab initio code based on Linear Muffin-tin Orbitals within the Atomic Sphere Approximation. Instead of solving the eigenvalue problem by diagonalization, RS-LMTO-ASA uses the recursion method (Chebyshev or Haydock) to calculate the local density of states in real-space.

[ShirleyForQE](https://github.com/subhayanrc/ShirleyForQE): distribution of the Quantum ESPRESSO suite of codes (ESPRESSO: opEn-Source Package for Research in Electronic Structure, Simulation, and Optimization).

[SHRED](https://github.com/lanl/SHRED): density functional theory for extreme conditions, by Alexander J. White and Ondrej Certik. It is designed to tackle numerically difficult problems for large-scale disordered systems and/or high-temperature (dense plasmas) calculations. 

[Superconducting-Toolkit (sctk)](https://github.com/mitsuaki1987/sctk): first-principles program package based on density functional theory for superconductors (SCDFT), associated with the paper [Benchmark of density functional theory for superconductors in elemental materials](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.101.134511), by Mitsuaki Kawamura et al., <i>Physical Review B</i> (2020).

[thunder-master](https://github.com/thunder-dft/thunder-master): code for the packages used in the FIREBALL suite of programs. An associated paper is [A web-deployed interface for performing ab initio molecular dynamics, optimization, and electronic structure in Fireball](https://www.sciencedirect.com/science/article/abs/pii/S0010465508003354), by J. Brandon Keith et al., Computer Physics Communications (2009).


### Molecular Quantum Chemistry Packages

[FLOSIC2020](https://github.com/FLOSIC/PublicRelease_2020): performs self-interaction corrected (SIC) density functional approximation calculations, by Duyen Nguyen et al. Fermi Löwdin orbital implementation of Perdew-Zunger SIC scheme is used in the software.

[metalquicha](https://github.com/JorgeG94/metalquicha): quantum chemistry backend with a focus on using the [pic](https://github.com/JorgeG94/pic) library and its derivatives: [pic-mpi](https://github.com/JorgeG94/pic-mpi) and [pic-blas](https://github.com/JorgeG94/pic-blas) which are Fortran-based implementations of commonly used routines such as sorting algorithms, array handling, strings, loggers, timers, etc., by Jorge Luis Gálvez Vallejo

[NWChem](https://github.com/nwchemgit/nwchem): Open Source High-Performance Computational Chemistry

[Open Quantum Platform (OpenQP)](https://github.com/Open-Quantum-Platform/openqp): quantum chemical platform featuring cutting-edge capabilities like [Mixed-Reference Spin-Flip (MRSF)-TDDFT](https://pubs.acs.org/doi/10.1021/acs.jpclett.3c02296), by Cheol Ho Choi et al.

[openLOWDIN](https://github.com/efposadac/openLOWDIN): quantum chemistry code designed to perform calculations on multi-species systems using the MultiComponent Molecular Orbital method. Associated paper: R. Flores-Moreno et al., [LOWDIN: The any particle molecular orbital code](https://onlinelibrary.wiley.com/doi/10.1002/qua.24500). Int. J. Quantum Chem. (2014).

[OpenMolcas](https://github.com/Molcas/OpenMolcas): quantum chemistry software package developed by scientists and intended to be used by scientists. It includes programs to apply many different electronic structure methods to chemical systems, but its key feature is the multiconfigurational approach, with methods like CASSCF and CASPT2.

[polymer](https://github.com/sohirata/polymer): Gaussian-basis-set ab initio molecular-orbital and density-functional methods for molecules and crystals of one-, two-, or three-dimensional periodicity, by So Hirata

[smash](https://github.com/cmsi/smash): Massively parallel software for quantum chemistry calculations, from cmsi


### Hartree-Fock, Integrals, and Teaching Codes

[A Fortran Electronic Structure Programme (AFESP)](https://github.com/brianz98/A-Fortran-Electronic-Structure-Programme): project based on the [Crawford Group's C++ Programming Tutorial in Chemistry](https://github.com/CrawfordGroup/ProgrammingProjects), but written in Fortran, by Kirk Pearce et al. The end goal of this project will be performing HF, MP2, CCSD, and CCSD(T), as per the original tutorial, but with additional support for multicore processors (modern CPUs, GPUs).

[ffr-LFDFT](https://github.com/f-fathurrahman/ffr-LFDFT): solves electronic structure problems based on density functional theory (DFT) and Kohn-Sham equations using Lagrange basis functions, by Fadjar Fathurrahman

[ffr-PWDFT](https://github.com/f-fathurrahman/ffr-PWDFT): poor man's program in simple Fortran 90 to carry out electronic structure calculations based on plane wave basis set and pseudopotential, by Fadjar Fathurrahman

[gammcor-integrals](https://github.com/modrzejewski/gammcor-integrals): molecular integrals library by Marcin Modrzejewski and Michał Hapka for the Gammcor code

[hartree-fock](https://github.com/lukaswittmann/hartree-fock): simple implementation of the Hartree-Fock algorithm, by Lukas Wittmann. STO-nG basis sets are used, which are generated from Slater exponents given in the input file. Some parts like the input reader and straightforward functions were taken from Marvin Friede's [hartree-fock](https://github.com/marvinfriede/hartree-fock) implementation. 

[HF-INTEGRALS](https://github.com/CloudChemScientific/HF-INTEGRALS): integration of Gaussian Type Orbitals (GTO) for Hartree-Fock Calculation, using co-arrays, from CloudChemScientific. The integral package was originally obtained from [NWChem](https://github.com/nwchemgit/nwchem)

[hfsolver](https://github.com/certik/hfsolver): Hartree Fock solver by certik

[HFSzaboOstlund](https://github.com/JorgeG94/HFSzaboOstlund): Hartree-Fock program as shown by Szabo and Ostlund in their book [Modern Quantum Chemistry](https://store.doverpublications.com/0486691861.html)

[qc2-teaching](https://github.com/grimme-lab/qc2-teaching): resources used for teaching the course quantum chemistry 2 (WP4) at the university of Bonn, including Fortran and Linux tutorials, from grimme-lab

[terco](https://github.com/JorgeG94/terco): do-concurrent-driven electron repulsion integral (ERI) evaluation library for GPUs, by Jorge Luis Gálvez Vallejo


### Correlated Wavefunction Methods

[beyond-rpa](https://github.com/modrzejewski/beyond-rpa): correlated, nonperturbative electronic structure calculations based on diagrammatic techniques: the random-phase approximation and related higher-level theories. An associated paper is [Random Phase Approximation Applied to Many-Body Noncovalent Systems](https://pubs.acs.org/doi/abs/10.1021/acs.jctc.9b00979), by Marcin Modrzejewski et al., Journal of Chemical Theory and Computation (2019).

[cct3](https://github.com/piecuch-group/cct3): plugin to [PSI4](https://psicode.org/) capable of executing a number of closed- and open-shell coupled-cluster (CC) calculations with up to triply excited (T3) clusters, by J. Emiliano Deustua et al.

[GAMMCOR](https://github.com/pernalk/GAMMCOR): [electron correlation and molecular interaction calculations](https://trex-coe.eu/sites/default/files/Webinar_Feb2023/TREX%20Code%20-%20GAMMCOR_Kasia%20Pernal.pdf), by K. Pernal et al.

[General Contraction Code (GeCCo-public)](https://github.com/ak-ustutt/GeCCo-public): implements the internally contracted multireference theory, by Andreas Koehn et al. In addition, it also provides arbitrary order coupled-cluster calculations (for closed-shell cases) and explicitly correlated methods.

[Quantum Package 2.2](https://github.com/QuantumPackage/qp2): programming environment for quantum chemistry specially designed for wave function methods. Its main goal is the development of determinant-driven selected configuration interaction (sCI) methods and multi-reference second-order perturbation theory (PT2).

[RUQT](https://github.com/HoyLab-Rowan/RUQT): performs Landauer NEGF calculations using advanced electronic structure methods particularly parametric 2-RDM (NEGF-RDM) and multi-configuration pair density functional theory (NEGF-PDFT), from HoyLab-Rowan

[standalone_noft](https://github.com/marm314/standalone_noft): stand-alone version of the [DoNOF](https://github.com/marm314/standalone_noft) code for running Reduced Density Matrix Functional Theory (RDMFT) and Natural Orbital Functional Theory (NOFT) calculations, by M. Rodriguez-Mayorga

[VALENCE](https://github.com/VALENCE-software/VALENCE): Massively Parallel Implementation of Variational Subspace Valence Bond, by Graham D. Fletcher et al.


### Quantum Monte Carlo

[Atoms and Molecules with Quantum Monte Carlo (Amolqc)](https://github.com/luechow-group/Amolqc): electronic structure calculations with quantum Monte Carlo (QMC), from Lüchow Group. The code features strong multideterminant and optimization capabilities.

[Cornell-Holland Ab-initio Materials Package (CHAMP)](https://github.com/QMC-Cornell/CHAMP): quantum Monte Carlo suite of programs for electronic structure calculations on a variety of systems (atoms, molecules, clusters, solids and nanostructures) principally by Cyrus Umrigar, Claudia Filippi, Julien Toulouse et al.

[HANDE](https://github.com/hande-qmc/hande): efficient, highly parallel code for stochastic quantum chemistry. It can be used both as a standalone program or (optionally) as a library from an existing quantum chemistry code.

[NECI](https://github.com/ghb24/NECI_STABLE): implements the Full Configuration Interaction Quantum Monte Carlo (FCIQMC) algorithm, a method based on a stochastic application of the Hamiltonian matrix on a sparse sampling of the wave function. The program utilizes a very powerful parallelization and scales efficiently to more than 24 000 central processing unit cores.

[turborvb](https://github.com/sissaschool/turborvb): package for ab initio Quantum Monte Carlo (QMC) simulations of both molecular and bulk electronic systems, originally developed by Sandro Sorella and Michele Casula


### GW, Many-Body Perturbation Theory, and Spectroscopy

[ecalj — a package for the first-principles electronic structure calculations](https://github.com/tkotani/ecalj): quasiparticle self-consistent GW method in the PMT method (LAPW+LMTO+Lo), by tkotani and nim-hrkn

[feff10](https://github.com/times-software/feff10): ab initio multiple-scattering code for calculations of excitation spectra and electronic structure, from times-software. It is based on a real space Green's function approach that includes a screened core-hole, inelastic losses and self-energy shifts, and Debye-Waller factors.

[molgw](https://github.com/bruneval/molgw): accurate many-body perturbation theory calculations of the electronic structure of molecules, by bruneval

[NanoGW](https://github.com/PARSEC-real-space-code/NanoGW): implements a Lanczos-based method to accelerate full-frequency GW calculations. Associated paper: [Optical excitations in organic molecules, clusters, and defects studied by first-principles Green's function methods](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.73.205334), by Murilo L. Tiago and James R. Chelikowsky, Phys. Rev. B (2006).

[QuAcK](https://github.com/pfloos/QuAcK): performs i) various types of GW calculations (G0W0, evGW, qsGW, etc). ii) ensemble DFT calculations (under progress). QuAcK also include a very slow integral package called IntPak which does compute many types of different integrals. By pfloos.

[Without Empty STates (WEST)](https://github.com/west-code-development/West): massively parallel software for large scale electronic structure calculations within many-body perturbation theory, by Marco Govoni et al.

[Yet Another Many-Body cOde (YAMBO)](https://github.com/yambo-code/yambo): implements Many-Body Perturbation Theory (MBPT) methods (such as GW and BSE) and Time-Dependent Density Functional Theory (TDDFT), which allows for accurate prediction of fundamental properties as band gaps of semiconductors, band alignments, defect quasi-particle energies, optics and out-of-equilibrium properties of materials, by Davide Sangalli et al.


### DMFT and Quantum Impurity Solvers

[Abinitio DGA](https://github.com/AbinitioDGA/ADGA): implementation of a DGA approach for electronic structure calculations of materials, by Matthias Pickem. It allows the inclusion of non-local correlations beyond DMFT and the calculation of momentum-dependent susceptibilities.

[CDMFT-MOTT-ZEROS](https://github.com/lcrippa/CDMFT-MOTT-ZEROS): Lanczos based solver for the Cluster Dynamical Mean-Field Theory, as used for the numerical calculations in the paper [Mott insulators with boundary zeros](https://www.nature.com/articles/s41467-023-42773-7), by Niklas Wagner et al., Nature Communications (2023)

[EDIpack](https://github.com/QcmPlab/EDIpack): Lanczos-based solver for generic quantum impurity models exploiting distributed memory MPI parallelisation, from QcmPlab. Related is [EDlattice](https://github.com/QcmPlab/EDlattice), a parallel Exact Diagonalization algorithm for interacting electrons on a lattice.

[EDMFTF](https://github.com/ru-ccmt/EDMFTF): code for DFT+Embedded Dynamical Mean Field Theory. An associated paper is [Dynamical mean-field theory within the full-potential methods: Electronic structure of CeIrIn5, CeCoIn5, and CeRhIn5](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.81.195107), by Kristjan Haule et al., Phys. Rev. B (2010).

[Interacting Quantum Impurity Solver Toolkit (iQIST)](https://github.com/huangli712/iQIST): package for studying strongly correlated electron systems, by huangli712 et al. It contains several hybridization expansion continuous-time quantum Monte Carlo impurity solvers and some auxiliary scripts.


### Tight-Binding and Semiempirical Methods

[dftbplus](https://github.com/dftbplus/dftbplus): DFTB+ general package for performing fast atomistic simulations

[DyNaMol](https://github.com/spindynamics/DyNaMol): simulation package for the simulation of magnetic materials developed at the French Alternative Energies and Atomic Energy Commission. DyNaMol is designed to provide a community standard tool for ab initio simulations of magnetic materials with high performance and an easy-to-use interface.

[gfn0](https://github.com/pprcht/gfn0): stand-alone implementation of the GFN0-xTB method, described in preprint [A Robust Non-Self-Consistent Tight-Binding Quantum Chemistry Method for large Molecules](https://chemrxiv.org/engage/chemrxiv/article-details/60c742abbdbb890c7ba3851a) (2019), by Philipp Pracht, Eike Caldeweyher, Sebastian Ehlert, and Stefan Grimme 

[HoneyTools](https://github.com/QcmPlab/HoneyTools) modules by Gabriele Bellomia to easily deal with nontrivial honeycomb structures in real-space: generate the coordinates, compute all the neighbor-shells, get direct access to logical masks for nearest and next-nearest neighbors (nth-order can be easily computed from the shell table), hence readily build tight-binding hamiltonians, or any other lattice quantity requiring real-space geometrical information.

[huckster](https://github.com/clavigne/huckster): extended Huckel theory calculator, by Cyrille Lavigne

[Molecular Orbital PACkage (MOPAC)](https://github.com/openmopac/MOPAC): general-purpose semiempirical molecular orbital package for the study of solid state and molecular structures and reactions.  The semiempirical Hamiltonians MNDO, AM1, PM3, PM6, RM1, MNDO-d, and PM7 are used in the electronic part of the calculation to obtain molecular orbitals, the heat of formation and its derivative with respect to molecular geometry.

[SkProgs](https://github.com/dftbplus/skprogs): generates Slater-Koster files for the Density Functional Based Tight Binding method (DFTB-method), by Bálint Aradi et al.

[STB](https://github.com/MRedies/STB): Simple Tight-binding, by MRedies

[TBKOSTER](https://github.com/spindynamics/TBKOSTER): simulation package for the simulation of magnetic materials developed at the French Alternative Energies and Atomic Energy Commission, designed to provide a community standard tool for ab initio simulations of magnetic materials with high performance and an easy-to-use interface. An associated paper is [Spin dynamics from a constrained magnetic tight-binding model](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.103.235436), by Ramon Cardias et al., <i>Physical Review B</i> (2021).

[Tight-binding parameter FITting package (TBFIT) for Slater-Koster method](https://github.com/Infant83/TBFIT): program for numerical tight-binding parameter fitting mainly based on Slater-Koster scheme and tight-binding calculations for the electronic band structures of given atomic and electronic configurations with a simple input interfaces, by Hyun-Jung Kim. Basically TBFIT fits Slater-Koster parameters including scaling factors to your target first-principles band structure.

[uptight](https://github.com/tiberlab/uptight): versatile empirical tight-binding library. An associated paper is [Transferable tight-binding model for strained group IV and III-V materials and heterostructures](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.94.045311), by Y. Tan et al., <i>Physical Review B</i> (2016)


### Interatomic and Machine-Learning Potentials

[Atomic Energy NETwork (aenet)](https://github.com/atomisticnet/aenet): collection of tools for the construction and application of atomic interaction potentials based on artificial neural networks (ANN), by Nongnuch Artrith and Alexander Urban. The ænet code allows the accurate interpolation of structural energies, e.g., from electronic structure calculations, using ANNs. [ænet-PyTorch](https://github.com/atomisticnet/aenet-PyTorch) is an extension of that code to allow GPU-support for the training process of ænet, substituting the train.x training step.

[atomistica](https://github.com/Atomistica/atomistica): library of interatomic potentials, including empirical potentials and non-orthogonal tight-binding. It is designed to be plugged into different simulation environments.

[Behler-Parrinello neural NETwork potential (BPNET)](https://github.com/cometscome/BPNET): implementation of machine learning potential construction, using modern Fortran for high-performance computation and Julia (under development) for flexible model training, by Yuki Nagai

[OneDMin](https://github.com/Auto-Mech/OneDMin): calculates Lennard-Jones interaction parameters from intermolecular potentials via 1D minimizations. An associated paper is [Lennard–Jones parameters for combustion and chemical kinetics modeling from full-dimensional intermolecular potentials](https://www.sciencedirect.com/science/article/abs/pii/S0010218013002988), by Ahren W. Jasper and James A. Miller, <i>Combustion and Flame</i> (2014)

[peslib](https://github.com/SingletC/peslib): Python interface for some of the potential energy surfaces from [POTLIB](https://www.sciencedirect.com/science/article/abs/pii/S0010465523002825)

[QuantumModelLib](https://github.com/lauvergn/QuantumModelLib): enables one to use potentials extracted from the literature, by David Lauvergnat et al. It has the following features: one or several degrees of freedom; one or several electronic states; for each electronic state, the energy, gradient and hessian can be obtained in the diabatic or adiabatic representations

[soap_turbo](https://github.com/libAtoms/soap_turbo): code associated with paper Miguel A. Caro. "Optimizing many-body atomic descriptors for enhanced computational performance of machine learning based interatomic potentials". Phys. Rev. B 100, 024112 (2019).


### Atomic Structure and Relativistic Methods

[b-spline-two-e](https://github.com/edvinolo/b-spline-two-e): computes matrix elements for non-relativistic, two-electron atoms using B-spline orbitals, by Edvin Olofsson

[dirac_caspt2](https://github.com/RQC-HU/dirac_caspt2): performs the second order multi-configuration perturbation calculation using the IVO/CASCI/CASPT2 or IVO/RASCI/RASPT2 method with 1- and 2-electron integrals obtained from the [DIRAC](http://diracprogram.org/doku.php) calculation, by Kohei Noda et al.

[Finite Element Solvers for Atomic Structure Calculations (featom)](https://github.com/atomic-solvers/featom): library implementing accurate and efficient radial Schrödinger and Dirac finite element solvers, by Ondřej Čertík, Rohit Goswami, and Isuru Fernando. The formulation admits general potentials and meshes: uniform, exponential, or other.

[Object Oriented GRASP](https://github.com/cffischer/Object-Oriented-GRASP): general relativistic atomic structure software organized as the processing of objects that is both more readable and manages memory more efficiently, by Charlotte Fischer. Written in Fortran 2008 or later, it relies extensively on parameterized user-defined data types for defining objects and linked lists for managing memory of lists whose size cannot be determined in advance.

[RelEPro](https://github.com/zorkzou/RelEPro): utility program to calculate one-electron properties based on the eXact 2-Component (X2C) all-electron quasi-relativistic Hamiltonian and its local approximations, by Wenli Zou.

[SPHF](https://github.com/cffischer/SPHF): B-spline version of a Hartree-Fock program, by Charlotte Fischer

[Thomas Relativistic Electronic Structure Calculation (TRESC)](https://github.com/Dirac4pi/TRESC): computes the electronic structure of non-periodic system in adiabatic approximation, solving static 2-component DKH2 electronic Hamiltonian of a given molecular, by Liu Kunyu

[WignerD](https://github.com/banana-bred/WignerD): routines to calculate the Wigner D-matrix and d-matrix. An associated paper is [High-precision evaluation of Wigner's (d) matrix by exact diagonalization](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.92.043307), by X. M. Feng et al., <i>Physical Review E</i> (2015).

[x2dhf](https://github.com/susilehtola/x2dhf): finds virtually exact solutions of the Hartree-Fock and density functional theory equations for diatomic molecules and atoms, by Susi Lehtola and Jacek Kobus The lowest energy eigenstates of a given irreducible representation and spin can be obtained.


### Post-Processing, Analysis, and Interfaces

[APOST3D](https://github.com/mgimferrer/APOST3D): chemical concepts from wave function analysis. An associated paper is [Overlap populations, bond orders and valences for 'fuzzy' atoms](https://www.sciencedirect.com/science/article/abs/pii/S0009261403020220), by I. Mayer and P. Salvador, Chemical Physics Letters (2004).

[bands4vasp](https://github.com/QuantumMaterialsModelling/bands4vasp): post processing package for the analysis of unfolded eigenstates in VASP, and much more: band structures, 2D and 3D Fermi surfaces, Fermi vectors and spectral functions, by David Dirnberger and Michele Reticcioli

[bandup](https://github.com/band-unfolding/bandup): Band Unfolding code for Plane-wave based calculations

[cis_nto](https://github.com/marin-sapunar/cis_nto): calculates overlap matrices between sets of wave functions calculated at different geometries, using different atomic basis sets or different electronic structure methods. An associated paper is [Efficient update of determinants for many-electron wave function overlaps](https://www.sciencedirect.com/science/article/abs/pii/S0010465520302459), by P. Alonso-Jordá et al., Comput. Phys. Commun. (2021).

[DAMQT](https://github.com/anmolecule/DAMQT): cross platform GUI-enabled package for fast and efficient analysis of molecular electron density, electrostatic potential, molecular orbitals and much more, by Jaime Fernández Rico et al.

[eXternal OPTimizer for quantum chemistry (XOPT)](https://github.com/hokru/xopt): robust optimizer for quantum chemical and semi-empirical method that is suitable for large and complex molecules, by Holger Kruse

[fold2Bloch](https://github.com/rubel75/fold2Bloch-Wien2k): unfolding of first-principle electronic band structure obtained with WIEN2k DFT-(L)APW code, by Anton Bokhanchuk et al.

[General Quantum Chemistry Properties Grabber (gpg)](https://github.com/lukaswittmann/gpg): obtains a wide range of properties, including molecular geometries, electronic energies, dipole moments, vibrational frequencies, from the output files of popular quantum chemistry software packages, including ORCA, Qchem and Turbomole, by Lukas Wittmann

[Humble Interface for Vasp outputEditing (HIVE4-tools)](https://github.com/DannyVanpoucke/HIVE4-tools): Post-processing tool-set for ab-intio calculations obtained with [VASP](https://www.vasp.at/), by Danny Vanpoucke

[libconeangle](https://github.com/kjelljorner/libconeangle): library for calculating exact ligand cone angles according to the paper Bilbrey, J. A.; Kazez, A. H.; Locklin, J.; Allen, W. D. [Exact Ligand Cone Angles.](https://onlinelibrary.wiley.com/doi/abs/10.1002/jcc.23217) Journal of Computational Chemistry 2013, 34 (14), 1189–1197.

[Molecular Orbital KIT (MOKIT)](https://github.com/1234zou/MOKIT): utilities and modules to transfer MOs among various quantum chemistry software packages, by jxzou. In addition, the automr program in MOKIT can set up and run common multi-reference calculations in a block-box way.

[Multiwfn_compile](https://github.com/liuyujie714/Multiwfn_compile): code associated with paper [A comprehensive electron wavefunction analysis toolbox for chemists, Multiwfn](https://pubs.aip.org/aip/jcp/article-abstract/161/8/082503/3309709/A-comprehensive-electron-wavefunction-analysis), by Tian Lu, <i>Journal of Chemical Physics</i> (2024)

[nio](https://github.com/HratchianGroup/nio): program for carrying out natural ionization orbital analysis, by Hrant P. Hratchian and Andrew Bovill

[Optados](https://github.com/optados-developers/optados): calculates core-electron and low-loss electron energy loss spectra (EELS) and optical spectra along with total-, projected- and joint-density of electronic states (DOS) from single-particle eigenenergies and dipole transition coefficients.

[periodic-io](https://github.com/moritzgubler/periodic-io): library to read and write most of the atomic file formats and convert between formats, by Moritz Gubler. Supported file formats are .ascii, .in (FHI-AIMS), .xyz, .cif, .gen (DFTB), .qe (QUANTUM-ESPRESSO), and .vasp POSCAR (vasp).

[periodic-NBO](https://github.com/jrschmidt2/periodic-NBO): This projection code is capable of representing any plane-wave bands output by VASP into any user specified Gaussian type orbital basis set. Such an AO representation is required for the subsequent NBO analysis. The code is set up to then output all information necessary for periodic NBO analysis using the code of JRS and BDD.

[Quantum chemistry Utility for Benchmark Evaluation (QUBE)](https://github.com/lukaswittmann/qube): extracts energies from the output files of quantum chemistry calculations for large benchmark sets, by Lukas Wittmann. It utilizes reference energies for statistical evaluation and comparison of the results obtained from the benchmark sets.

[qvSZP](https://github.com/grimme-lab/qvSZP): tool for setting up an [ORCA](https://www.faccts.de/orca/) calculation using the atom-in-molecule adaptive q-vSZP basis set. An associated paper is [An atom-in-molecule adaptive polarized valence single-ζ atomic orbital basis for electronic structure calculations Available to Purchase](https://pubs.aip.org/aip/jcp/article-abstract/159/16/164108/2918302/An-atom-in-molecule-adaptive-polarized-valence), by Marcel Müller et al., <i>Journal of Chemical Physics</i> (2023).

[spinProjection](https://github.com/hphratchian/spinProjection): carries out spin-projection for unrestricted Hartree-Fock theory, by Hrant P. Hratchian. Other codes are [spinContaminationChecker](https://github.com/hphratchian/spinContaminationChecker) to carry out spin contamination checks, analysis, and related models and [nio](https://github.com/hphratchian/nio) for Natural Ionization Orbital analysis

[superdyson](https://github.com/MBI-Theory/superdyson): property evaluation for general configuration interaction (CI) expansions, from MBI-Theory. All the quantum chemistry data are taken from GAMESS-US.

[utils4VASP](https://github.com/Trebonius91/utils4VASP): scripts and programs that can be used to set up, manage and evaluate VASP calcuations, by Julien Steffen and Andreas Mölkner. It was initially designed to support calculations of liquid surface catalysts, but the scripts and programs should be general enough to use them for arbitrary VASP calculations of surface or bulk systems.

[WFNSYM](https://github.com/abelcarreras/WFNSYM): calculates continuous symmetry measures (CSM) of the electronic wave function of molecules, by Abel Carreras and ‪Efrem Bernuz


### Wannier Functions and Brillouin-Zone Tools

[bzint](https://github.com/tiberlab/bzint): simple library for the analytic evaluation of integrals of the delta and Heavyside functions in a simplicial tesselation of the Brillouin zone, by Matthias Auf der Maur. An associated paper is "Analytic quadratic integration over the two dimensional Brillouin zone", by G. Wiesenekker et al., <i>J. Phys. C: Solid State Phys.</i> (1988).

[Phonnier](https://github.com/fballestermacia/phonnier): adapts the Wannier Orbital formalism to the calculation of topological propperties of Phonon systems, with emphasis on polar materials, i.e., in the case of LO-TO splitting, by Francesc Ballester

[wannier90](https://github.com/wannier-developers/wannier90): Maximally-Localised Generalised Wannier Functions Code

[WannInt](https://github.com/irukoa/WannInt): library of utilities for Wannier interpolation, meant to serve as a building block for codes that compute the resolution of quantum mechanical operators in the Brillouin zone of a crystal, by Álvaro R. Puente-Uriona


### Solvation, Embedding, and Dispersion Corrections

[ddX](https://github.com/ACoM-Computational-Mathematics/ddX): package for continuum solvation models based on the domain decomposition paradigm. It contains a common interface for the three different methods ddCOSMO, ddPCM and ddLPB for the numerical solution to the COSMO, PCM and LPB solvation models, by mnottoli et al.

[dftd4](https://github.com/dftd4/dftd4): Generally Applicable Atomic-Charge Dependent London Dispersion Correction

[Environ](https://github.com/environ-developers/Environ): computational library aimed at introducing environment effects into atomistic first-principles simulations, in particular for applications in surface science and materials design

[Geometrical Counter-Poise Correction (gcp)](https://github.com/grimme-lab/gcp): an associated paper is [A geometrical correction for the inter- and intra-molecular basis set superposition error in Hartree-Fock and density functional theory calculations for large systems](https://pubs.aip.org/aip/jcp/article-abstract/136/15/154101/941628/A-geometrical-correction-for-the-inter-and-intra), by Holger Kruse and Stefan Grimme, Journal of Chemical Physics (2012)

[OpenMMPol](https://github.com/Molecolab-Pisa/OpenMMPol): library to interface quantum chemical software with atomistic polarizable embedding, by Mattia Bondanza et al. With OpenMMPol any quantum mechanical method that is able to provide the electrostatic potential, field, and field gradient for a given electronic density could be coupled to polarizable embedding with [AMOEBA](https://pubs.acs.org/doi/10.1021/jp910674d) (and other force fields).

[qfitlib](https://github.com/cstein/qfitlib): API intended to be used to fit partial atomic charges to a molecular electrostatic potential (MEP or molecular ESP) that is evaluated on a grid, by Casper Steinmann et al. The charges can be determined using constraints on the total charge and the total permanent dipole moment.

[VASPsol](https://github.com/henniggroup/VASPsol): solvation model for the plane wave density functional theory (DFT) code [VASP](https://www.vasp.at/). An associated paper is [Implicit solvation model for density-functional study of nanocrystal surfaces and reaction pathways](https://pubs.aip.org/aip/jcp/article-abstract/140/8/084106/1003843/Implicit-solvation-model-for-density-functional) by K. Mathew et al., J. Chem. Phys. (2014). A currently developed version, also in Fortran, is [VASPsol++](https://github.com/VASPsol/VASPsol).


### Electronic Structure Libraries and Solvers

[ELectronic Structure Infrastructure (elsi)](https://github.com/ElectronicStructureLibrary/elsi-interface): provides and enhances scalable, open-source software library solutions for electronic structure calculations in materials science, condensed matter physics, chemistry, and many other fields. ELSI focuses on methods that solve or circumvent eigenvalue problems in electronic structure theory. The ELSI infrastructure should also be useful for other challenging eigenvalue problems.

[Merced Quantum Chemistry Package (mqcPack)](https://github.com/MQCPack/mqcPack): objects and procedures to streamline develoments of quantum chemical methodologies, by Lee M. Thompson et al. MQC is built using object-orientated Fortran

[omm-bundle](https://github.com/ElectronicStructureLibrary/omm-bundle): library implementing the orbital minimization method for solving the Kohn-Sham equation as a generalized eigenvalue problem, by Fabiano Corsetti et al.

[PROGRESS](https://github.com/lanl/qmd-progress): Parallel, Rapid O(N) and Graph-based Recursive Electronic Structure Solver, from lanl


### Chemical Dynamics, Kinetics, and Molecular Spectra

[BDD](https://github.com/schuurman-group/BDD): tools for the construction of vibronic coupling Hamiltonians using block diagonalisation diabatisation, by
schuurman-group. Also [General Reference Configuration Interaction package (GRACI)](https://github.com/schuurman-group/graci), [chebytools](https://github.com/schuurman-group/chebytools) for spectrum simulation using Chebyshev order-domain autocorrelation functions, and [csf2det](https://github.com/schuurman-group/csf2det), a program to convert configuration interaction (CI) wavefunctions in configuration state function (CSF) to determinant basis.

[bsprvse](https://github.com/banana-bred/bsprvse): solves the (ro)vibrational Schödinger Equation with a basis of B-splines, optionally with a complex absorbing potential, by banana-bred

[Dissociative Recombination and Photo-Ionization (DRIP)](https://github.com/banana-bred/DRIP): code used to study dissociative recombination, but the framework upon which it is based allows for the calculation of RVE/PI cross sections and reaction rate coefficients, by banana-bred

[Electronic Structure to k(T,P) (EStokTP)](https://github.com/EStokTP/EStokTP): generates rate constants relying on calls to external codes to perform electronic structure calculations and master equation simulations, by Carlo Cavallotti et al.

[FretLab](https://github.com/pgrobasillobre/FretLab): high-performance computational tool designed to compute electronic energy transfer (EET) rates, by Pablo Grobas Illobre

[H2-PolarizabilityMatrixElements](https://github.com/ankit7540/H2-PolarizabilityMatrixElements): Fortran and Python code associated with paper "Polarizability tensor invariants of H2, HD, and D2", by Raj, A., Hamaguchi, H., and Witek, H. A., Journal of Chemical Physics 148, 104308 (2018)

[LBNL-AMO-MCTDHF](https://github.com/LBNL-AMO-MCTDHF/V1): suite of codes for Multiconfiguration Time-Dependent Hartree-Fock applied to ultrafast laser dynamics of atoms and molecules. It calculates nonadiabatic electronic and nuclear wave functions for the nonrelativistic Schrödinger equation.

[nonadiabatic statistical theory (NAST) package](https://github.com/svarganov/NAST): predicts kinetics of spin-dependent processes, including intersystem crossings, spin-forbidden reactions, and spin crossovers, by Sergey Varganov. The NAST package can calculate the probabilities and rates of transitions between the electronic states of different spin multiplicities. 

[peacemaker](https://github.com/awvwgk/peacemaker): quantum cluster equilibrium theory for applying statistical mechanics to quantum-chemically optimized clusters, forked by Sebastian Ehlert


### Other

[EMPM_MPI](https://github.com/knappf/EMPM_MPI): codes for TDA, 2 and 3 -phonon diagonalization of nuclear Hamiltonian within Equation-of-motion Phonon Method, by knappf

[EMPM_MPI_NO](https://github.com/knappf/EMPM_MPI_NO): codes for TDA, 2 and 3 -phonon diagonalization of nuclear Hamiltonian within Equation-of-motion Phonon Method, by knappf. Natural orbital basis version.

[pynfam](https://github.com/mld1812/pynfam): Python package by mld1812 with functions, classes, and methods for running large-scale beta decay calculations with the Fortran codes [HFBTHO](https://www.fuw.edu.pl/~dobaczew/hfbtho16w/hfbtho16w.html) (Hartree-Fock-Bogoliubov using The Transformed Harmonic Oscillator Basis) and pnfam
