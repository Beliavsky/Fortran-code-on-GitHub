## Molecular Dynamics

* [General-Purpose MD Packages](#general-purpose-md-packages) (5)
* [Ab Initio, Path Integral, and Nonadiabatic MD](#ab-initio-path-integral-and-nonadiabatic-md) (5)
* [Force Fields and Potential Energy Surfaces](#force-fields-and-potential-energy-surfaces) (5)
* [System Building and Analysis Tools](#system-building-and-analysis-tools) (4)
* [Specialized and Teaching Simulations](#specialized-and-teaching-simulations) (9)

### General-Purpose MD Packages

[Caracal](https://github.com/Trebonius91/Caracal): enables a wide variety of molecular dynamics applications. Associated paper: [Caracal: A Versatile Ring Polymer Molecular Dynamics Simulation Package](https://pubs.acs.org/doi/10.1021/acs.jctc.3c00568), by Julien Steffen, J. Chem. Theory Comput. 2023

[dl-poly](https://github.com/ccp5UK/dl-poly): general-purpose classical molecular dynamics (MD) simulation software developed at Daresbury Laboratory since 1992. Over the years has been transformed from a replicated memory code to a distributed memory one. 

[EmDee](https://github.com/atoms-ufrj/EmDee): platform to test simulation methods that involve the mechanics of many atoms, such as different thermostats and barostats, hybrid Monte Carlo algorithms, etc, from atoms-ufrj

[j_presto](https://github.com/jikebe-AIST/j_presto): program suite that compiles subprograms for preparing input files and executing molecular dynamics (MD) simulations, specifically for biomolecules such as proteins, by Jinzen Ikebe. This suite features the original computational method, Adaptive Lambda Square Dynamics (ALSD) simulation, which enables comprehensive conformational sampling by enhancing conformational changes in specific regions of the molecule.

[RXMD](https://github.com/USCCACS/RXMD): simulates large-scale Reactive Force Field molecular dynamics (MD) simulations on from commodity laptops to high-end supercomputing platforms, from USCCACS. rxmd has been used in a various class of material studies, such as shock-induced chemical reactions, stress corrosion cracking, underwater bubble collapse, fracture of self-healing ceramics and oxidation of nanoparticles.


### Ab Initio, Path Integral, and Nonadiabatic MD

[ABIN](https://github.com/PHOTOX/ABIN): performs ab initio molecular dynamics, by Daniel Hollas et al. It was designed specifically to deal with quantum nuclear effects.

[Hefei-NAMD](https://github.com/QijingZheng/Hefei-NAMD): ab-initio nonadiabatic molecular dynamics program, by QijingZheng and WeibinChu

[Non-adiabatic EXcited-state Molecular Dynamics (NEXMD)](https://github.com/lanl/NEXMD): command-line program to understand the non-radiative relaxation of a main-block molecule with 100s of atoms and 10s of relevant excited states on the picosecond time scale after a vertical photoexcitation, by Walter Malone et al.

[PIMDkk](https://github.com/kuwahatakazuaki/PIMDkk): Path Integral Molecular Dynamics program by kuwahatakazuaki. Also [PIMDanalysis2](https://github.com/kuwahatakazuaki/PIMDanalysis2) to analyze the results of PIMD simulations.

[QXMD](https://github.com/USCCACS/QXMD): scalable, parallel program for Quantum Molecular Dynamics simulations with various eXtensions, from USCCACS. Its simulation engine is based on (time-dependent) density functional theory using pseudopotentials and plane-wave basis, while extensions include nonadiabatic electron-nuclei dynamics and multiscale shock technique.


### Force Fields and Potential Energy Surfaces

[AUTOSURF-v1.3](https://github.com/autosurf/AUTOSURF-v1.3): suite of codes for the automated construction of potential energy surfaces (PES) for van der Waals systems. The fitting algorithms implemented in the code are based on the L-IMLS methodology, and have many advanced features such as options for data-point placement, flexibility to include gradients in the fit, iterative refinement, and symmetry recognition.

[DeePMD-kit-Fortran-Cpp-interface](https://github.com/robinzyb/DeePMD-kit-Fortran-Cpp-interface): Fortran interface by Yongbin Zhuang and Futaki Haduki to [DeePMD-kit](https://github.com/deepmodeling/deepmd-kit), a package written in Python and C++, designed to minimize the effort required to build deep learning-based model of interatomic potential energy and force field and to perform molecular dynamics (MD).

[Empirical Valence Bond - Quantum mechanical derived force field (EVB-QMDFF)](https://github.com/Trebonius91/EVB-QMDFF): Ring Polymer Molecular Dynamics (RPMD) and rate constant calculations on black-box potential energy surfaces, by Julien Steffen

[QUIP](https://github.com/libAtoms/QUIP): collection of software tools to carry out molecular dynamics simulations, from libAtoms. It implements a variety of interatomic potentials and tight binding quantum mechanics, and is also able to call external packages, and serve as plugins to other software such as LAMMPS, CP2K and also the python framework ASE.

[Reactive_PB_NN_MD](https://github.com/jmcdaniel43/Reactive_PB_NN_MD): reactive molecular dynamics code based on PB-NN potentials, in which neural networks are utilized in the off-diagonal elements of the Hamiltonian to mediate the chemical reactions, by Sam Delmerico et al. This code uses a custom update algorithm to calculate PME forces for the diabatic states in the Hamiltonian matrix.


### System Building and Analysis Tools

[kg4vasp](https://github.com/conodipaola/kg4vasp): Kubo-Greenwood for transport properties from First Principle Molecular Dynamics with VASP, by conodipaola

[Packmol](https://github.com/m3g/packmol): creates an initial point for molecular dynamics simulations by packing molecules in defined regions of space, from Martinez Molecular Modeling Group. The packing guarantees that short range repulsive interactions do not disrupt the simulations.

[Playmol](https://github.com/atoms-ufrj/playmol): software for building molecular models, by ‪Charlles Abreu‬ et al. Molecules are created with simple scripts consisting of a small set of commands, molecular topology arises naturally when atoms are connected (automatic detection of angles and dihedrals), integration with Packmol provides a way of creating complex molecular systems, and generation of LAMMPS and OpenMM files provides a way of performing efficient MD simulations.

[Structure_factor_FFT](https://github.com/jmcdaniel43/Structure_factor_FFT): computes structure factors using the particle mesh Ewald approach, by Jesse Gatten McDaniel. Either the electron density structure factor can be computed for X-ray scattering (uses form factors), or the total charge density can be computed (uses input force field charges) to evaluate sum rules


### Specialized and Teaching Simulations

[examples from "Computer Simulation of Liquids"](https://github.com/Allen-Tildesley/examples): code by Michael P. Allen and Dominic J. Tildesley to accompany book. The programs contain some explanatory comments, and are written, in the main, in Fortran 2003/2008.

[laser_diatom_md](https://github.com/Shikshokio/laser_diatom_md): time-dependent molecular dynamics simulation of a gas of diatomic molecules (several molecular parameters, such as mass, bond length and force parameters may be chosen), by Shikshokio. A related paper is [Dynamics and Hydrodynamics of Molecular Superrotors](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cphc.201600508), by Uri Steinitz et al., <i>ChemPhysChem</i> (2016).

[Molecular-Dynamics-Simulation](https://github.com/itsfuad/Molecular-Dynamics-Simulation): molecular dynamics simulation program for simulating Lennard-Jones particles, with Python-based analysis tools, by Fuad Hasan

[Phonon-Inspired Normal Dynamics of Lattices (PINDOL)](https://github.com/acammarat/pindol): package to performs atom dynamics in the NVE and NVT ensembles, exploiting the Normal Dynamics formalism, allowing to perform ab initio molecular dynamics at the cost of molecular dynamics. An associated paper is [Integrating Newton’s equations of motion in the reciprocal space](https://pubs.aip.org/aip/jcp/article-abstract/161/8/084111/3309613/Integrating-Newton-s-equations-of-motion-in-the), by Antonio Cammarata et al., <i>Journal of Chemical Physics</i> (2024).

[Reactive MultiParticle Collision Dynamics - Molecular Dynamics (RMPCDMD)](https://github.com/pdebuyl-lab/RMPCDMD): code associated with paper [RMPCDMD: Simulations of colloids with coarse-grained hydrodynamics, chemical reactions and external fields](https://openresearchsoftware.metajnl.com/articles/10.5334/jors.142), by Pierre de Buyl et al., <i>Journal of Open Research Software</i> (2017).

[Relativistic and Electromagnetic Molecular Dynamics Simulation for Nanoscale Phenomena](https://github.com/Mtanaka77/Relativistic_Molecular_Dynamics_Simulation): associated paper: M. Tanaka and M. Murakami, [Relativistic and electromagnetic molecular dynamics simulations for a carbon-gold nanotube accelerator](https://www.sciencedirect.com/science/article/abs/pii/S0010465519300906), Computer Physics Communications, 241, 56-63 (2019)

[Reykjavík University Molecular Dynamics code for Electron Emission and Dynamics (RUMDEED)](https://github.com/NanoPhysicsCenter/RUMDEED): molecular dynamics program for simulations of vaccum diodes, by Kristinn Torfason et al.

[SIS](https://github.com/Hori-Lab/SIS): coarse-grained molecular dynamics simulation with the Single-Interaction-Site RNA model, by Naoto Hori et al.

[Strain_CGMD](https://github.com/ieebon/Strain_CGMD): nonlinear bending motion of single walled carbon nanotubes (SWCNT) calculated by molecular dynamics simulation has been depicted using coarse grained molecular dynamics (CGMD), which is modeled as a simple beads system, by Heeyuen Koh et al.
