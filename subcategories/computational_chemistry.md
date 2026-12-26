## Computational Chemistry

* [Molecular Simulation and Monte Carlo](#molecular-simulation-and-monte-carlo) (10)
* [Chemical Kinetics and Reaction Mechanisms](#chemical-kinetics-and-reaction-mechanisms) (4)
* [Thermodynamics, Equations of State, and Phase Equilibria](#thermodynamics-equations-of-state-and-phase-equilibria) (16)
* [Potential Energy Surfaces and Reaction Dynamics](#potential-energy-surfaces-and-reaction-dynamics) (7)
* [Molecular Spectroscopy and Spectrometry](#molecular-spectroscopy-and-spectrometry) (9)
* [Molecular Structure Tools and Analysis](#molecular-structure-tools-and-analysis) (15)
* [Docking and Biomolecular Solvation](#docking-and-biomolecular-solvation) (4)
* [Crystallography and Diffraction](#crystallography-and-diffraction) (4)
* [Electronic Structure Methods](#electronic-structure-methods) (5)
* [Atomic Data](#atomic-data) (2)
* [Other](#other) (6)

### Molecular Simulation and Monte Carlo

[Cassandra](https://github.com/MaginnGroup/Cassandra): Monte Carlo package developed in the Maginn group at the University of Notre Dame to perform atomistic simulations of molecules composed of rings, chains, or both. Cassandra is suited to compute the thermodynamic properties of fluids and phase equilibria.

[ClassyMC](https://github.com/mrnucleation/ClassyMC): General Purpose Object Oriented Molecular Monte Carlo code. Classy is designed to be used for Metropolis Monte Carlo and other similar sampling methods in molecular simulations.

[ewald-summation](https://github.com/Jonas-Finkler/ewald-summation): efficient and easy-to-use implementation of the Ewald summation method, by Jonas-Finkler

[HICOLM: Multi-Methods for Molecules and Condensed Systems](https://github.com/flavianowilliams/HICOLM): molecular modelling of condensed systems. Reference: F. W. Fernandes, HICOLM: High-Performance Platform of Physical Simulations by Using Low Computational Cost Methods. doi: 10.22456/2175-2745.92486.

[Kinetic Monte Carlo of Systems (kmcos)](https://github.com/kmcos/kmcos): lattice based kinetic Monte Carlo with a Python front-end and Fortran back-end, by Max Hoffmann et al.

[local_dielectric_saturation](https://github.com/janneforsman/local_dielectric_saturation): Metropolis Monte-Carlo program to study local dielectric saturation in Restricted Primitive Model electrolytes, by David Ribar and janneforsman. Also [modified_widom](https://github.com/janneforsman/modified_widom) to study the structure and thermodynamics of ionic fluids

[pmflib](https://github.com/kulhanek/pmflib): toolkit for Free Energy Calculations, by kulhanek

[string-amber](https://github.com/kzinovjev/string-amber): adaptive string method implementation in [sander](https://ambermd.org/AmberTools.php) (AmberTools 22.3). Associated paper: [Adaptive Finite Temperature String Method in Collective Variables](https://pubs.acs.org/doi/10.1021/acs.jpca.7b10842), by Kirill Zinovjev and Iñaki Tuñón, J. Phys. Chem. A 2017, 121, 51, 9764–9772 (2017).

[teokem-archeology](https://github.com/mlund/teokem-archeology): Metropolis Monte Carlo simulation of multicomponent electrolyte solutions, by Bo Jönsson et al. Ions are modelled as charged, hard particles using the primitive model of electrolytes.

[tinker](https://github.com/TinkerTools/tinker): Tinker molecular modeling software is a complete and general package for molecular mechanics and dynamics, with some special features for biopolymers.


### Chemical Kinetics and Reaction Mechanisms

[Chemical Mechanism Integrator (Cminor)](https://github.com/rug-l/Cminor): package for the computational simulation of skeletal and detailed chemical kinetic systems derived from atmospheric and combustion chemistry, by Levin Rug and Willi Schimmel

[Chemistry discovery engine (CDE)](https://github.com/ScottHabershon/cde): implements several different calculation types associated with chemical reaction-path analysis, by Joe Gilkes and Scott Habershon

[Kinetic PreProcessor (KPP)](https://github.com/KineticPreProcessor/KPP): tool that assists the computer simulation of chemical kinetic systems, by Adrian Sandu et al. Also [KPP-AR-boxmodel](https://github.com/KineticPreProcessor/KPP-AR-boxmodel), a box-model for a KPP-generated chemistry mechanism using the auto-reduce feature to speed up computation

[rate](https://github.com/acooksy/rate): code for fitting and predicting chemical kinetic data, by Andrew L. Cooksy


### Thermodynamics, Equations of State, and Phase Equilibria

[Aerosol Inorganic-Organic Mixtures Functional groups Activity Coefficients (AIOMFAC)](https://github.com/andizuend/AIOMFAC): thermodynamic group-contribution model to describe non-ideal mixing in liquid solutions

[ecx](https://github.com/MilanSkocic/ecx): library providing formulas for electrochemistry with a C API, by Milan Skocic

[Equilibrate](https://github.com/Nicholaswogan/Equilibrate): chemical equilibrium solver by Nick Wogan which is based on [EasyChem](https://gitlab.com/EliseLei/easychem), which itself is a clone of the NASA CEA tool (described in [Gordon and McBride 1994](https://ntrs.nasa.gov/api/citations/19950013764/downloads/19950013764.pdf))

[fenvelopes](https://github.com/ipqa-research/fenvelopes): calculate phases boundaries of multicomponent systems using Equations of State, currently supporting PT envelopes and PX envelopes with partial three-phase-behaviour, by Federico E. Benelli

[forsus](https://github.com/ipqa-research/forsus): provides a simple API to read json files containing pure component information, which can be used in other projects, by José Antonio Scilipoti

[FREZCHEM](https://github.com/MarcNeveu/frezchem): includes chloride, bromide, perchlorate, nitrate, sulfate, and bicarbonate-carbonate salts, strong acid chemistry, ferrous and ferric iron chemistry, aluminum and silicon chemistries, ammonia and ammonium chemistries, methane, ethane, and propane chemistries, and gas hydrate chemistry, by Giles Marion. This version includes both temperature and pressure dependencies.

[gibbs2](https://github.com/aoterodelaroza/gibbs2): calculates pressure and temperature dependent thermodynamic properties of solids from ab initio results, by aoterodelaroza

[International Association for the Properties of Water and Steam (iapws)](https://github.com/MilanSkocic/iapws): library providing the formulas for computing light and heavy water properties, by Milan Skocic, with interfaces to C and (in [pyiapws](https://github.com/MilanSkocic/pyiapws)) Python

[M-ANEOS](https://github.com/isale-code/M-ANEOS): program for the construction of thermodynamic equations of state, which extends the ANEOS computer code developed at Sandia National Laboratories, by S. L. Thompson et al.

[nemo_eos](https://github.com/gnurser/nemo_eos): Fortran versions of equation of state of seawater as used by [NEMO](https://github.com/NEMO-ocean), wrapped in Python, by George Nurser

[PGLWrapper](https://github.com/PGLadmin/PGLWrapper): code for Chapters 6-9 of [The Properties of Gases and Liquids, 6th ed.](https://www.mhprofessional.com/the-properties-of-gases-and-liquids-sixth-edition-9781260116342-usa), by J. Richard Elliott et al., focusing on equations of state (EOSs) to correlate and predict thermodynamic properties of pure compounds and mixtures

[Python-Fortran-Fluids (PyForFluids)](https://github.com/fedebenelli/PyForFluids): Python package focused in the calculation of Fluid properties based on Equations of State (EoS), by Federico E. Benelli et al. It provides a simple interface to work from Python but also exploits the high performance Fortran code for the more heavy calculations.

[RocketCEA](https://github.com/sonofeft/RocketCEA): Python wrapper for the the NASA Fortran [Chemical Equilibrium with Applications](https://www1.grc.nasa.gov/research-and-engineering/ceaweb/) (CEA) code, which calculates chemical equilibrium compositions and properties of complex mixtures. Applications include assigned thermodynamic states, theoretical rocket performance, Chapman-Jouguet detonations, and shock-tube parameters for incident and reflected shocks.

[THERMOCHIMICA](https://github.com/ORNL-CEES/thermochimica): computational library for chemical thermodynamics. It determines a unique combination of phases and their compositions for a prescribed chemical composition, temperature and pressure, from ORNL-CEES.

[Thermopack](https://github.com/jabirali/thermopack): thermodynamic model library for fluid properties and PVT (pressure-volume-temperature) calculations, from [SINTEF Energy Research](https://www.sintef.no/en/sintef-energy/)

[YA_EoS](https://github.com/fedebenelli/yaeos): thermodynamic equations of state library with both automatic and analytical derivation capabilities, by Federico E. Benelli


### Potential Energy Surfaces and Reaction Dynamics

[chempeslib](https://github.com/rmeanapa/chempeslib): library of 561 callable potential energy surfaces and diabatic potential energy matrices across 159 systems, with standalone export and numerical regression testing, by Rubén Meana-Pañeda et al.

[chempotpy](https://github.com/shuyinan/chempotpy): Python library for analytic representation of single-state and multi-state potential energy surfaces and couplings that generates Fortran subroutines. An associated paper is [ChemPotPy: A Python Library for Analytic Representations of Potential Energy Surfaces and Diabatic Potential Energy Matrices](https://pubs.acs.org/doi/10.1021/acs.jpca.3c05899), by Yinan Shu et al., Journal of Physical Chemistry A (2023).

[CoarseAIR](https://github.com/simoneventuri/CoarseAIR): Fortran 2008 Code for State-to-State and Coarse-Grained Quasi-Classical Trajectory (QCT) Method. Reference: S Venturi - "Machine Learning and Uncertainty Quantification Framework for Predictive Ab Initio Hypersonics" - Ph.D. Thesis, University of Illinois at Urbana-Champaign (2021)

[Dynemol](https://github.com/lgcrego/Dynemol): tools for studying Dynamics of Electrons in Molecules, by Luis G. C. Rego and albertotrj

[hibridon](https://github.com/hibridon/hibridon): solves the close-coupled equations which occur in the quantum treatment of inelastic atomic and molecular collisions. Gas-phase scattering, photodissociation, collisions of atoms and/or molecules with flat surfaces, and bound states of weakly-bound complexes can be treated.

[multimash](https://github.com/jruneson/multimash): Multi-state Mapping Approach to Surface Hopping, by jruneson

[Non-Adiabatic Transfer Rates Calculations (NATRC)](https://github.com/Arthur140/NATRC): calculates non-adiabatic transition rates between two states in molecules, by  Arthur I. Martynov and Alexander S. Belov. Calculations are carried out based on the classical and modified Bixon-Jortner-Plotnikov models.


### Molecular Spectroscopy and Spectrometry

[CDMSreader](https://github.com/banana-bred/CDMSreader): reads molecular transition data from the Cologne Database for Molecular Spectroscopy (CDMS) catalogue to determine the radiative lifetimes of the various states involved in the transitions, by banana-bred

[duo](https://github.com/Trovemaster/Duo): diatomic code for solving a fully coupled rovibronic Schroedinger equation, by Trovemaster

[fcc_tools](https://github.com/jcerezochem/fcc_tools): tools by Javier Cerezo to facilitate input generation and analysis of [FCclasses](http://www.iccom.cnr.it/en/fcclasses/), a code that computes vibronic spectra and nonradiative rates based on the harmonic approximation

[linemake](https://github.com/vmplacco/linemake): atomic and molecular line list generator, by Chris Sneden et al. Rather than a replacement for a number of well-established atomic and molecular spectral databases, linemake aims to be a lightweight, easy-to-use tool to generate formatted and curated lists suitable for spectral synthesis work.

[MobCal-MPI](https://github.com/HopkinsLaboratory/MobCal-MPI): parallelization of the commonly used MobCal suite to calculate ion mobilities and collision cross sections, by Christian Ieritano and Scott Hopkins

[QCxMS](https://github.com/qcxms/QCxMS): quantum chemical (QC) based program that enables users to calculate mass spectra (MS) using Born-Oppenheimer Molecular Dynamics (MD), by Jeroen Koopman and Sebastian Ehlert. It is the successor of the QCEIMS program, in which the EI part is exchanged to x (x=EI, CID) to account for the greater general applicability of the program. [Plot Mass Spectra (PlotMS)](https://github.com/qcxms/PlotMS) is an associated plotting program.

[TROVE](https://github.com/Trovemaster/TROVE): Theoretical ROVibrational Energies: A variational program for accurate nuclear motion calculations, by Trovemaster

[UniMoVib](https://github.com/zorkzou/UniMoVib): unified interface for molecular harmonic vibrational frequency calculations, by zorkzou and smutao

[XIAM-2NQ](https://github.com/SvenHerbers/XIAM-2NQ): spectral fitting code that handles up to two quadrupolar nuclei and 4 internal rotors. An associated paper is [XIAM-NQ: Implementation of exact quadrupole coupling](https://www.sciencedirect.com/science/article/abs/pii/S0022285224000778), by Sven Herbers, 
<i>Journal of Molecular Spectroscopy</i> (2024).


### Molecular Structure Tools and Analysis

[chemfiles.f03](https://github.com/chemfiles/chemfiles.f03): Fortran 2003 binding to the [chemfiles](https://github.com/chemfiles/chemfiles) library, by Guillaume Fraux et al.

[Chemical Graph Theory Library (chemGTlib)](https://github.com/edugirao/chemGTlib): aims to support the study of periodic and finite networks using graph-theory tools, by Eduardo Girao. Its development was motivated by the study of molecular systems, and it comprises tools for basic tasks and more elaborate problems such as searching and listing all perfect matching configurations for a general graph; cycle search; and finding alternating cycles in perfect matching configurations.

[cofimaker](https://github.com/skoerbel/cofimaker): command-line tool for manipulating atomic coordinate files, by skoerbel

[crest](https://github.com/grimme-lab/crest): Conformer-Rotamer Ensemble Sampling Tool based on the xtb Semiempirical Extended Tight-Binding Program Package, from grimme-lab

[critic2](https://github.com/aoterodelaroza/critic2): manipulation and analysis of structural and chemical information in molecules and periodic solids, by aoterodelaroza et al.

[kanon](https://github.com/aslozada/kanon): program to compute chirality indices and assess molecular symmetry, by Asdrubal Lozada-Blanco

[mobbrmsd](https://github.com/yymmt742/mobbrmsd): molecular-oriented branch-and-bound for Root Mean Squared Deviation (RMSD), one of the most common metrics for comparing the similarity of three-dimensional chemical structures, by yymmt742

[Modular computation tool chain library (mctc-lib)](https://github.com/grimme-lab/mctc-lib): common tool chain to use molecular structure data in various applications, from grimme-lab. This library provides a unified way to perform operations on molecular structure data, like reading and writing to common geometry file formats.

[MolAlignLib](https://github.com/qcuaeh/molalignlib): Fortran and Python library based on random rotations and quasi-local RMSD minimizations to align rigid molecules and clusters. Associated paper: M. Vasquez-Perez, L. A. Zarate-Hernandez, C. Z. Gomez-Castro, U. A. Nolasco-Hernandez. [A Practical Algorithm to Solve the Near-Congruence Problem for Rigid Molecules and Clusters](https://pubs.acs.org/doi/10.1021/acs.jcim.2c01187), Journal of Chemical Information and Modeling (2023)

[molecular-tools](https://github.com/jcerezochem/molecular-tools): modules that undertake a number of basic molecular modelling / computational chemistry analysis and manipulations, such as structure file reading and writing (including pdb, gro, g96, xyz), and parsing output files from programs as Gaussian (fchk and log) and Molpro retrieving informations such as geometry, frequencies, normal modes, Hessian, Gradient, molecular orbital coefficients, etc., by Javier Cerezo

[mstore](https://github.com/grimme-lab/mstore): molecular structure store for testing, from grimme-lab

[numsa](https://github.com/grimme-lab/numsa): solvent accessible surface area calculation, from grimme-lab

[structure analysis on the command line (struca)](https://github.com/hokru/struca): simple tool to help compare structures and compute trajectory data on the command line, by Holger Kruse

[Surface Assessment via Grid Evaluation (SuAVE)](https://github.com/SuAVE-Software/source_v2.0): accounts for the effect of curvature in the calculations of structural properties of chemical interfaces regardless of the chemical composition, asymmetry, and level of atom coarseness, by Denys E. S. Santos et al. It employs differential geometry techniques, enabling the representation of chemical surfaces as fully differentiable.  

[symm](https://github.com/watfros/symm): integration and modification of [VMD](https://www.ks.uiuc.edu/Research/vmd/) and [SYVA](https://www.sciencedirect.com/science/article/abs/pii/S0010465517300310) software to analyze the symmetrical elements and point groups of molecules, as well as to visualize them, associated with the paper [Visualizing Symmetry: A Resource for Chemical Education with VMD and SYVA Programs](https://pubs.acs.org/doi/10.1021/acs.jchemed.4c00530), by Qingyan Zeng and Jinglin Mu, <i>Journal of Chemical Education</i> (2024)


### Docking and Biomolecular Solvation

[Hess](https://github.com/Entroforce/Hess): platform for computational chemistry, providing functionality for empirical molecular docking, by Rafael Temirgaliev
and Dmitry Pavlov. It uses BFGS for local optimization and two different forms of Monte Carlo method for global optimization. 

[multiple-layered dynamics perturbation analysis (mdpa)](https://github.com/mingdengming/mdpa): calculates the regions where ligands tend to bind to a given protein structure, by Dengming Ming.

[pydock3](https://github.com/docking-org/pydock3): Python package wrapping the [DOCK](https://dock.compbio.ucsf.edu/Overview_of_DOCK/index.htm) Fortran program that provides tools to help standardize and automate the computational methods employed in molecular docking. Docking is the identification of the low-energy binding modes of a small molecule, or ligand, within the active site of a macromolecule, or receptor, whose structure is known.

[Reference Interaction-Site Model integrated Calculator (RISMiCal)](https://github.com/rismical-dev/rismical): code associated with paper [The Reference Interaction Site Model Integrated Calculator (RISMiCal) program package for nano- and biomaterials design](https://iopscience.iop.org/article/10.1088/1757-899X/773/1/012062), by N. Yoshida, <i>IOP Conf. Series: Materials Science and Engineerging</i> (2020)


### Crystallography and Diffraction

[BayesApp](https://github.com/Niels-Bohr-Institute-XNS-StructBiophys/BayesApp): calculates the pair distance distribution function, p(r), from a SAXS/SANS dataset by a Bayesian indirect Fourier transformation (BIFT) algorithm, by Steen Hansen

[DSAS](https://github.com/fuxingke0601/DSAS): uses the modified phase-retrieval algorithm to determine the anomalous scattering substructure, by Fu Xingke et al. There is an automated parameters setting method that can automatically solve the optimal algorithm parameters for different SAD data sets

[EMsoft](https://github.com/EMsoft-org/EMsoft): computation and visualization of scanning electron microscopy diffraction patterns, notably EBSD, ECP, TKD, and EKP, by Marc de Graef et al. In addition, there are programs for TEM defect image contrast, CBED, PED, Laue x-ray diffraction, and a new series of programs for computational polarized light microscopy. [EMsoftOO](https://github.com/EMsoft-org/EMsoftOO) is an object-oriented version under development in Fortran 2018.

[multi-crystal indexing data processing suite in macromolecular crystallography (MCDPS)](https://github.com/gengzhi-ihep/multi-lattice-indexing): associated with paper Zhou, Q., Gao, Z.Q., Dong, Z., Jiang, Y.M., She,Z., Geng, Z.& Dong, Y.H.(2021). [A reference-based multi-lattice indexing method integrating prior information correction and iterative refinement in protein crystallography](https://scripts.iucr.org/cgi-bin/paper?S2053273321003521). Acta Cryst. A77


### Electronic Structure Methods

[Donostia Natural Orbital Functional Software (DoNOFsw)](https://github.com/DoNOF/DoNOFsw): performs computational chemistry calculations based on the Natural Orbital Functional Theory (NOFT), including PNOF5, PNOF6 and PNOF7. Correlation corrections after PNOF calculations can be estimated by second order perturbation theories.

[Fermi-orbital descriptor Monte-Carlo (fodMC)](https://github.com/pyflosic/fodMC): generator for Fermi-orbital descriptor (FOD) positions
to be used in the Fermi-Löwdin orbital self-interaction correction (FLO-SIC) method, described in paper [Interpretation and automatic generation of Fermi-orbital descriptors](https://onlinelibrary.wiley.com/doi/full/10.1002/jcc.26062), S. Schwalbe, K. Trepte, et al., Journal of Computational Chemistry, vol. 40, pp. 2843-2857, 2019    

[freemol](https://github.com/mariotti/freemol): framework for computational chemistry, containing the programs <b>adfrom</b>, a code to work with ADF (Amsterdam Density Functional), <b>ch4sym2cart</b> to convert coordinates from symmetric to Cartesian for CH4 (Methane)-like molecules, <b>CSMG</b> to compute the CSM "Continuous Symmetry Measure" of weighted point objects using Gaussian functions, <b>fit1Dpol</b> to fit 1-D functions, and <b>XY4Coord</b> and <b>XY4PolySphere</b> for coordinate transformations, by Fabio Mariotti

[postg](https://github.com/aoterodelaroza/postg): calculates the dispersion energy and related quantities in gas-phase systems using the exchange-hole dipole moment (XDM) model. An associated paper is [Non-covalent interactions and thermochemistry using XDM-corrected hybrid and range-separated hybrid density functionals](https://pubs.aip.org/aip/jcp/article-abstract/138/20/204109/566187/Non-covalent-interactions-and-thermochemistry), by A. Otero-de-la-Roza and Erin R. Johnson, Journal of Chemical Physics (2013).

[QMC=Chem](https://github.com/TREX-CoE/qmcchem2): Reference: [Quantum Monte Carlo for large chemical systems: Implementing efficient strategies for petascale platforms and beyond](https://onlinelibrary.wiley.com/doi/10.1002/jcc.23216), by Anthony Scemama , Michel Caffarel, Emmanuel Osere.t and William Jalby (2013), Journal of Computational Chemistry, 34:11(938--951)


### Atomic Data

[ciaaw](https://github.com/MilanSkocic/ciaaw): library providing the standard and abridged atomic weights, the isotopic abundance and the isotopes' standard atomic weights, by Milan Skocic. It also provides a API for the C language.

[Flexible Atomic Code (fac)](https://github.com/flexible-atomic-code/fac): software package for the calculation of various atomic processes, by Ming Feng Gu


### Other

[GWMlib](https://github.com/dmr-dj/GWMlib): Generic Water isotope Modelling Library, by Didier M. Roche

[HFB](https://github.com/knappf/HFB): Hartree-Fock-Bogolyubov code for (hyper)nuclear structure calculations (version by P. Vesely)

[pbepack](https://github.com/HugoMVale/pbepack): package to solve population balance equations for particulate processes, associated with the paper [Solution of the Population Balance Equation for Two-Component Aggregation by an Extended Fixed Pivot Technique](https://pubs.acs.org/doi/10.1021/ie050179s), by Hugo M. Vale and Timothy F. McKenna, Industrial & Engineering Chemistry Research (2005)

[PICLas](https://github.com/piclas-framework/piclas): parallel, three-dimensional PIC-DSMC solver developed cooperatively by the Institute of Space Systems, Institute of Aerodynamics and Gas Dynamics at the University of Stuttgart and the spin-off boltzplatz. PICLas is a flexible particle-based plasma simulation suite.

[SPECIAL_BLEND](https://github.com/akira-harada/SPECIAL_BLEND): Supernova Parameter Estimation Code based on Insight on Analytic Late-time Burst Light-curve at Earth Neutrino Detector, by Akira Harada

[taurus_vap](https://github.com/project-taurus/taurus_vap): solves the variation after particle-number projection equations for real general Bogoliubov quasi-particle states represented in a spherical harmonic oscillator basis, from project-taurus
