## Materials Science

* [User Material Subroutines for Abaqus, ANSYS, and LS-DYNA](#user-material-subroutines-for-abaqus-ansys-and-ls-dyna) (5)
* [Plasticity, Damage, and Fracture](#plasticity-damage-and-fracture) (10)
* [Atomistic Structure Generation and Prediction](#atomistic-structure-generation-and-prediction) (9)
* [Electronic and Thermal Properties](#electronic-and-thermal-properties) (7)
* [Polymers and Soft Matter](#polymers-and-soft-matter) (5)
* [Microstructure, Manufacturing, and Surfaces](#microstructure-manufacturing-and-surfaces) (9)
* [Other](#other) (1)

### User Material Subroutines for Abaqus, ANSYS, and LS-DYNA

[Abaqus-Fortran-Subroutine](https://github.com/SpringNuance/Abaqus-Fortran-Subroutine): documentation and examples of Fortran subroutines calling Abaqus, by Nguyen Xuan Binh

[ABAQUS_subroutines](https://github.com/davidmorinNTNU/ABAQUS_subroutines): codes covering some aspects of material mechanics, by David Morin. Each example has a Fortran subroutine, an ABAQUS input file for both Standard and Explicit, a Python post-processing script to extract results from ABAQUS/viewer, a Python script to plot the results, and a PDF presentation of the subroutine, the input file structure and the results.

[ANSYS-USERELEMENT-PHFLD](https://github.com/Andrey-Fog/ANSYS-USERELEMENT-PHFLD): Phase field fracture realized by ANSYS custom USERELEMENT subroutine, by Andrey Tumanov. Also [ANSYS_USERMAT_LEMAITRE](https://github.com/Andrey-Fog/ANSYS_USERMAT_LEMAITRE), a Lemaitre damage accumulation model with combined isotropic (Voce) and kinematic (Chaboche) hardening, [ANSYS-USERMAT-Ramberg-Osgood](https://github.com/Andrey-Fog/ANSYS-USERMAT-Ramberg-Osgood), a plasticity model of 3D solid elements or plane elements in plane strain or axisymmetric stress state, and [ANSYS-USERMAT-CMSG](https://github.com/Andrey-Fog/ANSYS-USERMAT-CMSG), for mechanism-based strain gradient plasticity.

[umat_finite_viscoelasticity](https://github.com/thealanjason/umat_finite_viscoelasticity): User Material Model Implementation (UMAT) based on Finite Viscoelasticity Theory for Hydrogels in Abaqus, by Alan Correa

[usrmat_LS-Dyna_Fortran](https://github.com/jfriedlein/usrmat_LS-Dyna_Fortran): basics to implement user-defined materials (usrmat, umat, utan) in [LS-Dyna](https://www.lstc.com/products/ls-dyna) with Fortran, by jfriedlein


### Plasticity, Damage, and Fracture

[Boundary Element Software for 3D Linear Elasticity (BESLE_v1.0)](https://github.com/Afgr1087/BESLE_v1.0): software for carrying out 3D simulations of solids under quasi-static, inertial and high-rate boundary conditions for transient analysis, associated with a [paper](https://www.sciencedirect.com/science/article/abs/pii/S0010465521001211) by Andres F. Galvis et al., Computer Physics Communications (2021)

[cdpm2](https://github.com/githubgrasp/cdpm2): related [paper](https://www.sciencedirect.com/science/article/pii/S0020768313002886): Grassl, Peter, Dimitrios Xenos, Ulrika Nyström, Rasmus Rempling, and Kent Gylltoft. "CDPM2: A damage-plasticity approach to modelling the failure of concrete." International Journal of Solids and Structures 50, no. 24 (2013): 3805-3816

[CompDam - Deformation Gradient Decomposition (DGD)](https://github.com/nasa/CompDam_DGD): continuum damage mechanics (CDM) material model intended for use with the Abaqus finite element code, by Frank A. Leone et al. It aims to provide an accurate representation of mesoscale damage modes in fiber-reinforced polymer composite materials in finite element models in which each ply is discretely represented.

[Düsseldorf Advanced Material Simulation Kit (DAMASK)](https://github.com/eisenforschung/DAMASK): flexible and hierarchically structured model of material point behavior for the solution of elastoplastic boundary value problems along with damage and thermal physics, from eisenforschung. An associated paper is [DAMASK – The Düsseldorf Advanced Material Simulation Kit for modeling multi-physics crystal plasticity, thermal, and damage phenomena from the single crystal up to the component scale](https://www.sciencedirect.com/science/article/pii/S0927025618302714), by F. Roters et al., Computational Materials Science (2019).

[Finite Element Polycrystal Plasticity (FEPX)](https://github.com/acmelab-ua/FEPX): parallel finite element-based elasto-viscoplastic framework for use in modeling large deformations of polycrystalline aggregates, from acmelab-ua

[GPMaterials](https://github.com/felipefr/gpmaterials): implements a rich set of finite element formulations for finite strain hyperelasticity, damage, multi-scale solid mechanics in both continuum and discrete level (truss-like network of fibres), by Felipe Figueredo Rocha

[Hard-fit-by-minimization](https://github.com/LaszloSToth/Hard-fit-by-minimization): efficient program to fit a stress-strain curve by the empirical function derived from crystal plasticity, by LaszloSToth

[hyplas](https://github.com/mestradam/hyplas): finite element program for implicit small and large strain analysis of hyperelastic and elasto-plastic two-dimensional and axisymmetric solids, from the book [Computational Methods for Plasticity: Theory and Applications](https://www.wiley.com/legacy/wileychi/desouzaneto/)

[Los Alamos Polycrystal code (LApx)](https://github.com/lanl/LApx): predicts the mechanical response of crystalline materials subjected to arbitrary quasi-static (i.e., low strain rates) scenarios. LApx uses fast Fourier transform based methods to solve for the stress and strain states at each point within a complex microstructure.

[mef90](https://github.com/bourdin/mef90): reference implementation of the variational approach to fracture, as described in several papers, by Blaise Bourdin


### Atomistic Structure Generation and Prediction

[Ab Initio Restructuring Tool Enabling Modelling of Interface Structures (ARTEMIS)](https://github.com/ExeQuantCode/ARTEMIS): generates and predicts interfaces between two crystals, by Ned Thaddeus Taylor and Steven Paul Hepplestone

[Atom/Molecule/Material Software Kit (atomsk)](https://github.com/pierrehirel/atomsk): command-line program meant to manipulate atomic systems, and convert from and to various file formats, by pierrehirel et al.

[BraWl](https://github.com/ChrisWoodgate/BraWl): performs lattice-based atomistic simulations of alloys with an internal energy given by a Bragg-Williams Hamiltonian, implementing both Monte Carlo methods (simulated annealing, transition matrix Monte Carlo, Wang-Landau sampling) and nested sampling. An associated paper is [Compositional phase stability in medium-entropy and high-entropy Cantor-Wu alloys from an ab initio all-electron Landau-type theory and atomistic modeling](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.105.115124), by Christopher D. Woodgate and Julie B. Staunton, <i>Physical Review B</i>, (2022).

[DiffuseCode](https://github.com/tproffen/DiffuseCode): suite of programs to simulate disordered and nanomaterials, by tproffen et al.

[disorder](https://github.com/jichunlian/disorder): code corresponding to paper "Algorithm for generating irreducible site-occupancy configurations" (2020), by Ji-Chun Lian et al.

[FEV-tools](https://github.com/edugirao/FEV-tools): collection of tools to work with embedding tensors representing 3-regular graphs (analogous to 2D nanocarbon structures made solely of tricoordinated atoms), by Eduardo Girao. Deals with a simple .fev tensor format and with related .flg/.fcs formats associated to more complex entities describing the 3-regular graphs (flag graph/faces info set).

[Inverse Design of Materials by Multi-objective optimization (IM2ODE)](https://github.com/YueyuZhang/IM2ODE): target properties of concern include the optical and electronic-structure properties of semiconductors, hardness of crystals, etc, by Yueyu Zhang et al.  IM2ODE can easily predict the atomic configurations with desired properties for three dimensional structure, interface and cluster, even complex defect in solid.

[MulSKIPS](https://github.com/MulSKIPS/MulSKIPS): Kinetic Monte Carlo super-Lattice code designed to simulate with atomic resolution the kinetics of processes (e.g., PVD, CVD, laser annealing) involving elements, alloys and compounds characterized by the sp3 bond symmetry. An associated paper is G. Calogero et al., [Multiscale modeling of ultrafast melting phenomena](https://www.nature.com/articles/s41524-022-00720-y), npj Computational Materials 8, 36 (2022)

[pseudoRandom Approach For Finding Local Energetic minima (RAFFLE)](https://github.com/ExeQuantCode/RAFFLE): package for structural prediction applied to material interfaces, associated with the paper [Predicting Phase Stability at Interfaces](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.132.066201), by J. Pitfield et al., Physical Review Letters (2024)


### Electronic and Thermal Properties

[DMFTwDFT](https://github.com/DMFTwDFT-project/DMFTwDFT): calculates electronic, vibrational and elastic properties in strongly correlated materials (SCM) using beyond-DFT methods such as DFT+U, DFT+Hybrids and DFT+DMFT (Dynamical Mean Field Theory) with a variety of different DFT codes

[EXCEED-DM](https://github.com/tanner-trickle/EXCEED-DM): EXtended Calculation of Electronic Excitations for Direct detection of Dark Matter, by tanner-trickle

[General Tool for Electron Emission Calculations (GETELEC)](https://github.com/AndKyr/GETELEC): computational tool for calculating electron emission current and Nottingham effect heat for metallic emitters, associated with the paper [A general computational method for electron emission and thermal effects in field emitting nanotips](https://www.sciencedirect.com/science/article/abs/pii/S0927025616305523), by A. Kyritsakis and F. Djurabekova, Computational Materials Science (2017)

[OrganicSolarCellModel](https://github.com/zhouych87/OrganicSolarCellModel): code associated with the paper [Towards predicting the power conversion efficiencies of organic solar cells from donor and acceptor molecule structures](https://pubs.rsc.org/en/content/articlelanding/2014/TC/C7TC05290A), by Yecheng Zhou et al., Journal of Materials Chemistry C (2018)

[SISSO](https://github.com/rouyang2017/SISSO): data-driven method combining symbolic regression and compressed sensing toward accurate & interpretable models, by rouyang2017

[Thermal-Diffusivity](https://github.com/mason-daniel/Thermal-Diffusivity): computes the electronic thermal diffusivity of a highly defected elemental metal. An associated paper is [Estimate for thermal diffusivity in highly irradiated tungsten using molecular dynamics simulation](https://journals.aps.org/prmaterials/abstract/10.1103/PhysRevMaterials.5.125407), by Daniel R. Mason et al., Physical Review Materials (2021)

[thermo_pw](https://github.com/dalcorso/thermo_pw): ab-initio computation of material properties, by dalcorso


### Polymers and Soft Matter

[GLaMM_model](https://github.com/RichGraham/GLaMM_model): code associated with paper [Microscopic theory of linear, entangled polymer chains under rapid deformation including chain stretch and convective constraint release](https://pubs.aip.org/sor/jor/article-abstract/47/5/1171/239803/Microscopic-theory-of-linear-entangled-polymer), by Richard S. Graham et al., <i>Journal of Rheology</i> (2003)

[GraSPH](https://github.com/edoyango/GraSPH): Smoothed-particle Hydrodynamics (SPH) program originally intended for simulations of bulk granular material as well as fluids, by Edward Yang. Src_CAF contains code intended to run multi-core configuration enabled with the Coarray Fortran 2008 features, and src_GPU contains code intended to run on a CUDA-enabled GPU.

[LBsoft](https://github.com/copmat/LBsoft): software for soft glassy emulsion simulations, by Fabio Bonaccorso et al.

[Polymer Self-Consistent Field Theory (PSCF)](https://github.com/dmorse/pscf): numerically solves the polymer self-consistent field theory (SCFT) for spatially periodic structures formed by block copolymer melts and mixtures of block copolymers with linear homopolymers and/or small molecule solvents, by David Morse et al.

[RuSseL3D](https://github.com/cjrevelas/RuSseL3D): applies the Finite Element Method to run three-dimensional calculations on heterogeneous polymer systems, based on Self-Consistent Field Theory (SCFT), by Constantinos J. Revelas et al. It can address homopolymer melts in contact with solid surfaces and provide with
useful results regarding the thermodynamics and the structural properties of the system. 


### Microstructure, Manufacturing, and Surfaces

[AMSimulator](https://github.com/Shahid718/AMSimulator): code associated with the paper [High performance additive manufacturing phase field simulation: Fortran Do Concurrent vs OpenMP](https://www.sciencedirect.com/science/article/abs/pii/S0927025625001314), by Shahid Maqbool and Byeong-Joo Lee, <i>Computational Materials Science</i> (2025)

[Computational Resource for Eroded Surface Topology (CREST)](https://github.com/TRIBO-Pprime/CREST): generate numerical rough surfaces that respect size, statistical moments (skewness and kurtosis), principal correlation lengths, asperity orientation, and periodicity, by Arthur Francisco. Also [TPGLIB](https://tribo-pprime.github.io/TPGLIB/), routines related to surface topographic analyses.

[gbXstallography](https://github.com/gr20cmu/gbXstallography): programs used to compute and plot distributions of grain boundary properties, by Gregory S. Rohrer et al. More information is [here](http://mimp.materials.cmu.edu/rohrer/gbXstallography/).

[LUSE_ENGR851_ICME](https://github.com/jmanthony3/LUSE_ENGR851_ICME): scripts necessary to bridge certain length scales of Integrated Computational Materials Engineering design process, by Joby M. Anthony III

[merchant_modeling](https://github.com/lfmalves/merchant_modeling): performs machining analysis based on Merchant’s theory of orthogonal cutting, which is a predictive model of chip formation that assumes a perfectly plastic workpiece and a sharp cutting edge, by Luis F. M. Alves

[NH-TOPOPT-FORTRAN](https://github.com/jeffreyguevaracorzo/NH-TOPOPT-FORTRAN): generates mechanical metamaterials based on a process of topological optimisation and numerical homogenisation, by Jeffrey Guevara-Corzo. An associated paper is [How to determine composite material properties using numerical homogenization](https://www.sciencedirect.com/science/article/abs/pii/S0927025613005302), by Erik Andreassen and Casper Schousboe Andreasen, Computational Materials Science (2014).

[Nonlinear MetaMaterial MPI Solver (NM^3)](https://github.com/wonnie87/NMCube): codes and example files used in paper, "High-Performance Large-Scale Simulation of Multi-stable Metastructures", by M. Hwang, C. Scalo, and A. F. Arrieta, to be published.

[simulated_tem](https://github.com/mason-daniel/simulated_tem): compute simulated transmission electron microscope images in dynamical two beam condition. An associated paper is [Simulated TEM imaging of a heavily irradiated metal](https://www.sciencedirect.com/science/article/pii/S1359645424005135), by Daniel R. Mason et al., Acta Materialia (2024)

[Truchas](https://github.com/truchas/truchas): physics-based modeling and simulation of manufacturing processes, from Los Alamos National Laboratory. Its core capabilities are primarily geared toward metal casting, with developing capabilities for metal additive manufacturing. 


### Other

[sulfur-magma](https://github.com/charlesll/sulfur-magma): predicts of sulfur redox state in magmatic liquids, by Roberto Moretti and Charles Le Losq. Associated paper: Moretti, R., & Ottonello, G. (2003). A polymeric approach to the sulfide capacity of silicate slags and melts. Metallurgical and Materials Transactions B, 34(4), 399–410. doi.org/10.1007/s11663-003-0066-1
