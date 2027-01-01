## Earth Science

* [Seismic Wave Propagation and Synthetic Seismograms](#seismic-wave-propagation-and-synthetic-seismograms) (20)
* [Earthquake Location, Source, and Hazard](#earthquake-location-source-and-hazard) (26)
* [Seismic Tomography, Inversion, and Data Processing](#seismic-tomography-inversion-and-data-processing) (25)
* [Gravity, Magnetics, and Electromagnetics](#gravity-magnetics-and-electromagnetics) (10)
* [Geodesy, Tides, and Sea Level](#geodesy-tides-and-sea-level) (9)
* [Geodynamics and Tectonics](#geodynamics-and-tectonics) (10)
* [Volcanology, Petrology, and Geochemistry](#volcanology-petrology-and-geochemistry) (8)
* [Geomorphology, Landslides, and Mass Flows](#geomorphology-landslides-and-mass-flows) (13)
* [Tsunamis](#tsunamis) (6)
* [Ocean Circulation and Physical Oceanography](#ocean-circulation-and-physical-oceanography) (28)
* [Ocean Waves and Coastal Processes](#ocean-waves-and-coastal-processes) (13)
* [Marine and Aquatic Biogeochemistry](#marine-and-aquatic-biogeochemistry) (9)
* [Hydrology: Catchments, Rivers, and Floods](#hydrology-catchments-rivers-and-floods) (23)
* [Groundwater and Subsurface Flow](#groundwater-and-subsurface-flow) (18)
* [Lakes, Estuaries, and Water Quality](#lakes-estuaries-and-water-quality) (11)
* [Atmospheric Chemistry, Aerosols, and Air Quality](#atmospheric-chemistry-aerosols-and-air-quality) (15)
* [Atmospheric Dynamics and Physics](#atmospheric-dynamics-and-physics) (19)
* [Radiative Transfer and Remote Sensing](#radiative-transfer-and-remote-sensing) (16)
* [Upper Atmosphere, Geomagnetism, and Space Physics](#upper-atmosphere-geomagnetism-and-space-physics) (14)
* [Cryosphere: Ice Sheets, Sea Ice, and Snow](#cryosphere-ice-sheets-sea-ice-and-snow) (12)
* [Land Surface and Terrestrial Ecosystems](#land-surface-and-terrestrial-ecosystems) (18)
* [Agriculture, Forestry, and Soils](#agriculture-forestry-and-soils) (13)
* [Wildland Fire](#wildland-fire) (5)
* [Earth System Models and Frameworks](#earth-system-models-and-frameworks) (7)
* [GIS, Coordinates, and Grids](#gis-coordinates-and-grids) (10)
* [Data Assimilation, Interpolation, and Geostatistics](#data-assimilation-interpolation-and-geostatistics) (7)
* [Other](#other) (1)

### Seismic Wave Propagation and Synthetic Seismograms

[1976-standard-atmosphere](https://github.com/jacobwilliams/1976-standard-atmosphere): U.S. Committee on Extension to the Standard Atmosphere (COESA) atmosphere model, translated by Jacob Williams from the Julia code from [COESA.jl](https://github.com/danielmatz/COESA.jl)

[AxiSEM](https://github.com/geodynamics/axisem): parallel spectral-element method to solve 3D wave propagation in a sphere with axisymmetric or spherically symmetric visco-elastic, acoustic, anisotropic structures, by Martin van Driel et al.

[axitra](https://github.com/coutanto/axitra): numerical modelling of seismic wave propagation in 3D with flat layer models, associated with the following [paper](https://academic.oup.com/gji/article/128/3/676/675790): F. Cotton and Coutant O., 1997, Dynamic stress variations due to shear faults in a plane-layered medium, GEOPHYSICAL JOURNAL INTERNATIONAL,Vol 128, 676-688

[DSMsynTI-mpi](https://github.com/UT-GlobalSeismology/DSMsynTI-mpi): software for computing synthetic seismograms in spherically symmetric, transversely isotropic (TI) media using the Direct Solution Method (DSM), from the [Global Seismology Group of the University of Tokyo](https://utglobalseismology.org/en/member/). An associated paper is [Complete synthetic seismograms up to 2 Hz for transversely isotropic spherically symmetric media](https://academic.oup.com/gji/article/164/2/411/776381), by Kenji Kawai et al., Geophysical Journal International (2006).

[EWSMod-2D](https://github.com/lanl/ews): code for modeling 2D elastic-wave sensitivity propagation and computing the spatial distribution of elastic-wave sensitivity energies in a heterogeneous model, which can be used for optimal design of time-lapse seismic monitoring surveys. A related book chapter is [Elastic-Wave Sensitivity Propagation for Optimal Time-Lapse Seismic Survey Design](https://agupubs.onlinelibrary.wiley.com/doi/10.1002/9781119156871.ch7), by Kai Gao et al., from the book [Geophysical Monitoring for Geologic Carbon Storage](https://agupubs.onlinelibrary.wiley.com/doi/book/10.1002/9781119156871) (2022).

[FDFK2D](https://github.com/YoushanLiu/FDFK2D): efficient two-dimensional teleseismic wavefield hybrid simulation method for receiver function analysis, by Youshan Liu. An associated paper is [Underthrusting of Tarim Lower Crust Beneath the Tibetan Plateau Revealed by Receiver Function Imaging](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2024GL108220), by Chenglong Wu et al., Geophysical Research Letters (2024).

[iasp](https://github.com/ghfbsd/iasp): Buland and Kennett Tau-P routines are a suite of programs that calculate seismic wave travel times through a radial earth model specified as velocity as a function of depth. An associated paper is [The computation of seismic travel times](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/73/5/1271/118430/The-computation-of-seismic-travel-times), by Ray Buland and C. H. Chapman, <i>Bulletin of the Seismological Society of America</i> (1983).

[Luco-Apsel-Chen Generalized Reflection/Transmission coefficients Method (LAC-GRTM)](https://github.com/GKIAN/LAC-GRTM): synthetic seismogram calculation for a multi-layered half-space, by Tche Liu. An associated paper is [Implementation of efficient low-storage techniques for 3-D seismic simulation using the curved grid finite-difference method](https://academic.oup.com/gji/article/234/3/2214/7163215), by Wenqiang Wang et al., Geophysical Journal International (2023).

[MINEOS](https://github.com/EHopper/MINEOS): surface wave phase velocity and kernel calculations, by Colleen Dalton and Zach Eilon

[NMSplit90](https://github.com/williameaton/NMSplit90): programs to compute splitting functions of normal modes due to Inner Core anisotropy, by Will Eaton, in some cases translating code by Jeroen Tromp

[Open-source Seismic Wave Propagation Code (OpenSWPC)](https://github.com/tktmyd/OpenSWPC): simulates seismic wave propagation by solving equations of motion with constitutive equations of elastic/viscoelastic medium by finite difference method (FDM) under message passing interface (MPI) environment in 3D and 2D (P-SV or SH) media, by Takuto Maeda.
This package also provides a set of tools for visualizing/converting simulation output.

[PyRaysum](https://github.com/paudetseis/PyRaysum): generates sets of ray-theoretical seismograms for an incident plane wave (teleseismic approximation) for models consisting of a stack of layers with planar but nonparallel (dipping) interfaces, allowing the possibility of anisotropy in the layers. Incident P and S waves are supported.
PyRaysum is a Python wrapper around the Fortran software Raysum, originally developed by Andrew Frederiksen.

[QSSP](https://github.com/nicklinyi/qssp): complete synthetic seismograms for a spherical earth -- an all-in-one code for body waves, surface waves, free oscillations, tsunami for uniform ocean, infrasound waves for a standard atmosphere and static deformation, by Rongjiang Wang, modified by nicklinyi

[QSSPPEGS_2020](https://github.com/RongjiangWang/QSSPPEGS_2020): variant of the code [QSSP](https://github.com/nicklinyi/qssp) for calculating prompt elasto-gravity signals (PEGS) of an earthquake in a spherically symmetric and elastic earth. An associated paper is [Complete synthetic seismograms based on a spherical self-gravitating Earth model with an atmosphere–ocean–mantle–core structure](https://academic.oup.com/gji/article/210/3/1739/3868201), by Rongjiang Wang et al., <i>Geophysical Journal International</i> (2017). The author has several other seismology codes.

[SCSM2.5d](https://github.com/mswonscsm/SCSM2.5d): 2.5D seismic wave modeling program that uses a subdomain Chebyshev spectral finite difference method, by mswonscsm. It can handle various modeling scenarios including viscoacoustic, isotropic viscoelastic, anisotropic viscoelastic (VTI, ORT, and TTI), solid and water free surfaces, and water-solid interfaces.

[Seismic and Radar Toolbox (SeidarT)](https://github.com/UMainedynamics/SeidarT): platform for forward modeling mechanical and electromagnetic wave propagation, by Steven P. Bernsen et al. The major objective of the project is to easily and quickly implement isotropic and anisotropic complex geometries and/or velocity structures to develop prior constraints for - not limited too - investigating, estimating, and imaging englacial ice structure, sub-glacial boundary conditions on the sub-regional scale.

[SEISMIC_CPML](https://github.com/geodynamics/seismic_cpml): set of sixteen Fortran 90 programs to solve the two-dimensional or three-dimensional isotropic or anisotropic elastic, viscoelastic or poroelastic wave equation using a finite-difference method with Convolutional or Auxiliary Perfectly Matched Layer (C-PML or ADE-PML) conditions, developed by Dimitri Komatitsch and Roland Martin

[SEM2DPACK](https://github.com/jpampuero/sem2dpack): spectral element method for 2D wave propagation and fracture dynamics, with emphasis on computational seismology and earthquake source dynamics, from jpampuero et al.

[Specfem3D](https://github.com/geodynamics/specfem3d): simulates acoustic (fluid), elastic (solid), coupled acoustic/elastic, poroelastic or seismic wave propagation in any type of conforming mesh of hexahedra (structured or not.), from geodynamics

[Telewavesim](https://github.com/paudetseis/Telewavesim): teleseismic body wave modeling through stacks of (submarine/anisotropic) layers, by Pascal Audet


### Earthquake Location, Source, and Hazard

[AHMS-IRRIG](https://github.com/JiangCong1990/AHMS-IRRIG): Atmospheric and Hydrological Modelling System integrated IRRigation module, associated with the paper [A regional hydrological model for arid and semi-arid river basins with consideration of irrigation](https://www.sciencedirect.com/science/article/abs/pii/S1364815222002316), by Cong Jiang et al., 
Environmental Modelling & Software (2022)

[AmplitudeSourceLocation](https://github.com/mogiso/AmplitudeSourceLocation): package containing the Amplitude Source Location method using depth-dependent 1-D velocity structure and 3-D attenuation structure, relative source location method using seismic amplitudes, and relative source location method using arrival times of seismic waves. Associated paper: Ogiso, M. and K. Yomogida (2021), [Estimation of Relative source locations from seismic amplitude: application to earthquakes and tremors at Meakandake volcano, eastern Hokkaido, Japan](https://earth-planets-space.springeropen.com/articles/10.1186/s40623-021-01366-8), Earth, Planets and Space, 73:29

[CoulombAnalysis](https://github.com/jjwangw/CoulombAnalysis): computes Coulomb stress changes induced by earthquakes, by jjwangw

[DC3D.f90](https://github.com/hydrocoast/DC3D.f90): calculates displacement and its space derivative at an arbitrary point on the surface or inside of the semi-infinite medium due to a point source (DC3D0) or a finite rectangular fault (DC3D) based on the formulation by Okada (1992) [Bull. Seism. Soc. Am., 82, 1018-1040]. Translated to free source form by Takuya Miyashita.

[defmod-swpc](https://github.com/Chunfang/defmod-swpc): fault rupture (defmod) and wave propagation (swpc), by Chunfang

[EQdyna](https://github.com/dunyuliu/EQdyna): parallel finite element software to simulate earthquake spontaneous dynamic rupture, seismic wave propagation and high frequency deterministic ground motions, by Dunyu Liu. It focuses on simulating earthquakes on geometrically complex fault systems with other heterogeneities in mind.

[EXSIM](https://github.com/GFZ-Centre-for-Early-Warning/exsim): stochastic finite-fault program, as modified by Karen Assatourians and Gail Atkinson. Associated paper: [Stochastic Finite-Fault Modeling Based on a Dynamic Corner Frequency (2005)](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/95/3/995/103115/Stochastic-Finite-Fault-Modeling-Based-on-a),  Bulletin of the Seismological Society of America

[fd3d_tsn_pt](https://github.com/fgallovic/fd3d_tsn_pt): earthquake dynamic source inversion by parallel tempering, by fgallovic and valelu

[GrowClust](https://github.com/dttrugman/GrowClust): program for the relative relocation of earthquake hypocenters based on waveform cross-correlation data, by dttrugman and sean0921

[Halfspace deformation (hdef)](https://github.com/mherman09/Hdef): forward calculation of displacements, strains, and stresses in an elastic half-space. The sources are fault slip models, using the solutions derived in Okada (1992) and in Meade (2007).

[hashwrap](https://github.com/mikehagerty/hashwrap): Python wrapper by Mike Hagerty of [HASHv1.2 Fortran library](https://www.usgs.gov/node/279393). An associated paper is Hardebeck, Jeanne L. and Peter M. Shearer, [Using S/P Amplitude Ratios to Constrain the Focal Mechanisms of Small Earthquakes](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/93/6/2434/120968/Using-S-P-Amplitude-Ratios-to-Constrain-the-Focal), Bulletin of the Seismological Society of America, 93, 2434-2444, (2003).

[HAZ](https://github.com/abrahamson/HAZ): Probabilistic Seismic Hazard Analysis, by Norm Abrahamson

[hbi](https://github.com/sozawa94/hbi): multi-dimensional earthquake cycle simulation code based on Boundary Element Method with H-matrices, associated with the paper by So Ozawa, Akihiro Ida, Tetsuya Hoshino, Ryosuke Ando (2023), [Large-scale earthquake sequence simulations of 3D geometrically complex faults using the boundary element method accelerated by lattice H-matrices](https://academic.oup.com/gji/article-abstract/232/3/1471/6750234), Geophysical Journal International,232 (3), 1471-1481

[HYPO3D](https://github.com/firbas/hypo3d): program to determine the hypocenter and magnitude of local earthquakes, by Milan Werl and Petr Firbas. It solves earthquake location within a 3-dimensional velocity model.

[HypoDD](https://github.com/fwaldhauser/HypoDD): program package associated with paper [A Double-Difference Earthquake Location Algorithm: Method and Application to the Northern Hayward Fault, California](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/90/6/1353/120565/A-Double-Difference-Earthquake-Location-Algorithm), by Felix Waldhauser and William L. Ellsworth, Bulletin of the Seismological Society of America (2000)

[hypoellipse](https://github.com/INGV/hypoellipse): determines hypocenters and magnitudes of near regional earthquakes and the ellipsoids that enclose the 68-percent confidence volumes of the computed hypocenters. HYPOELLIPSE was developed to meet the needs of U.S. Geological Survey (USGS) scientists studying crustal and sub-crustal earthquakes recorded by a sparse regional seismograph network. 

[HypoInverse](https://github.com/BORONG-SEIS/HypoInverse): program that processes files of seismic station data for an earthquake (like p wave arrival times and seismogram amplitudes and durations) into earthquake locations and magnitudes, by Fred W. Klein, updated for use in [QuakeFlow](https://github.com/AI4EPS/QuakeFlow)

[HypoTremorMCMC](https://github.com/akuhara/HypoTremorMCMC): associated preprint: [Locating tectonic tremors with uncertainty estimates: Time- and amplitude-difference optimization, wave propagation-based quality control, and Bayesian inversion](https://eartharxiv.org/repository/view/5256/)(2023) by Takeshi Akuhara et al.

[isola](https://github.com/esokos/isola): moment tensor retrieval software, a combination of Matlab graphic user interface (by E. Sokos) and Fortran codes (by J. Zahradník), intended for a transparent and detailed manual processing of selected events (earthquakes)

[k223d](https://github.com/s-murfy/k223d): produces fractal stochastic slip distributions on non-planar faults that are described by triangular mesh, by Shane Murphy. The program will also provide the rupture time for each location on the fault plane for a given nucleation location and rupture velocity. Also [StrikeSlipDef](https://github.com/s-murfy/StrikeSlipDef) to calculate surface displacement due to a slowly propagating earthquake source.

[LinSlipInv](https://github.com/fgallovic/LinSlipInv): Linear multi time-window earthquake slip inversion with k^-2 smoothing, by Frantisek Gallovic. Suite of codes for linear slip inversions and resolution analysis.

[nshmp-haz-fortran](https://github.com/usgs/nshmp-haz-fortran): code for the National Seismic Hazard Mapping Project, by Peter Powers et al.

[okada_wrapper](https://github.com/tbenthompson/okada_wrapper): MATLAB and Python wrappers by Ben Thompson for the Okada DC3D0 point source and the DC3D rectangular dislocation surface Fortran subroutines

[Potency Density Tensor Inversion (PDTI)](https://github.com/yujiyagi/pdti_public_version): an associated paper is [Potency density tensor inversion of complex body waveforms with time-adaptive smoothing constraint](https://academic.oup.com/gji/article/231/1/91/6584392), by Shinji Yamashita et al., <i>Geophysical Journal International</i> (2022)

[Quasi-DYNamic earthquake simulator: qdyn](https://github.com/ydluo/qdyn): boundary element software to simulate earthquake cycles (seismic and aseismic slip on tectonic faults) under the quasi-dynamic approximation (quasi-static elasticity combined with radiation damping) on faults governed by rate-and-state friction and embedded in elastic media, by Yingdi Luo et al.

[REAL](https://github.com/Dal-mzhang/REAL): Rapid Earthquake Association and Location, by Dal-mzhang


### Seismic Tomography, Inversion, and Data Processing

[3dVarBio](https://github.com/inogs/3dVarBio): variational method for data assimilation, associated with the paper [Parallel implementation of a data assimilation scheme for operational oceanography: The case of the MedBFM model system](https://www.sciencedirect.com/science/article/pii/S0098300418302334), by A. Teruzzi et al., <i>Computers & Geosciences</i> (2019)

[beamforming](https://github.com/jdassink/beamforming): seismo-acoustic array processing routines, by Jelle Assink. An associated paper is [Fast Frequency‐Wavenumber Analysis and Fisher Signal Detection in Real‐Time Infrasonic Array Data Processing](https://academic.oup.com/gji/article/26/1-4/279/587029) (1971), by Smart, E. and Flinn, E. A., Geophysical Journal of the Royal Astronomical Society, 26: 279-284.

[DC](https://github.com/ejimeneztejero/DC): code associated with paper [Downward continuation of marine seismic reflection data: an undervalued tool to improve velocity models](https://academic.oup.com/gji/article/230/2/831/6539333), by Clara Estela Jimenez-Tejero et al., Geophysical Journal International (2022)

[DiallelX](https://github.com/ShiroHirano/DiallelX): approximates Network Cross-Correlation coefficients (NCCs) among multiple continuous records and template waveforms observed at multiple seismic stations, by Shiro Hirano. The results, relatively less accurate but sufficient to find new seismic events, are obtained several-fold faster than a conventional scheme.

[DSM Kernel Suite](https://github.com/IPGP/DSM-Kernel): calculates 3D finite frequency Fréchet sensitivity kernels (or 3D waveform partial derivatives) for 1D reference Earth models using Direct Solution Method, by Nobuaki Fuji et al. It consists of forward and back propagated strain Green's function calculation in a 2D plane, cross correlations of forward and back propagated wavefields to obtain sensitivity kernels.

[flexwin](https://github.com/geodynamics/flexwin): automates the time-window selection problem for seismologists, by Alessia Maggi. It operates on pairs of observed and synthetic single component seismograms, defining windows that cover as much of a given seismogram as possible, while avoiding portions of the waveform that are dominated by noise.

[FMTT_Parallel](https://github.com/nqdu/FMTT_Parallel): parallel version of [FMTT](http://www.iearth.org.au/codes/FMTT): Fast Marching Teleseismic Tomography, from nqdu

[ForAdjoint](https://github.com/xumi1993/ForAdjoint): high-performance library for calculating adjoint sources in seismic waveform inversion, providing efficient implementations of various misfit functions and their corresponding adjoint sources, by Mijian Xu

[ForRF](https://github.com/xumi1993/ForRF): time iterative deconvolution of receiver functions, by Mijian Xu, obtaining results close to [Seispy](https://github.com/xumi1993/seispy)

[fwin](https://github.com/tktmyd/fwin): module for reading seismic waveform data in [WIN](https://wwweic.eri.u-tokyo.ac.jp/WIN/) and WIN32 formats, by Takuto Maeda

[JDSurfg](https://github.com/nqdu/JDSurfG): Joint Inversion of Direct Surface Wave Tomography and Bouguer Gravity, by nqdu

[Los Alamos TravelTime package based on Eikonal equation (LATTE)](https://github.com/lanl/latte_traveltime): package for traveltime computation, tomography and source location in 2D/3D isotropic acoustic/elastic media, by Kai Gao and Ting Chen

[MCDisp](https://github.com/xin2zhang/MCDisp): surface wave dispersion curve inversion using Monte Carlo sampling. The 1d modal approximation code used to compute dispersion curves is from [Computer Programs in Seismology](http://www.eas.slu.edu/eqc/eqccps.html). This package by xin2zhang provides a Python interface for the original Fortran code. 

[MCTomo](https://github.com/xin2zhang/MCTomo): 3D Monte Carlo tomography package using reversible jump McMC method and 3D Voronoi tessellation, by Xin Zhang and Andrew Curtis

[OBS_Trans_Inv](https://github.com/jhzhang711/OBS_Trans_Inv): seismological transdimensional Bayesian inversion tools for ocean bottom seismometers (OBS) in marine environments, by jhzhang711

[Random Geological Model Generation package (RGM)](https://github.com/lanl/rgm): generates realistic random geological models, including seismic images, faults, relative geological time (seismic horizons), and salt bodies, via a multi-randomization method, by Kai Gao and Ting Chen. The generated models can be used to train machine learning models, e.g., [MTI-MTR](https://github.com/lanl/mtl).

[SEIS_FILO](https://github.com/akuhara/SEIS_FILO): SEISmological transdimensional inversion tools for Flat and Isotropic Layered structure in the Ocean, by akuhara

[seismicgradiometry](https://github.com/mogiso/seismicgradiometry): code for seismic gradiometry (wave gradiometry), by Masashi Ogiso

[seismo-fortran](https://github.com/anowacki/seismo-fortran): utility modules for dealing with generally-anisotropic elastic constants and other geophysics problems, by Andy Nowacki

[seismo_tools](https://github.com/avillasenorh/seismo_tools): utilities for working with seismological data formats, seismic catalogs, and other common tasks such as calculating distances, computing arrival times, displaying seismograms, etc., by Antonio Villaseñor

[Shear-wave birefringence analysis (SHEBA)](https://github.com/jwookey/sheba): code associated with Wüstefeld, A.; Al-Harrasi, O.; Verdon, J.; Wookey, J. and Kendall, J-M. (2010) "A strategy for automated analysis of passive microseismic data to image seismic anisotropy and fracture characteristics", Geophysical Prospecting, vol 58, 755–773, DOI:10.1111/j.1365-2478.2010.00891.x

[Surface wave Adjoint Travel-time Tomography (SurfATT-iso)](https://github.com/xumi1993/SurfATT-iso): package for surface wave travel-time tomography, which is designed to invert surface wave travel-time data for 2D/3D isotropic or azimuthal anisotropic velocity structures. An associated paper is [Topography-Incorporated Adjoint-State Surface Wave Traveltime Tomography: Method and a Case Study in Hawaii](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2023JB027454), by Shijie Hao et al., Journal of Geophysical Research: Solid Earth (2024).

[Surface Wave Multipathing (swmp)](https://github.com/JuergHauser/swmp): surface wave multipathing ray tracing code, associated with paper Hauser, J., Sambridge, M. and Rawlinson, N. (2008). [Multiarrival wavefront tracking and its applications](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2008GC002069). Geochem. Geophys. Geosyst., 9(11), Q11001

[SurfTomo](https://github.com/caiweicaiwei/SurfTomo): direct inversion of surface wave dispersion data, by caiweicaiwei

[WIN2PhaseNet](https://github.com/rintr-suzuki/WIN2PhaseNet): tool to make data for prediction and training of [PhaseNet: A deep-neural-network-based seismic arrival-time picking method](https://academic.oup.com/gji/article/216/1/261/5129142) (Zhu and Beroza, 2019) from WIN/WIN32 format waveform file and pick list


### Gravity, Magnetics, and Electromagnetics

[2DGeoHF](https://github.com/MRLintern/2DGeoHF): object-oriented multithreaded (via the OpenMP API) solver for 2D heat diffusion through different geological materials (rock types), by Matthew Lintern-Monro

[elfe3D](https://github.com/emsig/elfe3D): 3D forward modelling code that can simulate electric and magnetic field responses from frequency-domain controlled-source electromagnetic setups, associated with the paper [Efficient goal-oriented mesh refinement in 3-D finite-element modelling adapted for controlled source electromagnetic surveys](https://academic.oup.com/gji/article/227/3/1624/6317613), by Paula Rulff et al., Geophysical Journal International (2021)

[gravity-modelling-with-polynomial-density](https://github.com/Yonfou/gravity-modelling-with-polynomial-density): 3D Large-scale Gravitational Modelling Based on Tesseroids with a Polynomial Density of Arbitrary Degree in depth, by Fang Ouyang and Longwei Chen

[gravmod3d](https://github.com/ofmla/gravmod3d): 3D forward modeling of bodies discretized by rectangular prisms with parabolic density contrast, an implementation by Oscar Mojica of the three-dimensional gravity modeling with parabolic density contrast presented in the paper [3-D forward gravity modeling of basement interfaces above which the density contrast varies continuously with depth](https://www.sciencedirect.com/science/article/abs/pii/S0098300401000802) by V. Chakravarthi et al., Computers & Geosciences (2002)

[GROWTH-23](https://github.com/josefern/GROWTH-23): integrated code for inversion of complete Bouguer gravity anomaly or temporal gravity changes, by Jose Fernandez

[GROWTH_3.0](https://github.com/josefern/GROWTH_3.0_software): 3-D gravity inversion tool based on exploration of model possibilities. Associated paper: Camacho, A.G. and Fernandez, J. (2019). [Modeling 3D free-geometry volumetric sources associated to geological and anthropogenic hazards from space and terrestrial geodetic data](https://www.mdpi.com/2072-4292/11/17/2042). Remote Sens., 11(17), 2042    

[Heavy-review](https://github.com/jkennedy-usgs/heavy-review): calculates the change in gravity caused by the change in groundwater storage as predicted by a [MODFLOW](https://github.com/MODFLOW-USGS/modflow6) groundwater-flow model, by Jeff Kennedy. Gravity change is calculated relative to the initial time step at user-specified locations (e.g., measurement locations).

[P223_Public](https://github.com/dwannetts/P223_Public): extensive body of EM (electromagnetic) modelling and inversion programs used by the minerals, environmental and defence industries for planning and interpreting EM surveys, and for the development of new EM exploration instruments. An associated paper is [Practical 3D EM inversion – the P223F software suite](https://www.tandfonline.com/doi/abs/10.1071/ASEG2007ab114), by Art Raiche et al., <i>Exploration Geophysics</i> (2007).

[sfd_excmg](https://github.com/eqfwrg424535/sfd_excmg): code for large-scale MT (magnetotelluric) forward modeling using extrapolation multigrid method, associated with the paper [An efficient cascadic multigrid method combined with regularization technique for 3-D electromagnetic finite-element anisotropic modeling.](https://library.seg.org/doi/abs/10.1190/geo2023-0702.1), by Kejia Pan et al., Geophysics (2024)

[Tomofast-x v.1.6](https://github.com/TOMOFAST/Tomofast-x): parallel inversion platform to run single domain or joint inversion (gravity and magnetic data), by V. Ogarko, J. Giraud, R. Martin and M. Jessell. It can use local weighting of gradient regularization function, global and local petrophysical constraints (Gaussian mixture model and multiple disjoint bound constraints).


### Geodesy, Tides, and Sea Level

[FastIsostasy](https://github.com/palma-ice/FastIsostasy): model that regionally computes the glacial isostatic adjustment (GIA), as described in [Swierczek-Jereczek et al.](https://egusphere.copernicus.org/preprints/2023/egusphere-2023-2869/) (2024). It approximates the gravitational response, accounts for the resulting heterogeneity of the sea-surface height and computes the evolution of masks (continent, ocean, floating ice, grounded ice), as well as the load anomalies applied upon the solid Earth.

[HarmonicanalysisTideLoad](https://github.com/zcyphygeodesy/HarmonicanalysisTideLoad): codes for spherical harmonic analysis on tidal constants and modelling, by Chuanyin Zhang. The author has many other codes for geodesy.

[isostasy](https://github.com/palma-ice/isostasy): stand-alone model of regional glacial isostatic adjustment, by Alex Robinson and Jan Swierczek-Jereczek

[PRIDE-PPPAR](https://github.com/PrideLab/PRIDE-PPPAR): GPS PPP ambiguity resolution from PrideLab. Reference: Geng, J., Chen, X., Pan, Y., Mao, S., Li, C., Zhou, J., Zhang, K. (2019b) PRIDE PPP‑AR: an open‑source software for GPS PPP ambiguity resolution. GPS Solutions 23:91 doi:10.1007/s10291-019-0888-1.

[pygtide](https://github.com/hydrogeoscience/pygtide): Python module that wraps around [ETERNA PREDICT 3.4](http://igets.u-strasbg.fr/soft_and_tool.php) which is compiled from Fortran into an executable using f2py. The original ETERNA PREDICT 3.3 was written by H.-G. Wenzel in a mix of Fortran 77 and 90.

[PySolid](https://github.com/insarlab/PySolid): Python wrapper for the Fortran program solid to compute solid Earth tides. Solid Earth tides introduces very long spatial wavelength range components in SAR/InSAR observations, as shown in the Sentinel-1 data with regular acquisitions and large swaths (Fattahi et al., 2020).

[rsl](https://github.com/Guymer/rsl): maps the effects of rising sea levels on Great Britain, by Guymer

[SealEveL EquatioN solver (SELEN)](https://github.com/geodynamics/selen): numerical solution of the Sea Level Equation (SLE) for a spherical, layered, rotating Earth with viscoelastic rheology, by Eric Heien et al.

[trnfsp3n](https://github.com/Geo-Linux-Calculations/trnfsp3n): Fortran 77 code for transforming GPS orbit files in SP3 format between different realizations of ITRF's, from Geo-Linux-Calculations


### Geodynamics and Tectonics

[(T)emperature, Heat Flow (Q), (Tec)tonics (tqtec)](https://github.com/mherman09/tqtec): calculates the one-dimensional transient thermal field for an area that experiences processes occurring at tectonic plate boundaries, by Matthew Herman et al. The package includes tools for estimating thermochronologic observables corresponding to the temperature history.

[1D3CSEM](https://github.com/elifo/1D3CSEM): one-dimensional (1D) three-component (3C) spectral element modeling (SEM) of seismic wave propagation in nonlinear media with pore-pressure effects, by Elif Oral, extending a code by Elise Delavaud

[Calypso](https://github.com/geodynamics/calypso): performs magnetohydrodynamics (MHD) simulation in a rotating spherical shell, modeled as Boussinesq fluid driven by thermal or compositional buoyancy, by Hiro Matsui

[ConMan](https://github.com/geodynamics/conman): finite element program for the solution of the equations of incompressible, infinite-Prandtl number convection in two dimensions, by Scott King et al.

[geoflac](https://github.com/tan2/geoflac): code for lithospheric scale geodynamics, by Eh Tan et al.

[Pecube_D](https://github.com/willi-kappler/Pecube_D): version of [Pecube](https://esdynamics.geo.uni-tuebingen.de/wiki/index.php/modeling/50-pecube-table-of-contents) 3D thermal model that tracks exhumed sample cooling histories and calculated predicted cooling ages, by Todd Ehlers et al. It also allows for the simulation of topographic evolution and is (optionally) coupled with the CASCADE surface process model.

[pizza](https://github.com/magic-sph/pizza): high-performance numerical code for quasi-geostrophic and non-rotating convection in a 2-D annulus geometry, by Thomas Gastine et al. pizza solves for the Navier-Stokes equation including Coriolis force coupled with a temperature equation and/or an equation for the chemical composition under the Boussinesq approximation.

[Plasti](https://github.com/geodynamics/plasti): 2-D ALE (Arbitrary Lagrangian Eulerian) code by Sean Willett and Chris Fuller. [Reference](https://pubs.geoscienceworld.org/gsa/geology/article-abstract/34/2/65/129453/Formation-of-forearc-basins-and-their-influence-on):  Fuller, C.W., Willett, S.D. and Brandon, M.T., 2006. Formation of forearc basins and their influence on subduction zone earthquakes. Geology, 34: 65-68.

[relax](https://github.com/geodynamics/relax): implements a semi-analytic Fourier-domain solver and equivalent body forces to compute quasi-static relaxation of stress perturbation, from geodynamics

[ShellSet](https://github.com/JonBMay/ShellSet): parallel dynamic neotectonic modelling, by Jon B. May, Peter Bird, and Michele M. C. Carafa


### Volcanology, Petrology, and Geochemistry

[Atmospheric Lagrangian dispersion (ATLASFlor)](https://github.com/ATLASFlor/ATLAS-1.0): atmospheric dispersion model tailored to volcanic tephra/ash particles, by Reckziegel Florencia et al.

[Diagenetic_model_LHeureux_2018](https://github.com/astro-turing/Diagenetic_model_LHeureux_2018): code by Johannes Hidding et al. for the model of the paper [Diagenetic Self-Organization and Stochastic Resonance in a Model of Limestone-Marl Sequences](https://onlinelibrary.wiley.com/doi/10.1155/2018/4968315), by Ivan L'Heureux, Geofluids (2018)

[iron-magma](https://github.com/charlesll/iron-magma): calculates the redox state of iron in magmas, by Roberto Moretti and Charles Le Losq. Also [sulfur-magma](https://github.com/charlesll/sulfur-magma), associated with the paper Moretti, R., & Ottonello, G. (2005). [Solubility and speciation of sulfur in silicate melts: The Conjugated Toop-Samis-Flood-Grjotheim (CTSFG) model](https://www.sciencedirect.com/science/article/abs/pii/S0016703704006933). Geochimica et Cosmochimica Acta and [water-speciation-magma](https://github.com/charlesll/water-speciation-magma) associated with paper Moretti, R., Le Losq, C., and Neuville, D.R. (2014) [The amphoteric behavior of water in silicate melts from the point of view of their ionic-polymeric constitution](https://www.sciencedirect.com/science/article/abs/pii/S0009254113005895). Chemical Geology

[Perple_X](https://github.com/jadconnolly/Perple_X): programs for calculating phase diagrams, manipulating thermodynamic data, and modeling equilibrium phase fractionation and reactive transport, by James A. D. Connolly

[PLUME-MoM-TSM](https://github.com/demichie/PLUME-MoM-TSM): solves the equations for a steady-state integral volcanic plume model, describing the rise in the atmosphere of a mixture of gas and volcanic ash during an eruption, by Mattia de' Michieli Vitturi. The model describes the steady-state dynamics of a plume in a 3-D coordinate system, and the two-size moment (TSM) method is adopted to describe changes in grain-size distribution along the plume associated with particle loss from plume margins and with particle aggregation. 

[SCEPTER](https://github.com/cdr-laboratory/SCEPTER): reaction-transport code for simulating carbon dioxide removal through enhanced rock weathering, from Carbon Dioxide Removal Lab

[Theriak-Domino](https://github.com/Theriak-Domino/theriak-domino): calculate and plot thermodynamic functions, equilibrium assemblages and rock-specific equilibrium assemblage diagrams, by Christian de Capitani

[VolcGases](https://github.com/Nicholaswogan/VolcGases): Python wrapper to a Fortran program that calculates the gases produced by a volcano, by Nick Wogan. [Reference](https://iopscience.iop.org/article/10.3847/PSJ/abb99e/meta): "Abundant Atmospheric Methane from Volcanism on Terrestrial Planets Is Unlikely and Strengthens the Case for Methane as a Biosignature", by Nicholas Wogan, Joshua Krissansen-Totton, and David C. Catling, Published 2020 October 29, The Planetary Science Journal, Volume 1, Number 3


### Geomorphology, Landslides, and Mass Flows

[Anura3D_OpenSource](https://github.com/Anura3D/Anura3D_OpenSource): numerical modelling of large deformations and soil–water–structure interaction using the material point method (MPM)

[Continuous Runoff and Erosion Hillslope model with DYnamic Surface properties (CREHDYS)](https://github.com/timoclement/CREHDYS): an associated thesis is [Effectiveness of conservation cropping practices in mitigating runoff, soil erosion, and pesticide surface losses in Northwestern Europe](https://dial.uclouvain.be/pr/boreal/object/boreal:299341), by Timothée Clement

[D-Claw](https://github.com/geoflows/D-Claw): numerical software for modeling granular-fluid flows. It is built on top of Clawpack (clawpack.org), and is an extension and generalization of the shallow-water code GeoClaw (geoclaw.org), which includes algorithms for general shallow earth-surface flows.

[dep](https://github.com/dailyerosion/dep): Iowa State University Daily (Soil) Erosion Project

[Fast Shallow Landslide Assessment Model (fslam)](https://github.com/EnGeoModels/fslam): applies the infinite slope theory at regional scale to identify potentially unstable areas, by Marcel Hürlimann and Vicente Medina, part of the SMuCPhy (Slope mass-wasting under climate change) project

[fastscapelib-fortran](https://github.com/fastscape-lem/fastscapelib-fortran): Fortran (+ Python bindings) library of efficient algorithms for landscape evolution modeling, by Benoit Bovy et al.

[iHydroSlide3D](https://github.com/GuodingChen/iHydroSlide3D): parallelized and modular modeling software for regional hydrologic processes and landslides simulation and prediction. An associated paper is [iHydroSlide3D v1. 0: an advanced hydrological–geotechnical model for hydrological simulation and three-dimensional landslide prediction](https://gmd.copernicus.org/articles/16/2915/2023/), by Guoding Chen et al., <i>Geoscientific Model Development</i> (2023).

[IMEX_SfloW2D](https://github.com/demichie/IMEX_SfloW2D): models shallow water granular flows over digital elevation models (DEMs) of natural terrain, with the friction forces described by the Voellmy-Salm rheology, by Mattia de' Michieli Vitturi. The system is described by an hyperbolic system of partial differential equations with relaxation and source terms.

[Kestrel](https://github.com/jakelangham/kestrel): simulates sediment-laden Earth surface flows, such as debris flows, landslides and flash flooding. An associated preprint is [Simulating shallow morphodynamic flows on evolving topographies](https://arxiv.org/abs/2306.16185), by Jake Langham et al., (2023).

[Modified_Cam_Clay_Potts](https://github.com/CriticalSoilModels/Modified_Cam_Clay_Potts): [Modified cam clay](https://doc.comsol.com/5.5/doc/com.comsol.help.sme/sme_ug_theory.06.31.html#3443214) with Mohr-Coulomb surface in the deviatoric plane, from CriticalSoilModels. Also [Strain_Rate_Mohr_Coulomb](https://github.com/CriticalSoilModels/Strain_Rate_Mohr_Coulomb), associated with the paper [Constitutive modelling of non-cohesive soils under high-strain rates: a consistency approach](https://www.icevirtuallibrary.com/doi/10.1680/jgeot.21.00192) by Luis E. Zambrano-Cruzatty et al., <i>Géotechnique</i> (2024).

[SIBERIA](https://github.com/csdms-contrib/siberia): simulates the evolution of landscapes under the action of runoff and erosion over long times scales. An associated publication is Hancock, G.R.; Gibson, Abraham; Wells, T.; 2021. [Hillslope erosion in a grassland environment: Calibration and evaluation of the SIBERIA landscape evolution model](https://onlinelibrary.wiley.com/doi/10.1002/esp.5060). Earth Surface Processes and Landforms, 46, 728–743

[SPHERA](https://github.com/AndreaAmicarelliRSE/SPHERA): Lagrangian Computational Fluid Dynamics (LCFD) - Smoothed Particle Hydrodynamics (SPH) research code by 
Andrea Amicarelli et al. Applications: subcatchment flash floods and fast landslides for the safety of hydroelectric plants, electrical substations and electricity pylons.

[SW_VAR_DENS_MODEL](https://github.com/demichie/SW_VAR_DENS_MODEL): model shallow gas-particles flows over digital elevation models (DEMs) of natural terrain, by demichie. The model solves for the conservation equations (mass,momentum,energy) of the mixture, and accounts for sedimentation, erosion, friction and entrainment. 


### Tsunamis

[Automatic Numerical Tsunami Initial conditions: on-the-Fly rupture Areas and earthquake Scenarios (ANTI-FASc)](https://github.com/antonioscalaunina/ANTI-FASc): software enabling the fast computation of large ensembles of slip distributions on complex non-planar fault interfaces such as the subducting plates. An associated paper is [Probabilistic tsunami forecasting for early warning](https://www.nature.com/articles/s41467-021-25815-w), by J. Selva et al., Nature Communications (2021).

[geoclaw](https://github.com/clawpack/geoclaw): specialized version of some Clawpack and AMRClaw routines that have been modified to work well for certain geophysical flow problems. Currently the focus is on 2d depth-averaged shallow water equations for flow over varying topography.

[JAGURS](https://github.com/jagurs-admin/jagurs): tsunami simulation code solving linear/nonlinear long-wave/Boussinesq equations with/without effects of elastic deformation of the Earth due to tsunami load and vertical profile of seawater density stratification. This code was parallelized by using OpenMP and MPI.

[Orchestrator-TSDHN (picv-2025)](https://github.com/totallynotdavid/picv-2025): tool for estimating distant source tsunami parameters using numerical simulations, by David. It combines the TSDHN model in Fortran with an API in Python that processes initial seismic data, such as earthquake location and magnitude, to calculate variables such as: seismic rupture dimensions, seismic moment and crustal displacement.

[PCOMCOT2.1](https://github.com/yifanzhu-fluid/PCOMCOT2.1): high-efficiency parallel computer program for simulating nonlinear dispersive tsunami waves that can simulate earthquake tsunamis and general free surface water waves. An associated paper is [High-resolution tsunami hazard assessment for the Guangdong-Hong Kong-Macao Greater Bay Area based on a non-hydrostatic tsunami model](https://link.springer.com/article/10.1007/s11430-023-1300-9), by Yifan Zhu et al., <i>Science China Earth Sciences</i> (2024).

[tsunami](https://github.com/modern-fortran/tsunami): parallel tsunami simulator. Companion running example from book [Modern Fortran: Building Efficient Parallel Applications](https://www.manning.com/books/modern-fortran)


### Ocean Circulation and Physical Oceanography

[A-New-BellHope](https://github.com/A-New-BellHope/bellhop): mirror of the original Fortran BELLHOP/BELLHOP3D underwater acoustics simulators, with numerical properties and robustness improved and bugs fixed. These changes were made in support of the multithreaded C++/CUDA version of BELLHOP/BELLHOP3D: bellhopcxx/bellhopcuda

[Advanced Lake Biogeochemistry Model (ALBM)](https://github.com/tanzeli1982/ALBM): one-dimensional process-based lake biogeochemistry model that was developed by Zeli Tan to predict the response of lake thermal and carbon dynamics and water quality to environmental changes (Tan et al., 2015, 2017, 2018)

[Bergen Layered Ocean Model (BLOM)](https://github.com/NorESMhub/BLOM): ocean component of the Norwegian Earth System Model. Includes the ocean biogeochemistry model iHAMOCC.

[buoyant-tracers](https://github.com/jmeach97/buoyant-tracers): code for buoyant tracer simulations, by jmeach97

[caneill-et-al-JPO-nemo-transition-zone](https://github.com/rcaneill/caneill-et-al-JPO-nemo-transition-zone): code associated with paper Caneill, R., Roquet, F., Madec, G., and Nycander, J. (2022). [The polar transition from alpha to beta regions set by a surface buoyancy flux inversion.](https://journals.ametsoc.org/configurable/content/journals$002fphoc$002f52$002f8$002fJPO-D-21-0295.1.xml?t:ac=journals%24002fphoc%24002f52%24002f8%24002fJPO-D-21-0295.1.xml), Journal of Physical Oceanography.

[CDFTOOLS](https://github.com/meom-group/CDFTOOLS): analysis and diagnostics on NEMO ocean model output, from meom-group

[compute_fsle_ftlv](https://github.com/dcortales/compute_fsle_ftlv): module for computation of Lagrangian trajectories, Finite-Time Lagrangian Vorticity (FTLV) and Finite-Size Lyapunov Exponents (FSLE), by Diego Cortes Morales and Ismael Hernandez Carrasco

[CVMix-src](https://github.com/CVMix/CVMix-src): robust and flexible library for parameterizing ocean vertical mixing processes, by Michael Levy et al.

[domain-tools](https://github.com/COSIMA/domain-tools): code and tools to edit and manipulate ocean model grids and topographies, from COSIMA

[ECCOv4-Configurations](https://github.com/ECCO-GROUP/ECCO-v4-Configurations): documentation and model configuration files for official releases of the ECCO version 4 ocean and sea-ice state estimates, by Ou Wang et al. Model configuration files allow users to reproduce the state estimate or conduct new simulation experiments.

[FEOTS](https://github.com/lanl/FEOTS): Fast Equilibration of Ocean Tracers, by Joe Schoonover et al.

[Finite Volume Community Ocean Model (FVCOM)](https://github.com/FVCOM-GitHub/FVCOM): designed to explore and simulate the physical, biological, geological, and chemical interaction processes over estuarine to global scales, particularly for regions characterized by irregular complex coastlines, islands, inlets, creeks, inter-tidal zones, and steep bottom topography, from the Marine Ecosystem Dynamics Modeling Laboratory.

[FlowSieve_Fortran](https://github.com/raickhr/FlowSieve_Fortran): code for performing coarse-graining operations on a spherical surface. The approach is based on the methodology presented in the paper [Convolutions on the Sphere: Commutation with Differential Operators](https://link.springer.com/article/10.1007/s13137-019-0123-9), by Hussein Aluie, GEM - International Journal on Geomathematics, 10(1), 2019.

[General Ocean Turbulence Model](https://github.com/gotm-model/code): one-dimensional water column model for marine and limnological applications. It is coupled to a choice of traditional as well as state-of-the-art parameterisations for vertical turbulent mixing.

[GSW-Fortran](https://github.com/TEOS-10/GSW-Fortran): Gibbs-SeaWater Oceanographic Toolbox in Fortran, by Glenn Hyland et al.

[HYbrid Coordinate Ocean Model (HYCOM)](https://github.com/HYCOM/HYCOM-src): data-assimilative hybrid isopycnal-sigma-pressure (generalized) coordinate ocean model, with objectives of three-dimensional depiction of the ocean state at fine resolution in real time, provision of boundary conditions for coastal and regional models, and provision of oceanic boundary conditions for a global coupled ocean-atmosphere prediction model

[LTRANS_microplastics](https://github.com/lsuocean/LTRANS_microplastics): code associated with paper J.-H. Liang et al., [Including the Effects of Subsurface Currents on Buoyant Particles in Lagrangian Particle Tracking Models: Model Development and its Application to the Study of Riverborne Plastics over the Louisiana/Texas Shelf](https://www.sciencedirect.com/science/article/abs/pii/S1463500321001323). Ocean Modelling (2021).

[MOM6](https://github.com/NOAA-GFDL/MOM6): Modular Ocean Model, from NOAA-GFDL

[NEMO-examples](https://github.com/NEMO-ocean/NEMO-examples): simple configurations to study specific oceanic physical processes and be used as a tool for training

[NM-CT](https://github.com/tuhouwang/NM-CT): Fortran and Matlab codes for the paper "A Chebyshev-Tau spectral method for normal modes of underwater sound propagation with a layered marine environment", by H. Tu, Y. Wang, Q. Lan et al.

[Oceanic Regional Circulation and Tide Model (ORCTM)](https://github.com/HuangOCEAN02/ORCTM): code that by including nonhydrostatic dynamics can numerically reproduce Internal Solitary Waves (ISWs) dynamics, by HaoHuang

[Oil Spill Evaluation and Response Integrated Tool (OSERIT-drift)](https://github.com/naturalsciences/OSERIT-drift): Lagrangian tracking model to simulate drift at sea, from the Royal Belgian Institute of Natural Sciences. This version is able to simulate it with current, wind and waves.

[omuse](https://github.com/omuse-geoscience/omuse): Oceanographic MUltipurpose Software Environment is a package to conduct numerical experiments in oceanography and other Earth sciences.

[pyOM2](https://github.com/ceden/pyOM2): ocean circulation model with Fortran and Python front end, by ceden

[sailing](https://github.com/ntu-as-cooklab/sailing): sailing simulation based on CFSR wind and ocean current data, from ntu-as-cooklab. The goal is to simulate the sailing route of a sailing ship during different seasons based on a simple model, which may be helpful for studies on human migration across the ocean.

[Semi-implicit Cross-scale Hydroscience Integrated System Model (SCHISM)](https://github.com/schism-dev/schism): community-supported modeling system based on unstructured grids and designed for the seamless simulation of 3D baroclinic circulation across creek-lake-river-estuary-shelf-ocean scales.

[sprayHFs](https://github.com/bwbarr/sprayHFs): subroutines to add seastate-dependent sea spray heat flux physics to an existing bulk surface layer scheme in a coupled regional or global Earth system model. An associated paper is [Sea-State-Dependent Sea Spray and Air–Sea Heat Fluxes in Tropical Cyclones: A New Parameterization for Fully Coupled Atmosphere–Wave–Ocean Models](https://journals.ametsoc.org/view/journals/atsc/80/4/JAS-D-22-0126.1.xml), by Benjamin W. Barr et al., Journal of the Atmospheric Sciences (2023).

[Tracmass](https://github.com/TRACMASS/Tracmass): Lagrangian trajectory code for ocean and atmospheric general circulation models, by Aitor Aldama and Kristofer Döös. The code makes it possible to estimate water paths, Lagrangian stream functions (barotropic, overturning, etc.), exchange times, etc.


### Ocean Waves and Coastal Processes

[cms2d](https://github.com/erdc/cms2d): coastal modeling system that couples a wave, circulation, and morphology model together to get better predictions in the near-shore, by Mitchell Brown et al.

[CoastalApp](https://github.com/noaa-ocs-modeling/CoastalApp): modeling framework for coastal applications and regional forecasts, from NOAA's Office of Coast Survey. It consists of coupled modeling components that link the atmospheric, ocean and terrestrial realms under one common framework.

[Coupled-Ocean-Atmosphere-Wave-Sediment Transport (COAWST) Modeling System](https://github.com/jcwarner-usgs/COAWST): combines many sophisticated systems that each provide relative earth-system components necessary to investigate the dynamics of coastal storm impacts. Specifically, the COAWST Modeling System includes an ocean component—Regional Ocean Modeling System (ROMS); atmosphere component—Weather Research and Forecast Model (WRF), hydrology component- WRF_Hydro; wave components—Simulating Waves Nearshore (SWAN), WAVEWATCHIII, and InWave; a sediment component—the USGS Community Sediment Models; and a sea ice model.

[cshore](https://github.com/erdc/cshore): predicts beach evolution over the nearshore region, from US Army Engineer Research and Development Center. The combined wave and current model operates under the assumption of longshore uniformity and includes the effects of a wave roller and quadratic bottom shear stress.

[dgswem](https://github.com/foci/dgswem): Discontinuous Galerkin Shallow Water Equation Model, by Dylan Wood et al.

[FUNWAVE-TVD](https://github.com/fengyanshi/FUNWAVE-TVD): Total Variation Diminishing (TVD) version of the fully nonlinear Boussinesq wave model (FUNWAVE) developed by Shi et al. (2012), by fengyanshi

[HOS-ocean](https://github.com/LHEEA/HOS-ocean): High-Order Spectral method for oceanic simulations, by gducrozet and Gjacquenot. Also [HOS-NWT](https://github.com/LHEEA/HOS-NWT), a Numerical Wave Tank based on the High-Order Spectral (HOS) method, dedicated to the generation and propagation of highly non-linear wave fields in wave basins with arbitrary constant depth.

[OceanWave3D-Fortran90](https://github.com/apengsigkarup/OceanWave3D-Fortran90): efficient coastal engineering research tool used worldwide for simulation of nonlinear and dispersive free surface waves in varying bathymetries from very deep to shallow water. An associated paper is [Analysis of Efficient Preconditioned Defect Correction Methods for Nonlinear Water Waves](https://onlinelibrary.wiley.com/doi/abs/10.1002/fld.3873), by Allan Peter Engsig-Karup, International Journal of Numerical Methods in Fluids (2013).

[ShoreTrans-fortran](https://github.com/user689/ShoreTrans-fortran): simulates long-term (10-100 years) coastal change in response to sea level rise and sediment supply, accounting for sediment budgeting, shoreface translation, and multiple real-world coastal constraints, by Mohammad Traboulsi. An associated paper is [A rules-based shoreface translation and sediment budgeting tool for estimating coastal change: ShoreTrans](https://www.sciencedirect.com/science/article/pii/S0025322721000487), by R. Jak McCarroll et al., <i>Marine Geology</i> (2021).

[Super-Fast INundation of CoastS (SFINCS)](https://github.com/Deltares/SFINCS): reduced-complexity model designed for super-fast modelling of compound flooding events in a dynamic way, from Deltares

[University of Miami Wave Model (UMWM)](https://github.com/umwm/umwm): parallel spectral ocean wave model for CPUs and GPUs that solves the wave energy balance equation on a curvilinear grid. An associated paper is Donelan et al. (2012), [doi:10.1029/2011JC007787](https://doi.org/10.1029/2011JC007787).

[WAM](https://github.com/mywave/WAM): third generation spectral ocean wave model WAM Cycle 6, written in Fortran 95 and MPI, by Arno Behrens and oguh1

[WAVEWATCH III (WW3)](https://github.com/NOAA-EMC/WW3): community wave modeling framework that includes the latest scientific advancements in the field of wind-wave modeling and dynamics, from NOAA-EMC. Solves the random phase spectral action density balance equation for wavenumber-direction spectra.


### Marine and Aquatic Biogeochemistry

[Aquatic EcoDynamics (AED) Suite](https://github.com/AquaticEcoDynamics/libaed-water): collection of community-driven libraries of modules and algorithms for simulation of "aquatic ecodynamics" - water quality, aquatic biogeochemsitry, biotic habitat and aquatic ecosystem dynamics. Liaed-water is the core library of water biochemistry modules, libaed-bentic is a collection of benthic layer modules, and libaed-demo is a set of examples for developing modules.

[Coastal Generalized Ecosystem Model (CGEM)](https://github.com/USEPA/CGEM): biogeochemical model designed to address eutrophication, dissolved oxygen, and acidification dynamics in coastal and freshwater ecosystems, by Cody Simmons and Wilson Melendez. It simulates biogeochemical processes regulating carbon, oxygen, nutrients, phytoplankton, and zooplankton, and includes numerous model formulations and variable phytoplankton functional types that can be modified based on site specific model requirements.

[European Regional Seas Ecosystem Model (ERSEM)](https://github.com/pmlmodelling/ersem): marine ecosystem model that describes the biogeochemical cycling of carbon, nitrogen, phosphorus, silicon, oxygen and iron through pelagic and benthic ecosystems.

[Framework for Aquatic Biogeochemical Models (FABM)](https://github.com/fabm-model/fabm): Fortran 2003 programming framework for biogeochemical models of marine and freshwater systems

[IBMlib](https://github.com/IBMlib/IBMlib): individual-based modelling framework able to assess marine habitat connectivity. Eggs/larvae/juvenile/adults may be modelled in order to analyze recruitment impact of marine protected areas.

[Marine Biogeochemistry Library (MARBL)](https://github.com/marbl-ecosys/MARBL): software package to be used by ocean general circulation models

[MEP-SidersPond](https://github.com/maxEntropyProd/MEP-SidersPond): maximum entropy production (MEP) model to describe microbial biogeochemistry in Siders Pond, MA, associated with paper [Using maximum entropy production to describe microbial biogeochemistry over time and space in a meromictic pond](https://www.frontiersin.org/articles/10.3389/fenvs.2018.00100/full), by Vallino, J.J., and Huber, J.A., Frontiers in Environmental Science (2018). Also [Maximum Entropy Production - Advancing Theory in Biology (MEP-ATB)](https://github.com/maxEntropyProd/MEP-ATB).

[MN Earth System Model for Ocean Biogeochemistry (MESMO)](https://github.com/gaia3intc/mesmo): Associated paper: Matsumoto, K., Tokos, K. S., Price, A. R., & Cox, S. J. (2008). [First description of the Minnesota Earth System Model for Ocean biogeochemistry (MESMO 1.0)](https://gmd.copernicus.org/articles/1/1/2008/). Geoscientific Model Development, 1(1), 1–15.

[Regulated Ecosystem Model (REcoM)](https://github.com/RECOM-Regulated-Ecosystem-Model/REcoM): water column biogeochemistry and ecosystem model which incorporates cycles of carbon and nutrients (nitrogen, iron, and silicon) with varying intracellular stoichiometry in phytoplankton, zooplankton and detritus, from the Alfred Wegener Institute


### Hydrology: Catchments, Rivers, and Floods

[AGNI](https://github.com/nichollsh/AGNI): 1D radiative-convective model for the atmospheres of hot terrestrial planets, in Fortran and Julia, by Harrison Nicholls

[Catchment-based Macro-scale Floodplain (CaMa-Flood)](https://github.com/global-hydrodynamics/CaMa-Flood_v4): simulates the hydrodynamics in continental-scale rivers, from global-hydrodynamic. The entire river networks of the world are discretized to the hydrological units named unit-catchments for achieving efficient flow computation at the global scale.

[cdss-app-statemod-fortran](https://github.com/OpenCDSS/cdss-app-statemod-fortran): StateMod water allocation model, which is part of Colorado's Decision Support Systems (CDSS)

[ENCflow](https://github.com/ENCflow/ENCflow): program to solve surface-water phenomena seamlessly on a single grid — from river flooding, storm surge, and tsunami run-up to rainfall–runoff, groundwater, sediment, water quality, snow, glaciers, and landscape evolution, associated with paper [An eight-neighborhood connected collocated grid scheme for overland flow simulation](https://www.jstage.jst.go.jp/article/hrl/20/2/20_113/_article), by Tsuyoshi Tada, Hydrological Research Letters (2026)

[GR4-StateSpace](https://github.com/hydroGR/GR4-StateSpace): state-space version of a lumped rainfall-runoff model. Associated paper: Santos, L., Thirel, G., and Perrin, C., (2018), [Continuous state-space representation of a bucket-type rainfall-runoff model: a case study with the GR4 model using state-space GR4 (version 1.0)](https://gmd.copernicus.org/articles/11/1591/2018/), Geosci. Model Dev., 11, 1591-1605

[GSFLOW](https://github.com/rniswon/gsflow_v2): coupled Groundwater and Surface-water FLOW model based on the integration of the USGS Precipitation-Runoff Modeling System (PRMS-V) and the USGS Modular Groundwater Flow Model (MODFLOW-2005 and MODFLOW-NWT), by Steve Regan et al.

[H08](https://github.com/h08model/H08): global hydrological model that can be applied to elucidate various global water and environmental issues and be used for regional simulations at high spatial resolution, by Chihiro298 et al.

[hydroanalyzer_fortran](https://github.com/khaors/hydroanalyzer_fortran): program to analyze hydrological information, focused on frequency analysis of discharge data, calculating the potential evapotranspiration on a monthly scale using different methods, and performing a simple soil water balance using the [Thornwaite method](https://wwwbrr.cr.usgs.gov/projects/SW_MoWS/Thornthwaite.html), by Oscar Garcia-Cabrejo

[LISF](https://github.com/NASA-LIS/LISF): The Land Information System (LIS) from NASA-LIS is a software framework for high performance terrestrial hydrology modeling and data assimilation developed with the goal of integrating satellite and ground-based observational data products and advanced modeling techniques to produce optimal fields of land surface states and fluxes.

[mesoscale Hydrological Model (mHM)](https://github.com/mhm-ufz/mhm): mHM is based on accepted hydrological conceptualizations and is able to reproduce as accurately as possible not only observed discharge hydrographs at any point within a basin but also the distribution of soil moisture among other state variables and fluxes.

[mizuRoute](https://github.com/NCAR/mizuRoute): post-processor of runoff output from a hydrologic model or Land surface model to produce streamflow estimates in the river network provided by a user, from NCAR. The tool was developed for the large scale, network based river routing (e.g., river network over contiguous United States), but works for gridded river network as well.

[National Weather Service River Forecasting System Hydrology Models (nwsrfs-hydro-models)](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models): provides timely information related to flooding, water supply, drought, recreation, navigation, and environmental flows, for the U.S. Northwest, by Geoffrey Walters
and Cameron Bracken

[Precipitation Runoff Modeling System (prms)](https://github.com/nhm-usgs/prms): deterministic, distributed-parameter, physical process based modeling system developed to evaluate the response of various combinations of climate and land use on streamflow and general watershed hydrology, by Steve Markstrom et al.

[pycathy_wrapper](https://github.com/BenjMy/pycathy_wrapper): Python wrapper for the CATHY (V1, and plant model version) Fortran code allowing mesh creation, forward and inverse modeling, and simple output visualization of CATHY simulations. Associated paper: Camporese, M., Paniconi, C., Putti, M., Orlandini, S., 2010. [Surface-subsurface flow modeling with path-based runoff routing, boundary condition-based coupling, and assimilation of multisource observation data.](https://github.com/BenjMy/pycathy_wrapper).Water Resources Research 46.

[ReosProject](https://github.com/vcloarec/ReosProject): tools for hydrological and hydraulic analysis

[Routing Application for Parallel computatIon of Discharge (RAPID)](https://github.com/c-h-david/rapid): river network routing model, by Cedric H. David et al. Given surface and groundwater inflow to rivers, this model can compute flow and volume of water everywhere in river networks made out of many thousands of reaches.

[smash](https://github.com/DassHydro-dev/smash): Python library that provides a variety of user-friendly routines for hydrological modeling, including data preprocessing, high-dimensional optimization tools, sensitivity and signatures analysis, all interfaced with an efficient Fortran solver

[Soil and Water Assessment Tool Plus (SWAT+)](https://github.com/joelz575/swatplus): small watershed to river basin-scale model to simulate the quality and quantity of surface and ground water and predict the environmental impact of land use, land management practices, and climate change. SWAT is widely used in assessing soil erosion prevention and control, non-point source pollution control and regional management in watersheds.

[Structure for Unifying Multiple Modeling Alternatives (SUMMA)](https://github.com/CH-Earth/summa): hydrologic modeling framework that can be used for the systematic analysis of alternative model conceptualizations with respect to flux parameterizations, spatial configurations, and numerical solution techniques, by Martyn P. Clark et al.

[swatpgl](https://github.com/fuchsiger/swatpgl): SWAT+GL improves the applicability of SWAT+ in high-mountaineous & glaciated basins. An associated paper is [SWAT-GL: A New Glacier Routine For the Hydrological Model SWAT](https://onlinelibrary.wiley.com/doi/10.1111/1752-1688.13199), by Timo Schaffhauser et al., <i>Journal of the American Water Resources Association</i> (2024).

[SWMM5 +](https://github.com/CIMM-ORG/SWMM5plus): prototype Fortran 2008 engine for the EPA Storm Water Management Model (SWMM), by Gerardo Andrés Riaño Briceño et al.

[WASA-SED](https://github.com/TillF/WASA-SED): numerical model for simulation hydrological and sediment fluxes from meso-scale catchments (Mueller et al., 2010), from TillF

[WRF-Hydro](https://github.com/NCAR/wrf_hydro_nwm_public): community modeling system and framework for hydrologic modeling and model coupling, from NCAR. In 2016 a configuration of WRF-Hydro was implemented as the National Water Model (NWM) for the continental United States.


### Groundwater and Subsurface Flow

[boast3-revived](https://github.com/jaimeambrus/boast3-revived): three-dimensional, three-phase black-oil reservoir simulator written in Fortran 77 for the U.S. Department of Energy, ported to work with gfortran and LLVM flang on Linux and Windows, by Jaime Ambrus

[ComPASS](https://github.com/BRGM/ComPASS): open, evolutive platform for hydrothermal modeling, by Simon-Lopez et al. It implements state of the art numerical scheme to discretize multiphase Darcean flows on generic unstructured meshes.

[ConductivitySolver](https://github.com/Mirko-okriM/ConductivitySolver): code associated with paper [Validation suite for numerical solvers calculating effective thermal conductivity in porous media](https://www.sciencedirect.com/science/article/abs/pii/S0926985121000707), by Mirko Siegert et al., Journal of Applied Geophysics (2021)

[EcoSLIM](https://github.com/reedmaxwell/EcoSLIM): Lagrangian, particle-tracking code that simulates advective and diffusive movement of water parcels, by Reed Maxwell et al. This code can be used to simulate age, diagnose travel times, source water composition and flowpaths.

[exascale Subsurface Transport Over Multiple Phases (eSTOMP-WR)](https://github.com/pnnl/eSTOMP-WR): highly scalable (parallel), general-purpose tool for simulating subsurface flow and reactive transport in variably saturated geologic media, from Pacific Northwest National Laboratory (PNNL)

[Finite Element Heat and Mass Transfer Code: FEHM](https://github.com/lanl/FEHM): simulates groundwater and contaminant flow and transport in deep and shallow, fractured and un-fractured porous media throughout the US DOE complex. FEHM has been used in projects of national interest including Environmental Remediation of the Nevada Test Site, the LANL Groundwater Protection Program, geologic CO2 sequestration, Enhanced Geothermal Energy (EGS) programs, Oil and Gas production, Nuclear Waste Isolation, and Arctic Permafrost.

[gflow1](https://github.com/USEPA/gflow1): analytic element groundwater solver by Henk M. Haitjema. It solves steady state groundwater flow in a single aquifer, with support for conjunctive groundwater/surface water solutions, and interface seawater intrusion solutions. 

[ginette](https://github.com/agnes-riviere/ginette): model for saturated-unsaturated, variable-density ground-water flow with solute or energy transport, by agnes-riviere et al. It is a 2-D variably saturated groundwater flow model with integrated 1-D surface flow for the stream.

[graded](https://github.com/klkuhlm/graded): Python and Fortran programs for evaluating the flow solution to a borehole in a gradent material, associated with the paper [Generalized Solution for Double-Porosity Flow Through a Graded Excavation Damaged Zone](https://link.springer.com/article/10.1007/s11004-024-10143-8), by Kristopher L. Kuhlman, Mathematical Geosciences (2024)

[modaem](https://github.com/kelsonengineering/modaem): single-layer, steady-state analytic element groundwater flow model that has been enhanced for use with [GMS](https://aquaveo.com/software/gms/introduction), by Vic Kelson

[MODFLOW 6: USGS Modular Hydrologic Model](https://github.com/MODFLOW-USGS/modflow6): accurately, reliably, and efficiently simulates groundwater flow. With time, growing interest in surface and groundwater interactions, local refinement with nested and unstructured grids, karst groundwater flow, solute transport, and saltwater intrusion, has led to the development of numerous MODFLOW versions.

[modpath-rw](https://github.com/upc-ghs/modpath-rw): Random Walk Particle Tracking code for solute transport in heterogeneous aquifers, extending [MODPATH-v7](https://github.com/MODFLOW-USGS/modpath-v7), by rodrperezi and dfg1973

[multifluids_icferst](https://github.com/ImperialCollegeLondon/multifluids_icferst): reservoir simulator based on DCVFEM, dynamic mesh optimisation and surface-based modelling. An associated paper is [Modelling saline intrusion using dynamic mesh optimization with parallel processing](https://www.sciencedirect.com/science/article/pii/S0309170822000641), by A. Hamzehloo et al., Advances in Water Resources, v164, (2022).

[PLUMECALC](https://github.com/lanl/PLUMECALC): determines resident or flux-averaged concentrations in groundwater flow models using the results from a random-walk particle tracking model simulation, by Terry Miller

[PyPestUtils](https://github.com/pypest/pypestutils): suite of Python tools based on [PEST](https://github.com/pypest/pypestutils/blob/develop/docs/pestutilslib/fortran_library_documentation.md) utilities in Fortran to support parameterization with pilot points, drawing stochastic realizations, and MODFLOW post-processing for structured and unstructured grids, by Mike Taves et al.

[SUTRASET](https://github.com/SUTRASET/SUTRASET): extended USGS SUTRA 2.2 considering seepage(S), evaporation(E) and tide(T)

[swb2](https://github.com/smwesten-usgs/swb2): modified Thornthwaite-Mather soil-water-balance Code for estimating groundwater recharge, using commonly available geographic information system (GIS) data layers in combination with tabular climatological data, by Steve Westenbroek. 

[Waiwera](https://github.com/waiwera/waiwera): parallel geothermal flow simulator that numerical simulates high-temperature subsurface flows, including robust phase changes. Reference: Croucher, A.E., O'Sullivan, M.J., O'Sullivan, J.P, Yeh, A., Burnell, J. and Kissling, W. (2020). "Waiwera: A parallel open-source geothermal flow simulator". Computers and Geosciences 141, https://doi.org/10.1016/j.cageo.2020.104529.


### Lakes, Estuaries, and Water Quality

[Adjoint-state Traveltime Tomography (ATT_training)](https://github.com/MIGG-NTU/ATT_training): adjoint-state traveltime tomography (ATT) in the Cartesian coordinates. The details of the algorithm can be found at Tong, P. (2021). Adjoint-state traveltime tomography: Eikonal equation-based methods and application to the Anza area in southern California. Journal of Geophysical Research: Solid Earth, 126, e2021JB021818. https://doi.org/10.1029/2021JB021818.

[CE-QUAL-W2](https://github.com/EnvironmentalSystems/CE-QUAL-W2): two‐dimensional (2D), longitudinal/vertical, hydrodynamic water quality (WQ) model, by TSteissberg and hsteissberg. Because the model assumes lateral homogeneity, it is especially suited for relatively long and narrow waterbodies exhibiting longitudinal and vertical water quality gradients.

[Environmental Fluid Dynamics Code (EFDC+)](https://github.com/dsi-llc/EFDCPlus8.5): multifunctional surface water modeling engine that includes hydrodynamic, sediment-contaminant, and eutrophication components designed to simulate aquatic systems in one, two, and three dimensions

[Genetic-Algorithm-for-Causeway-Modification](https://github.com/stevenmeyersusf/Genetic-Algorithm-for-Causeway-Modification): prototypes a genetic algorithm (GA) coupled to a numerical estuarine circulation model of Old Tampa Bay, FL (OTB), by Steven D. Meyers and Mark E. Luther. The GA is designed to generate modifications (cut-throughs) of causeways in OTB and rank them based on their impact on modeled hydrodynamic flushing.

[ICM_Hydro](https://github.com/CPRA-MP/ICM_Hydro): code corresponding to paper "Ecohydrology component of Louisiana’s 2012 Coastal Master Plan: mass-balance compartment model"

[LakeModelDriver](https://github.com/wubulks/LakeModelDriver): lightweight, modular framework for integrating multiple lake models (e.g., FLake, Simstrat) with a unified interface, enabling seamless coupling with the Common Land Model (CoLM) or standalone execution, by Omarjan

[MOHID - Water Modelling System](https://github.com/Mohid-Water-Modelling-System/Mohid): modular finite volumes water-modelling system written in Fortran 95 using an Object-oriented programming philosophy, integrating diverse mathematical models and supporting graphical user interfaces that manage all the pre- and post-processing

[NanoFASE](https://github.com/NERC-CEH/nanofase): multimedia spatiotemporal model of nanomaterial fate, speciation and bio-uptake, by Sam Harrison and slofts

[psi3d](https://github.com/SI3DL/psi3d): semi-implicit 3D hydrodynamic model parallelized for computation across CPU threads using OpenMP, by Sergio Valbuena et al. Technical details regarding governing equations and numerical schemes are in the paper [A Semi-Implicit, Three-Dimensional Model for Estuarine Circulation](https://pubs.usgs.gov/of/2006/1004/pdf/ofr2006-1004.pdf) by Peter E. Smith.

[Simstrat](https://github.com/Eawag-AppliedSystemAnalysis/Simstrat): one-dimensional physical lake model for the simulation of stratification and mixing in deep stratified lakes, from Eawag-AppliedSystemAnalysis. The model was originally developed by Goudsmit et al. (2002) and has been successfully applied to lakes with different physical properties.

[Wetland Water Quality Model (WetQual-GUI)](https://github.com/USEPA/WetQual-GUI): simulates nitrogen (N), phosphorus (P), total suspended sediment (TSS) and carbon (C) cycles and their dynamics in wetlands, by Daniel Lee Young et al. The model partitions a wetland into three basic compartments: (1) (free) water column, (2) wetland soil layer, which is further portioned into aerobic and anaerobic zones, and (3) plant biomass.


### Atmospheric Chemistry, Aerosols, and Air Quality

[AtChem2](https://github.com/AtChem/AtChem2): modelling tool for atmospheric chemistry. It is primarily designed to use the Master Chemical Mechanism (MCM), but it can be used with any general set of chemical reactions.

[Chemistry Across Multiple Phases: CAMP](https://github.com/open-atmos/camp): multi-phase chemistry treatment for atmospheric models. Reference: M. Dawson, C. Guzman, J. H. Curtis, M. Acosta, S. Zhu, D. Dabdub, A. Conley, M. West, N. Riemer, and O. Jorba (2021), Chemistry Across Multiple Phases (CAMP) version 1.0: An Integrated multi-phase chemistry model, in preparation

[ClusterIn](https://github.com/tolenius/ClusterIn): add-on for aerosol microphysics models for explicitly simulating the dynamics of particle formation from vapors. Associated paper: [Role of gas–molecular cluster–aerosol dynamics in atmospheric new-particle formation](https://www.nature.com/articles/s41598-022-14525-y), by Tinja Olenius & Pontus Roldin, Scientific Reports volume 12, Article number: 10135 (2022).

[Community Multiscale Air Quality Model (CMAQ) of US EPA](https://github.com/USEPA/CMAQ): combines current knowledge in atmospheric science and air quality modeling with multi-processor computing techniques in an open-source framework to deliver fast, technically sound estimates of ozone, particulates, toxics, and acid deposition.

[Dynamically Simple Model of Atmospheric Chemical Complexity (DSMACC)](https://github.com/barronh/DSMACC): tropospheric chemistry box model designed to help understand the composition of the troposphere in a flexible and friendly manner. It is written to address a range of problems ranging from calculating the expected concentrations of atmospheric radicals to comparing chemistry schemes.

[GCHP](https://github.com/geoschem/GCHP): global 3-D model of atmospheric chemistry driven by meteorological input from the Goddard Earth Observing System (GEOS) of the NASA Global Modeling and Assimilation Office, from geoschem

[Global Carbon Assimilation System (GCASv2)](https://github.com/GuoyuanLv/GCASv2): atmospheric inversion system described in the paper [Regional CO₂ fluxes from 2010 to 2015 inferred from GOSAT XCO₂ retrievals using a new version of the Global Carbon Assimilation System](https://acp.copernicus.org/articles/21/1963/2021/), by Fei Jiang et al., <i>Atmospheric Chemistry and Physics</i> (2021)

[GOCART](https://github.com/GEOS-ESM/GOCART): aerosol model including process library and framework interfaces (MAPL, NUOPC, and CCPP), from Goddard Earth Observing System - Earth System Modeling

[Harmonized Emissions Component (HEMCO)](https://github.com/geoschem/HEMCO): computing (atmospheric) emissions from different sources, regions, and species on a user-defined grid, from geoschem. It can combine, overlay, and update a set of data inventories ('base emissions') and scale factors, as specified by the user through the HEMCO configuration file.

[Multicomponent Aerosol FORmation (mafor)](https://github.com/mafor2/mafor): Lagrangian type sectional aerosol box model which includes gas phase and aqueous phase chemistry in addition to aerosol dynamics. The model simultaneously solves the time evolution of both the particle number and the mass concentrations of aerosol components in each size section.

[Operational Priority Substances model (OPS)](https://github.com/rivm-syso/OPS): program to simulate the distribution of pollutants in the air and calculate how much of these substances ends up on soil or crops per hectare (deposition), from the National Institute for Public Health and the Environment of the Netherlands

[partmc](https://github.com/compdyn/partmc): particle-resolved Monte Carlo code for atmospheric aerosol simulation. An associated paper is [Simulating the evolution of soot mixing state with a particle-resolved aerosol model](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2008JD011073), by Nicole Riemer et al., <i>Journal of Geophysical Research</i> (2009).

[Sparse Matrix Operator Kernel Emissions (SMOKE) Modeling System](https://github.com/CEMPD/SMOKE): emissions processing system designed to create gridded, speciated, hourly emissions for input into a variety of air quality models such as CMAQ, REMSAD, CAMX and UAM. SMOKE supports area, biogenic, mobile (both onroad and nonroad), and point source emissions processing for criteria, particulate, and toxic pollutants.

[System for Integrated modeLling of Atmospheric coMposition (silam-model)](https://github.com/fmidev/silam-model): forecasts air quality, wild-land fire smoke, and allergenic pollen, by Mikhail Sofiev and Rostislav Kouznetsov

[Tropospheric ultraviolet-extended (TUV-x)](https://github.com/NCAR/tuv-x): photolysis rate calculator from NCAR. Associated paper: Madronich, Sasha, and Siri Flocke (1999), [The role of solar radiation in atmospheric chemistry](https://link.springer.com/chapter/10.1007/978-3-540-69044-3_1), in Handbook of Environmental Chemistry, edited by P. Boule, pp. 1-26, Springer-Verlag.


### Atmospheric Dynamics and Physics

[celltrack](https://github.com/lochbika/celltrack): finds continuous cells in 2D fields and tracks them in time. The primary use case is rain cell tracking. Related paper: Lochbihler, K., Lenderink, G., and Siebesma, A. P. (2017), The spatial extent of rainfall events and its relation to precipitation scaling, Geophys. Res. Lett., 44, 8629– 8636, doi:10.1002/2017GL074857.

[cgfd-lab](https://github.com/dongli/cgfd-lab): demonstrations for teaching computational geophysical fluid dynamics, by dongli. Has code for classic or practical advection schemes: FTCS, Upwind, Beam-Warming, Lax-Wendroff, Fromm, Leap-frog, Crank-Nicolson, TSPAS, MPDATA, WENO, FFSL, Semi-Lagrangian.

[Earth_ABL_model](https://github.com/RichardDavy84/Earth_ABL_model): E-epsilon-tau turbulence closure model for the atmospheric boundary layer of Earth, by Einar Orn Olason et al.

[FE-Project](https://github.com/ywkawai/FE-Project): library for dynamical cores of atmosphere and ocean models with discontinuous Galerkin finite element method, by ywkawai

[Grid-point Multiple-Conservation dynamical cORE (GMCORE)](https://github.com/LASG-GAMIL/GMCORE): dynamical core for solving geophysical fluid equations on the sphere with conservative finite difference methods, by Li Dong and Jianghao Li 

[insol](https://github.com/alex-robinson/insol): calculates paleo and future daily insolation at the top of the atmosphere, by Alexander Robinson

[Isca](https://github.com/ExeClim/Isca): framework for the idealized modelling of the global circulation of planetary atmospheres at varying levels of complexity and realism, from the University of Exeter. The framework is an outgrowth of models from GFDL designed for Earth's atmosphere, but it may readily be extended into other planetary regimes.

[Linking_SAR_and_ABL_structure](https://github.com/HugoJacq/Linking_SAR_and_ABL_structure): namelists and postprocessing scripts by Hugo Jacquet for the [Meso-NH model](https://gmd.copernicus.org/articles/11/1929/2018/), an atmospheric non hydrostatic research model that is applied to a broad range of resolutions, from synoptic to turbulent scales, and is designed for studies of physics and chemistry.

[LOFAR Lightning Imaging (LOFLI)](https://github.com/OlafScholten/LOFLI): LOw Frequency ARray (LOFAR) lightning imaging, by Olaf Scholten

[Meso-NH](https://github.com/QuentinRodier/Meso-NH): non-hydrostatic mesoscale atmospheric model of the French research community

[MIM](https://github.com/koseiohara/MIM): modernized version by Kosei Ohara of [MIM](https://wind.gp.tohoku.ac.jp/mim/), (Mass-weighted Isentropic zonal Means) that exactly expresses the finite-amplitude effects and lower boundary conditions for wave-mean flow interactions

[PaleoCalAdjust](https://github.com/pjbartlein/PaleoCalAdjust): accompanies this paper: Bartlein, P. J. and Shafer, S. L.: Paleo calendar-effect adjustments in time-slice and transient climate-model simulations (PaleoCalAdjust v1.0): impact and strategies for data analysis, Geosci. Model Dev., https://doi.org/10.5194/gmd-12-3889-2019, 2019.

[Parameterization for Unified Microphysics Across Scales (PUMAS)](https://github.com/ESCOMP/PUMAS): code for most versions of the Morrison-Gettleman (MG) microphysics as well as the version which includes a unified ice closure and is now called PUMAS. Associated publication: Gettelman, A., H. Morrison, K. Thayer‐Calder, and C. M. Zarzycki. 2019. [The Impact of Rimed Ice Hydrometeors on Global and Regional Climate](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2018MS001488). Journal of Advances in Modeling Earth Systems.

[Piecewise Potential Vorticity Inversion (PPVI)](https://github.com/1JunGu/PPVI): ingests model forecast and analysis from the GFS, IFS and GFDL SHiELD models, so that the total potential vorticity (PV) field can be calculated from total ϕ, T, and u-,v-wind fields, by Jun Gu

[RoadSurf](https://github.com/fmidev/RoadSurf): library for predicting road conditions, by Virve Karsisto et al. The included features are road surface temperature and storage term (water, ice, snow, deposit) calculation.

[rotunno83](https://github.com/eshort0401/rotunno83): Python and Fortran scripts by Ewan Short for solving the differential equations in Rotunno's 1983 paper [On the Linear Theory of the Land and Sea Breeze](https://journals.ametsoc.org/view/journals/atsc/40/8/1520-0469_1983_040_1999_otltot_2_0_co_2.xml)

[uclales](https://github.com/uclales/uclales): large eddy simulation code for atmospheric flow

[Unified Gravity Wave Physics (UGWP)](https://github.com/NOAA-GSL/UGWP): gravity wave physics parameterizations developed at NOAA/GSL

[VVM](https://github.com/chienmingwu/VVM): Vector Vorticity equation cloud-resolving Model


### Radiative Transfer and Remote Sensing

[aerobulk](https://github.com/brodeau/aerobulk): gathers state-of-the-art aerodynamic bulk formulae algorithms used to compute turbulent air-sea fluxes of momentum, heat and freshwater, by brodeau and einola

[Aquatic Optics Monte Carlo Model (AOMC)](https://github.com/mgimond/aomc): simulates the propagation of light in an optically shallow, vertically heterogeneous aquatic medium, by Manny Gimond

[atmos](https://github.com/VirtualPlanetaryLaboratory/atmos): package containing two atmospheric models, along with scripts to couple them together, from VirtualPlanetaryLaboratory

[CFMIP (Cloud Feedbacks Model Intercomparison Project) Observation Simulator Package (COSP)](https://github.com/CFMIP/COSPv2.0): takes the models representation of the atmosphere and simulates the retrievals for several passive (ISCCP, MISR and MODIS) and active (CloudSat (radar) and CALIPSO (lidar)) sensors

[Foam-emissivity-model](https://github.com/1998XIEY/Foam-emissivity-model): estimates the emissivity of sea foam at the microwave frequencies using a two-stream approximation radiative transfer model, associated with the paper [Physically Based Simulations of Foam-Covered Ocean Emission at Microwave Frequencies](https://ieeexplore.ieee.org/abstract/document/10770237), by Yuchen Xie et al., IEEE Transactions on Geoscience and Remote Sensing (2024)

[illumina](https://github.com/aubema/illumina): Monte Carlo based radiative transfer model aimed to simulate the artificial light at night propagation into the environment, by Alexandre Simoneau et al. The model typically uses satellite data and locally acquired data as inputs.

[Line-By-Line Radiative Transfer Model (LBLRTM)](https://github.com/AER-RC/LBLRTM): accurate and efficient line-by-line radiative transfer model derived from the Fast Atmospheric Signature Code (FASCODE), from AER-RC. LBLRTM has been, and continues to be, extensively validated against atmospheric radiance spectra from the ultraviolet to the sub-millimeter.

[Ocean Successive Orders with Atmosphere - Advanced (RadiativeTransferCode-OSOAA)](https://github.com/CNES/RadiativeTransferCode-OSOAA): accurate computation of the radiative transfer into the Ocean-Atmosphere system including polarisation, coupling terms, and the agitated surface, from CNES. Also [Successive Orders of Scattering method coupled with the gaseous ABSorptions (SOS-ABS)](https://github.com/CNES/RadiativeTransferCode-SOS).

[ocotillo](https://github.com/cookhe/ocotillo): spectrally resolved post-processing radiative transfer code, by Wladimir Lyra and Harrison E. Cook

[Optimal Retrieval of Aerosol and Cloud (orac)](https://github.com/ORAC-CC/orac): optimal estimation retrieval scheme for the estimation of aerosol and cloud properties from a wide range of visible-infrared imaging satellites, such as MODIS, AATSR, AVHRR and SEVIRI. It has been used to produce analysis-ready datasets of cloud and aerosol properties as part of the ESA CCI project and is currently supported by NCEO.

[Passive and Active Microwave TRANsfer (PAMTRA)](https://github.com/igmk/pamtra): Python/Fortran 90 package to solve the passive and active microwave radiative transfer in a plan parallel horizontally homogeneous atmosphere with hydrometeors, by Davide Ori et al.

[PyProSAIL](https://github.com/robintw/PyProSAIL): Python interface by Robin Wilson to the ProSAIL combined leaf optical properties (PROSPECT) and canopy bi-directional reflectance (SAIL) model, in Fortran

[Radar Altimeter Database System (RADS)](https://github.com/remkos/rads): apart from actual altimeter data, provides a suite of applications and subroutines that simplify the reading, editing and handling of data from various radar altimeters. RADS was developed by the Delft Institute for Earth-Oriented Space Research, the NOAA Laboratory for Satellite Altimetry, and EUMETSAT.

[slstr-preprocessor](https://github.com/surftemp/slstr-preprocessor): software for aggregating the SLSTR 500 m Vis/NIR channels (S1-6) onto the 1 km IR grid ("i-stripe" as used for S7-9), by Owen Embury and Niall McCarroll. An associated paper is [Improving the combined use of reflectance and thermal channels for ocean and coastal cloud detection for the Sea and Land Surface Temperature Radiometer (SLSTR)](https://www.sciencedirect.com/science/article/pii/S0034425723000822), by Claire E. Bulgin et al., Remote Sensing of Environment (2023).

[soc-rad-conv-fort](https://github.com/hinnes97/soc-rad-conv-fort): radiative-convective equilibrium code using [Met Office SOCRATES radiation code](https://execlim.github.io/Isca/modules/socrates.html), by Hamish Innes.

[Tenstream](https://github.com/tenstream/tenstream): approximately solves the radiative transfer equation in 3D and computes irradiance and heating rates from optical properties


### Upper Atmosphere, Geomagnetism, and Space Physics

[gemini3d](https://github.com/gemini3d/gemini3d): ionospheric fluid electrodynamic model

[Global Ionosphere Thermosphere Model (GITM)](https://github.com/aaronjridley/GITM): 3D model of the upper atmosphere, by Aaron Ridley et al. GITM solves for the coupled continuity, momentum and energy equations of the neutrals and ions.

[gufm1-webservice](https://github.com/martinrehfeld/gufm1-webservice): four centuries of geomagnetic secular variation from historical records. This Fortran-backed webservice by Martin Rehfeld provides an interface to the [gufm1](https://royalsocietypublishing.org/doi/10.1098/rsta.2000.0569) model as published by Andrew Jackson, Art R. T. Jonkers and Matthew R. Walker.

[IF-77 Air-to-Ground Propagation Model (Gierhart-Johnson)](https://github.com/NTIA/if77-gierhart-johnson): propagation model from the Federal Aviation Administration applicable to air/ground, air/air, ground/satellite, and air/satellite paths. It can also be used for ground/ground paths that are line-of-sight or smooth earth.

[International Geomagnetic Reference Field (igrf)](https://github.com/space-physics/igrf): standard mathematical description of the Earth's main magnetic field, used widely in studies of the Earth's deep interior, crust, ionosphere, and magnetosphere, callable from Python and Matlab 

[LongWave Propagation Code (LWPC)](https://github.com/space-physics/LWPC): code to generate geographical maps of signal availability for coverage analysis, from the Space and Naval Warfare Systems Command. [SuperLWPC](https://github.com/lwpc-gui/SuperLWPC) is a graphical user interface of the code for investigating ionospheric D-region parameters, by Ahmed Ammar.

[mcm](https://github.com/swami-h2020-eu/mcm): H2020 project with the purpose of developing a model of the whole atmosphere by means of blending the Unified Model (UM) from the MetOffice in the UK for the atmosphere (0 to 120 km) and the Drag Temperature Model (DTM2020) from the Centre National d'Études Spatiales (CNES) in France covering the thermosphere, from 120 to 1500 km

[NRL HWM14 Horizontal Wind Model](https://github.com/gemini3d/hwm14): code from the Naval Research Lab described in the paper Drob, D. P., et al. (2015), "An Update to the Horizontal Wind Model (HWM): The Quiet Time Thermosphere", Earth and Space Science

[Open-source geomagneToSphere prOpagation tool (OTSO)](https://github.com/NLarsen15/OTSO): geophysics tool used to compute the trajectories of cosmic rays within the Earth's magnetosphere, by Nicholas Larsen. These computations are used to determine physical values, such as cut-off rigidities and asymptotic cones for locations on the Earth, that are needed by the cosmic ray research community.

[POLAN](https://github.com/space-physics/POLAN): calculate real-height profiles from chirp ionosonde data from the ionosphere, by J. E. Titheridge, updated by Michael Hirsch

[PyGeopack](https://github.com/mattkjames7/PyGeopack): Wrapper for the [geopack-08](https://geo.phys.spbu.ru/~tsyganenko/Geopack-2008.html) Fortran code used for the Tsyganenko magnetic field models

[Ring current Atmosphere interactions Model with Self Consistent magnetic field (B) (RAM-SCB)](https://github.com/lanl/RAM-SCB): combines a kinetic model of ring current plasma with a three dimensional force-balanced model of the terrestrial magnetic field, from lanl. The kinetic portion, RAM, solves the kinetic equation to yield the bounce-averaged distribution function as a function of azimuth, radial distance, energy and pitch angle for three ion species (H+, He+, and O+) and, optionally, electrons.

[SHIELDS-PTM](https://github.com/lanl/SHIELDS-PTM): large-scale particle tracing code primarily intended for magnetospheric applications. It provides a fast, parallel computing-friendly, and versatile framework for tracing charged particles in arbitrary electric and magnetic fields. An associated paper is [Data-optimized source modeling with the Backwards Liouville Test–Kinetic method](https://www.sciencedirect.com/science/article/abs/pii/S1364682617303401), by J.R. Woodroffe et al., <i>Journal of Atmospheric and Solar-Terrestrial Physics</i> (2018).

[Universal Boltzmann Equation Solver (UBER)](https://github.com/zheng-lh/UBER): solves the general form of Fokker-Planck equation and Boltzmann equation, 
diffusive or non-diffusive, that appear in modeling planetary radiation belts, by Liheng Zheng


### Cryosphere: Ice Sheets, Sea Ice, and Snow

[CICE Consortium sea-ice model](https://github.com/CICE-Consortium/CICE): computationally efficient model for simulating the growth, melting, and movement of polar sea ice

[Community Ice Sheet Model (CISM)](https://github.com/ESCOMP/CISM): land ice model designed to be used as part of an Earth-system model or as a stand-alone model

[Flexible Snow Model (FSM2)](https://github.com/RichardEssery/FSM2): multi-physics energy balance model of snow accumulation and melt, extending the Factorial Snow Model with additional physics, driving and output options. An associated preprint is [A Flexible Snow Model (FSM 2.1.0) including a forest canopy](https://egusphere.copernicus.org/preprints/2024/egusphere-2024-2546/), by Richard Essery et al., <i>EGUsphere</i> (2024).

[Fortran FROzen Ground model (FROG)](https://github.com/dmr-dj/FROG): re-implementation of the initial VAMPER Ground Temperature Model that been expanded to include cryoturbation of carbon in the soil, by Didier M. Roche et al.

[GIMPM-SSA-Damage](https://github.com/alex-huth/GIMPM_SSA_Damage): Generalized Interpolation Material Point Method for the Shallow Shelf Approximation of ice flow with Damage, by Alex Huth.

[Ice Shelf/Ocean Fluid and Thermodynamics (ISOFT)](https://github.com/cmacmackin/isoft): object-oriented, extensible framework with which to model glacial flow using modern Fortran, by Chris MacMackin. Though developed for ice shelves, it could in principle be modified to simulated grounded ice dynamics as well.

[PICO_Fortran](https://github.com/dmr-dj/PICO_Fortran): implementation by Didier M. Roche of the Potsdam Ice-shelf Cavity mOdel from the paper [Antarctic sub-shelf melt rates via PICO](https://tc.copernicus.org/articles/12/1969/2018/), by Ronja Reese et al., (2018).

[SAMSIM](https://github.com/pgriewank/SAMSIM): thermodynamic 1D sea ice model, by pgriewank

[SImulation COde for POLythermal Ice Sheets (SICOPOLIS)](https://github.com/sicopolis/sicopolis): 3D model that simulates the evolution, dynamics and thermodynamics of ice sheets and ice caps. An associated paper is [A continuum-mechanical formulation for shallow polythermal ice sheets](https://royalsocietypublishing.org/doi/10.1098/rsta.1997.0050), by R. Greve, <i>Philosophical Transactions of the Royal Society A</i> (1997).

[Spectral orientation fabric (specfab)](https://github.com/nicholasmr/specfab): spectral fabric model of kinematic lattice (c-axis) rotation (Svendsen and Hutter, 1996), discontinuous dynamic recrystallization (Placidi and others, 2010), and rotation recrystallization (Gödert, 2003)

[Utrecht FinitE voluMe Ice-Sheet Model (UFEMISM 2.0)](https://github.com/IMAU-paleo/UFEMISM2.0): ice-sheet-shelf model that solves the hybrid SIA/SSA ice-dynamical equations on a dynamic adaptive grid. Reference: The Utrecht Finite Volume Ice-Sheet Model: UFEMISM (version 1.0), by Constantijn J. Berends, Heiko Goelzer, and Roderik S. W. van de Wal1, Geosci. Model Dev., 14, 2443–2470, 2021 https://doi.org/10.5194/gmd-14-2443-2021

[yelmo](https://github.com/palma-ice/yelmo): 3D ice-sheet-shelf model solving for the coupled dynamics and thermodynamics of the ice sheet system. Yelmo can be used for idealized simulations, stand-alone ice sheet simulations and fully coupled ice-sheet and climate simulations.


### Land Surface and Terrestrial Ecosystems

[Biome Ecological strategy simulator (BiomeESS)](https://github.com/wengensheng/BiomeESS): model in which vegetation is represented as plant functional types sampled from high dimensional spaces of combined plant traits that can consistently coexist in plant individuals. Reference: Weng, E., Dybzinski, R., Farrior, C. E., and Pacala, S. W.: "Competition alters predicted forest carbon cycle responses to nitrogen availability and elevated CO2: simulations using an explicitly competitive, game-theoretic vegetation demographic model", Biogeosciences, 16, 4577–4599, https://doi.org/10.5194/bg-16-4577-2019, 2019.

[BIOME4](https://github.com/jedokaplan/BIOME4): equilibrium global vegetation model associated with paper [Climate change and Arctic ecosystems: 2. Modeling, paleodata-model comparisons, and future projections](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2002JD002559), by Jed O. Kaplan et al., <i>Journal of Geophysical Research-Atmospheres</i> (2003)

[CLM-Microbe](https://github.com/email-clm/CLM-Microbe): modeling work within the Ecological Modeling and Integration Laboratory at SDSU. One publication is [Substrate and environmental controls on microbial assimilation of soil organic carbon: a framework for Earth system models](https://onlinelibrary.wiley.com/doi/10.1111/ele.12254).

[Community Atmosphere Biosphere Land Exchange model (CABLE)](https://github.com/CABLE-LSM/CABLE): land surface model, used to calculate the fluxes of momentum, energy, water and carbon between the land surface and the atmosphere and to model the major biogeochemical cycles of the land ecosystem, by Claire Carouge et al.

[Coupled Water Balance and Vegetation Optimality Model (VOM)](https://github.com/schymans/VOM): predicts vegetation water use based on meteorological information, soils and topography only, without the need for prescribing site-specific vegetation properties or calibration against observed fluxes, by Stan Schymanski et al.

[DALEC-Grass](https://github.com/GCEL/DALEC-Grass): development of the Data Assimilation Linked Ecosystem Carbon (DALEC) model that simulates carbon (C) dynamics in managed grassland ecosystems, from the Global Change Ecology Lab

[Ecosystem Demography Biosphere Model (ED2)](https://github.com/EDmodel/ED2): integrated terrestrial biosphere model incorporating hydrology, land-surface biophysics, vegetation dynamics, and soil carbon and nitrogen biogeochemistry

[EddyPro](https://github.com/LI-COR/eddypro-engine): processes eddy covariance data, by LI‑COR Biosciences. It computes fluxes of water vapor (evapotranspiration), carbon dioxide, methane, other trace gases, and energy with the Eddy Covariance method.

[Functionally Assembled Terrestrial Ecosystem Simulator (FATES)](https://github.com/NGEET/fates): numerical terrestrial ecosystem model from NGEET

[LPJ-LMfire Dynamic Global Vegetation Model](https://github.com/ARVE-Research/LPJ-LMfire): code associated with paper [Increased fire activity under high atmospheric oxygen concentrations is compatible with the presence of forests](https://www.nature.com/articles/s41467-022-35081-z), by Rayanne Vitali et al., <i>Nature Communications</i> (2022).

[Millennial](https://github.com/email-clm/Millennial): code related to 2018 paper "The millennial model: in search of measurable pools and transformations for modeling soil carbon in the new century", by Abramoff, R. et al., Biogeochemistry, 137(1-2), 51-71. doi:https://doi.org/10.1007/s10533-017-0409-7

[Multi-Physics Problem (MPP)](https://github.com/MPP-LSM/MPP): solves biophysics problems relevant to global land surface models (LSMs). Associated paper: Bisht, G., Riley, W. J., Hammond, G. E., and Lorenzetti, D. M., [Development and evaluation of a variably saturated flow model in the global E3SM Land Model (ELM) version 1.0](https://gmd.copernicus.org/articles/11/4085/2018/), Geosci. Model Dev., 11, 4085-4102, 2018

[phenograss-example](https://github.com/bluegreen-labs/phenograss-example): working example of the PhenoGrass model as described in the paper [Productivity of North American grasslands is increased under future climate scenarios despite rising aridity](https://www.nature.com/articles/nclimate2942), by Koen Hufkens et al., Nature Climate Change (2016)

[rsofun](https://github.com/geco-bern/rsofun): R Simulating Optimal FUNctioning (RSOFUN) [framework](https://cran.r-project.org/web/packages/rsofun/index.html) with underlying Fortran code for site-scale simulations of ecosystem processes, with modules for the [P-model](https://gmd.copernicus.org/articles/13/1545/2020/), [SPLASH](https://gmd.copernicus.org/articles/10/689/2017/), and [BiomeE](https://bg.copernicus.org/articles/12/2655/2015/), from GECO

[sbetr](https://github.com/BeTR-biogeochemistry-modeling/sbetr): standalone reactive transport libary designed to be integrated into land surface models such as CLM and ALM. Associated paper: Tang, J., Riley, W. J., and Zhu, Q.: [Supporting hierarchical soil biogeochemical modeling: version 2 of the Biogeochemical Transport and Reaction model (BeTR-v2)](https://gmd.copernicus.org/articles/15/1619/2022/), Geosci. Model Dev., 15, 1619–1632

[Simsphere](https://github.com/tjc181/simsphere): Soil-Vegetation-Atmosphere Transfer (SVAT) model, by Toby Carlson et al. It is a one-dimensional model that allows one to simulate the transfer of heat and moisture between plants, soil and atmosphere over a 24 hour day.

[SLIM: The Simple Land Interface Model](https://github.com/marysa/SimpleLand): reference: Laguë, M. M., Bonan, G. B., & Swann, A. L. S. (2019). Separating the Impact of Individual Land Surface Properties on the Terrestrial Surface Energy Budget in both the Coupled and Uncoupled Land–Atmosphere System. Journal of Climate, 32(18), 5725–5744. https://doi.org/10.1175/jcli-d-18-0812.1

[Town Energy Balance (TEB) model](https://github.com/TEB-model/teb): calculates the urban surface energy balance at neighborhood scale assuming a simplified canyon geometry. [Paper](https://joss.theoj.org/papers/10.21105/joss.02008): Meyer, D., Schoetter, R., Masson, V., Grimmond, S., 2020: Enhanced software and platform for the Town Energy Balance (TEB) model. Journal of Open Source Software, 5(50), 2008.


### Agriculture, Forestry, and Soils

[AquaCrop](https://github.com/KUL-RSDA/AquaCrop): crop growth model developed by FAO’s Land and Water Division to address food security and assess the effect of the environment and management on crop production. AquaCrop simulates the yield response of herbaceous crops to water and is particularly well suited to conditions in which water is a key limiting factor in crop production.

[Decision Support System for Agrotechnology Transfer Cropping System Model (dssat-csm-os)](https://github.com/DSSAT/dssat-csm-os): crop simulation models for over 42 crops. The crop simulation models simulate growth, development and yield as a function of the soil-plant-atmosphere dynamics.

[ForestVegetationSimulator (FVS)](https://github.com/USDAForestService/ForestVegetationSimulator): family of individual-tree, distance-independent, forest growth simulation models, from the [USDA Forest Service](https://www.fs.usda.gov/). It can simulate a wide range of silvicultural treatments for most major forest tree species, forest types, and stand conditions.

[Fortran Tools For Soil Science Modeling](https://github.com/SIADSiM/FortranToolsForSoilScienceModeling): collection of scientific routines for soil science modeling, by Si Mokrane Siad. The modules focus on key processes such as soil moisture balance, infiltration, temperature dynamics, nutrient cycling, and soil respiration.

[jimf-cligen532](https://github.com/rogerlew/jimf-cligen532): stochastic weather generator which produces daily estimates of precipitation, temperature, dewpoint, wind, and solar radiation for a single geographic point, using monthly parameters (means, SD's, skewness, etc.) derived from the historic measurements, by Jim Frankenberger and Roger Lew

[loam-chart](https://github.com/ysogg/loam-chart): takes in clay and sand percentage and determines soil type based on the soil texture triangle, by ysogg and abusch26. It is an application of the crossing number raycast algorithm.

[MAIZSIM](https://github.com/USDA-ARS-ACSL/MAIZSIM): mechanistic model of maize growth, development and yield, written in C++ (crop) and Fortran (soil), from the U.S. Department of Agriculture Adaptive Cropping Systems Laboratory. The model is interfaced with [2DSOIL](https://data.nal.usda.gov/dataset/2dsoil-version-03), a two dimensional simulator of soil water and heat movement, and solute transport. Also [SPUDSIM](https://github.com/USDA-ARS-ACSL/SPUDSIM) for potatoes, [2DGLYCIM](https://github.com/USDA-ARS-ACSL/2DGLYCIM) for soybeans, [WheatSim](https://github.com/USDA-ARS-ACSL/WheatSim) for wheat, [RICESIM-ORYZA](https://github.com/USDA-ARS-ACSL/RICESIM-ORYZA) for rice, [GOSSYM-2DSOIL](https://github.com/USDA-ARS-ACSL/GOSSYM-2DSOIL) for cotton, and [2DLEAF](https://github.com/USDA-ARS-ACSL/2DLEAF) to simulate gas transport and photosynthesis inside a leaf.

[makesoil](https://github.com/ARVE-Research/makesoil): uses [SoilGrids](https://soilgrids.org/) data and pedotransfer functions to create soil properties maps, from ARVE Research. An associated paper is [Modeling soil hydraulic properties for a wide range of soil conditions](https://www.sciencedirect.com/science/article/abs/pii/S0304380008003505), by Vincent Balland et al., <i>Ecological Modelling</i> (2008).

[MANDIFORE_modeling](https://github.com/MortonArb-ForestEcology/MANDIFORE_modeling): Forestry x climate scenarios for NSF-funded MANDIFORE project, by Christy Rollinson and Lucien Fitzpatrick

[plantFEM](https://github.com/kazulagi/plantFEM): plant/farming simulator based on Finite Element Method, which targets crops in fields, from kazulagi. This software provides multi-physical simulations of agriculture for canopies, plants, and organs for farmers, breeders, and agronomists.

[rBDAT](https://github.com/cran/rBDAT): R package with tree taper Fortran routines, which were developed for the German National Forest Inventory (NFI), to calculate diameters, volume, assortments, double bark thickness and biomass for different tree species based on tree characteristics and sorting information, by Christian Vonderach et al.

[SWAP-SAMUCA](https://github.com/Murilodsv/SWAP-SAMUCA): process-based crop model for simulations of sugarcane growth and water dynamics. Associated paper: [Modelling the trash blanket effect on sugarcane growth and water use](https://www.sciencedirect.com/science/article/abs/pii/S0168169919316217), by Murilo dos Santos Vianna et al., Computers and Electronics in Agriculture (2020).

[VolumeLibrary](https://github.com/FMSC-Measurements/VolumeLibrary): National Volume Estimator Library ([NVEL](https://www.fs.usda.gov/forestmanagement/products/measurement/volume/nvel/index.php)) is a collection of the standing tree volume estimators used by the U.S. Forest Service


### Wildland Fire

[Community Fire Behavior Model (fire_behavior)](https://github.com/NCAR/fire_behavior): simulates the evolution of wildland fires, by Pedro Jimenez Munoz et al.

[Eulerian Level set Model of FIRE Spread (ELMFIRE)](https://github.com/lautenberger/elmfire): operational wildland fire spread model, by Chris Lautenberger et al. Some of its common applications include forecasting spread of fires in real time, reconstructing spread of historical fires, quantifying landscape-scale potential fire behavior potential, and estimating annual burn probability and fire severity

[GFDS2026](https://github.com/mxd45za/GFDS2026): CUDA Fortran branch of the [Fire Dynamics Simulator (FDS)](https://github.com/firemodels/fds) for NVIDIA GPUs, by Xiao Xinming. It calculates three-dimensional low-Mach-number flow, multi-species transport, combustion, thermal radiation, and wall heat transfer.

[Trees](https://github.com/lanl/Trees): pre-processing tool used to virtually build the forest fuel arrays used by [FIRETEC](https://www.frames.gov/catalog/57519) and [QUIC-Fire](https://www.frames.gov/catalog/60612), by Alexander Josephson and joliveto1

[Wildland-urban Interface Simulator (WFDS)](https://github.com/ruddymell/wfds9977): extension of NIST's structural Fire Dynamics Simulator (FDS) to fuels that include vegetation. WFDS uses computational fluid dynamics methods to solve the governing equations for buoyant flow, heat transfer, combustion, and the thermal degradation of vegetative fuels.


### Earth System Models and Frameworks

[climber-x](https://github.com/cxesmc/climber-x): comprehensive fast Earth System Model, designed to simulate the evolution of the Earth system on time scales ranging from decades to glacial-interglacial cycles.
An associated paper is [Glacial inception through rapid ice area increase driven by albedo and vegetation feedbacks](https://cp.copernicus.org/articles/20/597/2024/), by Matteo Willeit et al., Climate of the Past (2024).

[Community Data Models for Earth Prediction Systems (CDEPS)](https://github.com/ESCOMP/CDEPS): NUOPC-compliant data components along with ESMF-based share code that enables new capabilities in selectively removing feedbacks in coupled model systems

[Earth System Modeling Framework (ESMF)](https://github.com/esmf-org/esmf): suite of software tools for developing high-performance, multi-component Earth science modeling applications, by Gerhard Theurich et al.

[Implicit Earth system Model of Intermediate Complexity (I-EMIC)](https://github.com/nlesc-smcm/i-emic): parallel Earth system model that allows the use of large-scale dynamical systems techniques, by Erik Mulder et al. The term 'implicit' refers to this model's main design feature: all model equations and constraints are solved simultaneously.

[ioapi-3.2](https://github.com/cjcoats/ioapi-3.2): provides Fortran and C APIs for environmental model data access together with related utility routines and tools for analysis and manipulation of data stored by way of that API, by cjcoats

[PSyclone](https://github.com/stfc/PSyclone): domain-specific compiler for Finite Difference/Volume/Element Earth-system models in Fortran, from stfc

[TSMP](https://github.com/HPSCTerrSys/TSMP): Terrestrial System Modeling Platform (TSMP or TerrSysMP, https://www.terrsysmp.org) is a scale-consistent, highly modular, massively parallel regional Earth system model, from HPSCTerrSys


### GIS, Coordinates, and Grids

[coordinates](https://github.com/alex-robinson/coordinates): manage grids and arbitrary sets of points, including interpolation and mapping between different coordinate systems, by alex-robinson. It also contains several helper modules that are useful generally for the manipulation of sets of points and grids.

[EarthMesh](https://github.com/zhongwangwei/EarthMesh): unstructured mesh generation tool for land surface, ocean, and atmospheric models, such as CoLM2024, by Zhongwang Wei

[fortrangis](https://github.com/ARPA-SIMC/fortrangis): collection of Fortran interfaces to some common Open Source GIS (Geographic Information System) software libraries, plus some more Fortran-specific tools, from ARPA-SIMC. The libraries interfaced at the moment are Shapelib, GDAL, Proj and ReadOSM.

[geotiff-fortran](https://github.com/ramespada/geotiff-fortran): GeoTIFF reader module by Ramiro A. Espada. GeoTIFF is based on the TIFF format and is used as an interchange format for georeferenced raster imagery.

[Map Overlay and Statistical System (MOSS)](https://github.com/OSGeo/MOSS): earliest known open-source Geographic Information System, first developed by Carl Reed in the late 1970's as part of a U.S. Fish and Wildlife Service habitat mitigation project

[Maptran 3D](https://github.com/geospace-code/maptran3d): Modern Fortran 3D coordinate conversions for geospace ecef enu eci, from geospace-code.  Similar to Python PyMap3D and Matlab Matmap3d.

[polarstereo-latlon-convert-fortran](https://github.com/nsidc/polarstereo-latlon-convert-fortran): program that transforms I,J coordinates of an SSM/I grid cell to latitude and longitude coordinates and also provides the inverse functions, from the National Snow and Ice Data Center (NSIDC)

[projcoonv](https://github.com/Francesco-Uboldi/projcoonv): interface by Francesco Uboldi to [PROJ](https://proj.org/en/stable/) generic coordinate transformation software in C that transforms geospatial coordinates from one coordinate reference system (CRS) to another

[Topo](https://github.com/NCAR/Topo): NCAR global model topography generation software for unstructured grids

[topotools](https://github.com/ARVE-Research/topotools): tools for calculating slope and other statistics and decimating very large global DEMs (Digital Elevation Models), by Leo Lai and Jed O. Kaplan


### Data Assimilation, Interpolation, and Geostatistics

[3D Magnetic Gradient Tensor Modeling at High Susceptibility (3D-MGTM-HS)](https://github.com/Yonfou/3D-MGTM-HS): code associated with the paper [A FORTRAN Program to Model Magnetic Gradient Tensor at High Susceptibility Using Contraction Integral Equation Method](https://www.mdpi.com/2075-163X/11/10/1129), by Longwei Chen and Fang Ouyang, Minerals (2021)

[Data Interpolating Empirical Orthogonal Functions (DINEOF)](https://github.com/aida-alvera/DINEOF): EOF-based method to fill in missing data from geophysical fields, such as clouds in sea surface temperature. For more information on how DINEOF works, please refer to Alvera-Azcarate et al (2005) and Beckers and Rixen (2003).

[Data-Interpolating Variational Analysis (DIVA)](https://github.com/gher-uliege/DIVA): spatial interpolation of data (analysis) in an optimal way, comparable to optimal interpolation (OI), by Sylvain Watelet et al. In comparison to OI, it takes into account coastlines, sub-basins and advection.

[External Drift Kriging (EDK)](https://github.com/mhm-ufz/EDK): program from the Helmholtz Centre for Environmental Research. An associated paper is Zink, M., R. Kumar, M. Cuntz, and L. Samaniego (2017), [A high-resolution dataset of water fluxes and states for Germany accounting for parametric uncertainty](https://github.com/mhm-ufz/EDK), Hydrol. Earth Syst. Sci., 21(3), 1769–1790, doi:10.5194/hess-21-1769-2017.

[OAK](https://github.com/gher-uliege/oak): Ocean Assimilation Kit, by Alexander Barth and Luc Vandenblucke

[Ocean Assimilation Kit (OAK)](https://github.com/gher-ulg/OAK): module for high level input/output, matrix operations, n-dimensional interpolation of arbitrary curvilinear grid, reduced-rank analysis updates, and assimilation, by Alexander Barth et al.

[snesim-standalone](https://github.com/SCRFpublic/snesim-standalone): an associated report is [Sequential simulation drawing structures from training images](https://github.com/SCRFpublic/snesim-standalone/blob/master/snesimtheory.ppt), by Sebastien Strebelle


### Other

[pySIR](https://github.com/aasensio/pySIR): Python wrapper for the Stokes Inversion based on Response functions Fortran code by Ruiz Cobo & del Toro Iniesta (1992)
