## Astronomy and Astrophysics

* [Astrometry, Ephemerides, and Positional Astronomy](#astrometry-ephemerides-and-positional-astronomy) (12)
* [Astrodynamics and Spacecraft Orbits](#astrodynamics-and-spacecraft-orbits) (8)
* [N-body and Solar System Dynamics](#n-body-and-solar-system-dynamics) (9)
* [Stellar Structure, Evolution, and Compact Objects](#stellar-structure-evolution-and-compact-objects) (18)
* [Supernovae, Nuclear Astrophysics, and Neutrinos](#supernovae-nuclear-astrophysics-and-neutrinos) (13)
* [Hydrodynamics and MHD Simulation Codes](#hydrodynamics-and-mhd-simulation-codes) (11)
* [Cosmology and Large-Scale Structure](#cosmology-and-large-scale-structure) (18)
* [Galaxies, Star Clusters, and Stellar Populations](#galaxies-star-clusters-and-stellar-populations) (13)
* [Radiative Transfer, Spectra, and Astrochemistry](#radiative-transfer-spectra-and-astrochemistry) (18)
* [Planetary Science and Exoplanets](#planetary-science-and-exoplanets) (18)
* [Solar Physics and Heliosphere](#solar-physics-and-heliosphere) (9)
* [Magnetospheres, Ionospheres, and Space Weather](#magnetospheres-ionospheres-and-space-weather) (10)
* [Data Reduction, Imaging, and Analysis](#data-reduction-imaging-and-analysis) (16)
* [Other](#other) (2)

### Astrometry, Ephemerides, and Positional Astronomy

[astro-api](https://github.com/FrankThomasTveter/astro-api): makes the astronomical calculations for yr.no, by Frank Thomas Tveter et al. The astro-api software uses the JPL ephemeride tables and the SOFA astronomical library, along with algorithms for quick and precise searches, to provide astronomical data on demand, such as sun/moon rise/set, twilight, polar day/night, moon phase, eclipse, solstice times.

[astro-fortran](https://github.com/jacobwilliams/astro-fortran): modern Fortran implementations of standard models used in fundamental astronomy, by Jacob Williams. It is a refactoring of [IAU SOFA](https://github.com/jacobwilliams/IAU_SOFA).

[astroTools](https://github.com/AstroFloyd/astroTools): command-line tools for astronomy and astrophysics, by AstroFloyd

[GaiaHub](https://github.com/AndresdPM/GaiaHub): Python/Fortran tool that computes proper motions combining data from Gaia and the Hubble Space Telescope, associated with paper [GaiaHub: A Method for Combining Data from the Gaia and Hubble Space Telescopes to Derive Improved Proper Motions for Faint Stars](https://ui.adsabs.harvard.edu/abs/2022ApJ...933...76D/abstract), by del Pino, Andrés et al., The Astrophysical Journal, Volume 933, Issue 1, id.76, 18 pp. (2022)

[libTheSky](https://github.com/MarcvdSluys/libTheSky): computes the positions and other properties of celestial bodies (Moon, planets, comets, asteroids, stars), events (e.g. lunar phases) and coordinate transformations, by Marc van der Sluys and AstroFloyd. It forms the core of the software that is used to create the Dutch popular-astronomy website http://hemel.waarnemen.com.

[moonframe](https://github.com/jacobwilliams/moonframe): library to interpolate the MOON_PA reference frame, a high-accuracy Moon body-fixed frame, without using SPICE, by Jacob Williams

[MoonSun](https://github.com/AminKH/MoonSun): routines for computing Sun and Moon position in observer's sky, by Amin KHiabani. Also [Legendre-Polynomials](https://github.com/AminKH/Legendre-Polynomials) for Legendre fuctions and polynomials in physical geodesy and [SunDials](https://github.com/AminKH/SunDials), a program to create a table of coordinates (x,y) of shadow tip of gnomon, on sundial surface.

[Naval Observatory Vector Astrometry Software (NOVAS)](https://github.com/jacobwilliams/NOVAS): integrated package of routines for computing various commonly needed quantities in positional astronomy, refactored by Jacob Williams. The package can provide, in one or two subroutine or function calls, the instantaneous coordinates of any star or planet in a variety of coordinate systems.

[PEPPER](https://github.com/jacobwilliams/pepper): Planetary Ephemerides, Positions, Pointing, Events & Rotations, by Jacob Williams. It can be thought of as a modern, thread-safe reimagining and replacement for [SPICELIB](https://naif.jpl.nasa.gov/naif/toolkit.html), the Fortran 77 SPICE library that has been developed by NASA's NAIF for decades.

[pycalc11](https://github.com/aelanman/pycalc11): Python interface by Adam Lanman for running the CALC delay modeling tool, written in Fortran, by providing parameters as astropy objects. CALC aims to compute VLBI baseline delays to picosecond precision by incorporating general relativistic deflection from the Sun, Earth, and other planets, solid Earth and ocean tide loading, and atmospheric contributions

[Space geodesy data analysis software suite (SGDASS)](https://github.com/nasa/sgdass): collection of software programs with the primary goal of support of analysis of very long baseline interferometry (VLBI) observations, by Leonid Petrov et al.

[spiralssched](https://github.com/lucasjord/spiralssched): schedules for the Southern Hemisphere Parallax Interferometric Radio Astrometry Legacy Project (SPiRALS) experiment series, including trigonometric parallax observations, test observations, compactness observations and 3D distance observations, by Lucas Hyland and Gabor Orosz


### Astrodynamics and Spacecraft Orbits

[Astrodynamics-Toolkit](https://github.com/LoayGouda/Astrodynamics-Toolkit): includes useful tools, functions, and methods to solve prominent orbital dynamics problems, by Loay Gouda. Also [initial-orbit-determination](https://github.com/LoayGouda/initial-orbit-determination) implementing the Double-R method for preliminary (initial) orbit determination using three sets of right-ascension and declination angles.

[forApollo](https://github.com/forKernels/forApollo): Apollo-era Guidance, Navigation, and Control (GNC) algorithms reimplemented in modern Fortran+Zig, by David Clabaugh with Claude. Orbital mechanics, Kalman filtering, trajectory optimization, powered descent guidance.

[Fortran-Astro](https://github.com/cengizyildirim-aerospace/Fortran-Astro): module for calculating [orbital elements](https://en.wikipedia.org/wiki/Orbital_elements), by Cengiz Yıldırım

[fortran-astrodynamics](https://github.com/Yuricst/fortran-astrodynamics): astrodynamics routines by Yuricst

[Fortran-Astrodynamics-Toolkit](https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit): aims to be a comprehensive library, written in modern Fortran (Fortran 2003/2008), of all the standard orbital mechanics algorithms, by Jacob Williams

[halo](https://github.com/jacobwilliams/halo): orbit solver that can be used to generate long-duration Earth-Moon halo orbits in the ephemeris model. Reference: J. Williams et al., [Targeting Cislunar Near Rectilinear Halo Orbits for Human Space Exploration](https://www.researchgate.net/publication/322526659_Targeting_Cislunar_Near_Rectilinear_Halo_Orbits_for_Human_Space_Exploration), 27th AAS/AIAA Space Flight Mechanics Meeting, 2017

[NPI Ephemeris Propagation Tool with Uncertainty Extrapolation (NEPTUNE)](https://github.com/Space-Systems/neptune): state-of-the-art numerical orbit propagator, from Space-Systems. It allows the extrapolation of a state vector and the associated uncertainty forward and backward in time.

[Quadratic Interpolated State Transition (libqist)](https://github.com/DavidACunningham/libqist): library for fast propagation of second-order relative motion around arbitrary SPICE kernels, by David Cunningham and Ryan P. Russell. Since current and future space mission planning can require relative motion in regimes that are highly non-Keplerian and potentially non-linear, QIST is an attempt to build a generalized relative motion framework for a broad class of gravitational dynamics.


### N-body and Solar System Dynamics

[Collinear-Lagrange-Points](https://github.com/tstenborg/Collinear-Lagrange-Points): command line application demonstrating Newton-Raphson convergence on collinear solutions to the circular restricted three-body problem, by Travis Stenborg. Optional displacement of the collinear Lagrange points due to radiation pressure, relevant to small bodies such as asteroidal dust particles, is incorporated.

[mercury](https://github.com/smirik/mercury): N-Body integrator based on Bulirsh-Stoer, Everhart and other methods, originally by John E. Chambers, that can integrate any star system, such as the Solar System

[mercury](https://github.com/Fenu24/mercury): modified version of the N-body code mercury, by John E. Chambers, associated with the paper [Mercury and OrbFit packages for numerical integration of planetary systems: implementation of the Yarkovsky and YORP effects](https://doiserbia.nb.rs/Article.aspx?id=1450-698X2204051F), by 
M. Fenucci and B. Novaković, <i>Serbian Astronomical Journal</i> (2022)

[oorb](https://github.com/oorb/oorb): contains the statistical orbital ranging method (hereafter referred to as Ranging). Ranging is used to solve the orbital inverse problem of computing non-Gaussian orbital-element probability density functions based on input astrometry.

[OrbFit](https://github.com/Fenu24/OrbFit): this version of the OrbFit package, by Marco Fenucci, contains a modified version of the orbit9 integrator. The integrator has been modified to integrate the spin axis dynamics of small asteroids, due to the Yarkovsky–O'Keefe–Radzievskii–Paddack (YORP) effect.

[semianalyticResonance](https://github.com/NicolasPan/semianalyticResonance): Python class by Nicolas Pan providing resonance information using semianalytic methods coded in Fortran and developed in the paper [Semianalytical model for planetary resonances. Application to planets around single and binary stars](https://www.aanda.org/articles/aa/pdf/2021/02/aa39764-20.pdf) by Tabaré Gallardo et al., <i>Astronomy & Astrophysics</i> (2021)

[SMERCURY-T](https://github.com/SMKreyche/SMERCURY-T): upgrade of the SMERCURY orbital integrator that includes modules to enable the solar tidal spin torque as well as the general relativistic force, by Steven M. Kreyche

[swiftest](https://github.com/carlislewishard/swiftest): n-body Integrator for gravitational systems, by Carlisle Wishard et al. It contains the Wisdom-Holman Mapping (WHM), Regularized Mixed Variable Symplectic (RMVS), Democratic Heliocentric (HELIO), and Symplectic Massive Body Algorithm (SyMBA) numerical integrators.

[swiftest](https://github.com/MintonGroup/swiftest): models the long-term dynamical dynamics of n-body systems with a dominant central body, like the solar system, by David Minton et al. It is a re-write of the [Swifter](https://www.boulder.swri.edu/swifter/) software package that incorporates modern programming techniques and performance improvements.


### Stellar Structure, Evolution, and Compact Objects

[code-ans-qnm-share](https://github.com/SYLau/code-ans-qnm-share): computes quasi-normal modes of anisotropic neutron stars, by Vincent Lau Shu Yan

[Compact Object Synthesis and Monte Carlo Investigation Code (COSMIC)](https://github.com/COSMIC-PopSynth/COSMIC): rapid binary population synthesis suite with a special purpose of generating realistic compact binary populations. COSMIC can also be used to evolve binaries with BSE in a python environment.

[dStar](https://github.com/nworbde/dStar): computing neutron star structure and evolution, by Edward Brown et al.

[etfFinal](https://github.com/mgeshelley/etfFinal): Neutron star inner crust code, by mgeshelley

[fortranMR](https://github.com/jaiken17/fortranMR): library for reading output files generated by [MESA](https://github.com/MESAHub/mesa) (Modules for Experiments in Stellar Astrophysics), by Joshua Aiken. It extends [fortranDF](https://github.com/jaiken17/fortranDF) to read in files as a data frame.

[GYRE Stellar Oscillation Code](https://github.com/rhdtownsend/gyre): Given an input stellar model, GYRE calculates the eigenfrequencies and eigenfunctions for the normal oscillation modes of the model, by rhdtownsend et al. These data can be put to a variety of uses; the most common is to compare them against observed oscillation frequencies of a star, allowing constraints on the star's fundamental parameters (mass, radius, etc.) to be established — the discipline of asteroseismology.

[iso](https://github.com/aarondotter/iso): transforms MESA history files into a uniform basis for interpolation and then constructs new stellar evolution tracks and isochrones from that basis. An associated paper is [MESA Isochrones and Stellar Tracks (MIST) 0: Methods for the Construction of Stellar Isochrones](https://iopscience.iop.org/article/10.3847/0067-0049/222/1/8), by Aaron Dotter, The Astrophysical Journal Supplement Series (2016).

[MESA_custom_colours](https://github.com/nialljmiller/MESA_custom_colours): extension for the Modules for Experiments in Stellar Astrophysics (MESA) toolkit, designed to enable synthetic photometry calculations and provide additional stellar evolution diagnostics, by Niall J. Miller and M. Joyce

[METhod of Interpolation for Single Star Evolution (METISSE)](https://github.com/TeamMETISSE/METISSE): code package designed for rapidly computing the evolution of a large number of stars by interpolating within a set of pre-computed evolutionary tracks. An associated paper is [Modelling stellar evolution in mass-transferring binaries and gravitational-wave progenitors with metisse](https://academic.oup.com/mnras/article/525/1/933/7235087), by Poojan Agrawal et al., <i>Monthly Notices of the Royal Astronomical Society</i> (2023).

[Modules for Experiments in Stellar Astrophysics (MESA)](https://github.com/MESAHub/mesa): allow users to run experiments in stellar evolution. Stellar evolution calculations (i.e., stellar evolution tracks and detailed information about the evolution of internal and global properties) are a basic tool that enable a broad range of research in astrophysics. 

[msg](https://github.com/rhdtownsend/msg): Multidimensional Spectral Grids -- project for evaluating radiant properties of stellar atmospheres by rhdtownsend

[Pulse_Profile_Simulation](https://github.com/edavurgun/Pulse_Profile_Simulation): code for a relativistic pulse profile simulation from a rotating neutron star with one or two hot spots on its surface, by Eda Vurgun, based on the paper [Hot spots on neutron stars - The near-field gravitational lens](https://ui.adsabs.harvard.edu/abs/1983ApJ...274..846P/abstract), by K. R. Pechenick et al., <i>Astrophysical Journal</i> (1983). Also [SPMHD](https://github.com/edavurgun/SPMHD) for numerical simulations with smoothed particle magnetohydrodynamics.

[STARS](https://github.com/UoA-Stars-And-Supernovae/STARS): Aotearoa STARS code of the Jan Eldridge research group, forked from the original stellar evolution code of Peter Eggleton

[Triple stellar evolution (TSE)](https://github.com/stegmaja/TSE): single stellar evolution and binary interactions are modelled in Python using the binary population synthesis Fortran code [MOBSE](https://mobse-webpage.netlify.app/). An associated paper is [Evolution of massive stellar triples and implications for compact object binary formation](https://academic.oup.com/mnras/article/516/1/1406/6680250), by Jakob Stegmann et al., Monthly Notices of the Royal Astronomical Society (2022).

[TRIPTYCH](https://github.com/pau-amaro-seoane/triptych): simulates the collision of two stars, including the orbital trajectories, merger, and evolution of the merger product, by Pau Amaro Seoane and James C. Lombardi Jr. The code therefore joins three branches of stellar astrophysics: dynamics, hydrodynamics and evolution.

[tycho](https://github.com/aerhianna/tycho): hydrodynamics/evolution code and suite of analysis programs. An associated paper is [TYCHO: Stellar evolution code](2013), by D. Arnett

[White Dwarf Evolution Code (WDEC)](https://github.com/kim554/wdec): code associated with paper [WDEC: A Code for Modeling White Dwarf Structure and Pulsations](https://iopscience.iop.org/article/10.3847/1538-3881/aab70e) (2018), by Agnès Bischoff-Kim and Michael H. Montgomery

[Yale Rotating Evolution Code (YREC)](https://github.com/yreclab/yrec): pseudo-2D stellar evolution code with rotation, modern microphysics, and starspots, by Lyra Cao and Kaili Cao


### Supernovae, Nuclear Astrophysics, and Neutrinos

[1-D-Supernova-shock-radius-evolution](https://github.com/lollocava00/1-D-Supernova-shock-radius-evolution): 1-D version of the [ZEUS 2-D CODE](https://www.astro.princeton.edu/~jstone/zeus.html) which solves hydrodynamic equations is applied to a SuperNova Remnant (SNR), by Lorenzo Cavazzini

[Complete History of Interaction-Powered Supernovae (CHIPS)](https://github.com/DTsuna/CHIPS): simulates the circumstellar matter and light curves of interaction-powered transients, by DTsuna et al. Coupling the MESA stellar evolution code and codes implemented by the authors, the user can obtain the circumstellar matter profile and light curves of the interaction-powered supernovae.

[GR1D](https://github.com/evanoconnor/GR1D): general relativistic, spherically symmetry, neutrino transport code for stellar collapse. Associated paper: [An Open-Source Neutrino Radiation Hydrodynamics Code for Core-Collapse Supernovae](https://iopscience.iop.org/article/10.1088/0067-0049/219/2/24), by Evan O'Connor, Astrophysical Journal Supplement Series, Volume 219, Number 2 (2015)

[KiloNova Explosion Code (kNEC)](https://github.com/StevenWu1999/KNEC): simulates hydrodynamical evolution of BNS merger ejecta and the corresponding kilonova emission, by Zhenyu Wu. It is based on the SNEC code by Morozova et al., which is a Lagrangian radiation-hydrodynamics code for core-collapse supernova explosion.

[Microphysics](https://github.com/starkiller-astro/Microphysics): collection of astrophysical microphysics routines for stellar explosions, by Michael Zingale et al.

[NuLib](https://github.com/evanoconnor/NuLib): provides a basic standard set of neutrino matter interaction routines that can be readily incorporated in radiation-hydrodynamics codes for physics benchmarking, by Evan O'Connor et al.

[Starlib: Thermonuclear Rate Library](https://github.com/Starlib/Rate-Library): library of thermonuclear reaction and laboratory weak interaction rates. It can be used for studies of stellar models and nucleosynthesis.

[SuperNu](https://github.com/lanl/SuperNu): Monte Carlo radiative transfer for supernova and kilonova spectra. An associated paper is [Radiation Transport for Explosive Outflows: Opacity Regrouping](https://iopscience.iop.org/article/10.1088/0067-0049/214/2/28), by Ryan T. Wollaeger and Daniel R. van Rossum, <i>Astrophysical Journal</i> (2024).

[synow](https://github.com/eabaron/synow): embodiment of the [Elementary Supernova Framework](https://www.physics.unlv.edu/~jeffery/astro/radtran/jerus.pdf) as developed by David Branch and David Jeffery, by Adam Fisher et al.

[Toolkit for High-ORder Neutrino Radiation Hydrodynamics (thornado)](https://github.com/endeve/thornado): neutrino radiation-hydrodynamics code aiming to simulate core-collapse supernovae using discontinuous Galerkin methods, by Eirik Endeve et al.

[weaklib](https://github.com/starkiller-astro/weaklib): code library for astrophysical applications, from starkiller-astro. It provides preprocessed equation of state (EoS) and neutrino opacity tables for use in neutrino transport calculations.

[WinNet](https://github.com/nuc-astro/WinNet): single zone nuclear reaction network, capable of calculating many different nucleosynthesis processes (i.e., r-process, nup-process, explosive nucleosynthesis, and many more), associated with paper [The Nuclear Reaction Network WinNet](https://iopscience.iop.org/article/10.3847/1538-4365/acf033), by M. Reichert et al., Astrophysical Journal (2023)

[XNet](https://github.com/starkiller-astro/XNet): thermonuclear reaction network for astrophysical applications, using a variety of temporal integration techniques, from starkiller-astro. It is written in portable modern Fortran and makes use of a variety of matrix solving packages to obtain excellent speed (as much as 50% of peak) on as many platforms as possible.


### Hydrodynamics and MHD Simulation Codes

[CUMC3D-Ver1.28](https://github.com/leon-astrophy/CUMC3D-Ver1.28): parallel code for high-energy astrophysical simulations, by Ho Sang (Leon) Chan et al. It includes basic MHD solvers and models for simulating accretion discs around supermassive black holes.

[DUMSES-hybrid](https://github.com/marcjoos-cea/dumses-hybrid): 3D MPI/OpenMP & MPI/OpenACC Eulerian second-order Godunov (magneto)hydrodynamic simulation code in cartesian, spherical and cylindrical coordinates, by Marc Joos

[HORMONE](https://github.com/ryosuke-hirai/HORMONE): 3D grid-based Godunov-type magnetohydrodynamics code that uses the HLLD approximate Riemann solver, by Ryosuke Hirai et al. The main feature is the "hyperbolic self-gravity" solver, which enhances the computational cost for Newtonian self-gravity simulations by a significant margin.

[legolas](https://github.com/n-claes/legolas): modern tool for MHD spectroscopy, by n-claes

[MAESTRO](https://github.com/AMReX-Astro/MAESTRO): solves the equations of low Mach number hydrodynamics for stratified atmospheres/stars with a general equation of state, from AMReX-Astro

[Pade-disk-code](https://github.com/NASA-Planetary-Science/Pade-disk-code): simulates hydrodynamic turbulence in protoplanetary disks using a Pade/compact scheme, by Karim Shariff

[phantom](https://github.com/danieljprice/phantom): 3D Smoothed Particle Hydrodynamics and Magnetohydrodynamics code for astrophysics, by Daniel Price and others

[PIERNIK](https://github.com/piernik-dev/piernik): grid-based MHD code using conservative numerical schemes: relaxing TVD scheme (Pen et al., 2003; Trac & Pen, 2003) and the recently implemented HLLD approximate Riemann MHD solver (Miyoshi & Kusano, 2005) combined with the Dedner et al. (2002) divergence cleaning algorithm. 

[ramses](https://github.com/ALaDyn/ramses): models astrophysical systems, featuring self-gravitating, magnetised, compressible, radiative fluid flows. It is based on the Adaptive Mesh Refinement (AMR) technique on a fully-threaded graded octree.

[shark](https://github.com/ulebreui/shark): code associated with [Protostellar collapse simulations in spherical geometry with dust coagulation and fragmentation](https://academic.oup.com/mnras/article-abstract/518/3/3326/6815728) (2023), by Ugo Lebreuilly, Valentin Vallucci-Goy, Vincent Guillet, Maxime Lombart, and Pierre Marchand, Monthly Notices of the Royal Astronomical Society, Volume 518, Issue 3, Pages 3326–3343

[starsmasher](https://github.com/jalombar/starsmasher): smoothed particle hydrodynamics code for smashing stars (and planets), by jalombar


### Cosmology and Large-Scale Structure

[Adaptive Spherical Overdensity Halo Finder (ASOHF)](https://github.com/dvallesp/ASOHF): primarily designed to identify bound dark matter structures (dark matter haloes), as well as their stellar counterparts (galaxies) in the outputs of cosmological simulations. Associated paper: [The halo-finding problem revisited: a deep revision of the ASOHF code](https://www.aanda.org/articles/aa/full_html/2022/08/aa43712-22/aa43712-22.html), by David Vallés-Pérez, Susana Planelles, and Vicent Quilis, Astronomy&Astrophysics, 664 (2022).

[Algorithm for Void Identification in coSMology (AVISM)](https://github.com/oscarmonllor99/AVISM): void finder algorithm combining both geometrical and dynamical information in order to identify voids within a specific input region in which a given set of particles (or a grid) have matter (density) and velocities well defined, by Óscar Monllor-Berbegal et al.

[BI-spectra and Non-Gaussianity Operator (BINGO)](https://github.com/dkhaz/bingo): numerically evaluates the scalar bi-spectrum and the non-Gaussianity parameter fNL in single field inflationary models involving the canonical scalar field, by dkhaz. The code is based on the Maldacena formalism to evaluate the bi-spectrum. 

[Cactus Code Thorn ICPertFLRW_GRH](https://github.com/robynlm/ICPertFLRW_GRH): a related paper is [Structure formation and quasispherical collapse from initial curvature perturbations with numerical relativity simulations](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.107.123536), by Robyn L. Munoz and Marco Bruni, <i>Physical Review D</i> (2023)

[CAMB](https://github.com/cmbant/CAMB): code for Anisotropies in the Microwave Background, by cmbant

[Commander](https://github.com/Cosmoglobe/Commander): optimal Monte-carlo Markov chAiN Driven EstimatoR which implements fast and efficient end-to-end CMB posterior exploration through Gibbs sampling, from Cosmoglobe

[Cosmology Object Oriented Package (COOP)](https://github.com/zqhuang/COOP): Reference: [Observational effects of a running Planck mass](https://arxiv.org/abs/1511.02808), by Zhiqi Huang 

[CosmoSIS](https://cosmosis.readthedocs.io/en/latest/): cosmological parameter estimation code, by joezuntz et al. It is a framework for structuring cosmological parameter estimation with a focus on flexibility, re-usability, debugging, verifiability, and code sharing in the form of calculation modules.

[ECLIPSE](https://github.com/CosmoTool/ECLIPSE): code for [paper](https://iopscience.iop.org/article/10.1088/1475-7516/2021/07/034) "ECLIPSE: a fast Quadratic Maximum Likelihood estimator for CMB intensity and polarization power spectra" (2021), by J.D. Bilbao-Ahedo et al.

[F-CUDA_corr](https://github.com/SangkaAnut/F-CUDA_corr): replacement for TreeCorr v5.1.4 delivering numerical parity (zero boundary-tie mismatches) across all 2-point and 3-point weak-lensing and clustering correlation functions, on both CPU and NVIDIA GPUs, by SangkaAnut

[fastSHT](https://github.com/liuhao-cn/fastSHT): code associated with the paper [Accelerating spherical harmonic transforms for a large number of sky maps](https://arxiv.org/abs/2208.10154), by Chi Tian, Siyu Li, and Hao Liu

[FLRWSolver_public](https://github.com/hayleyjm/FLRWSolver_public): provides cosmological initial conditions for the Einstein Telescope. A related preprint is [Inhomogeneous Cosmology with Numerical Relativity](https://arxiv.org/abs/1611.05447) by Hayley J. Macpherson et al., (2017).

[GRAph Made Statistics for Cosmological Information (Gramsci)](https://github.com/csabiu/Gramsci): higher-order correlation function code driven by a custom graph database and a powerful kd-tree implementation, running in serial, OpenMP, MPI and hybrid parallel schemes, by Cristiano Sabiu et al.

[HMcode](https://github.com/alexander-mead/HMcode): augmented halo model for accurate non-linear matter power spectrum calculations, by Alexander Mead and Tilman Troester.

[Mock AMR Sunyaev-Zeldovich Calculator (MASC)](https://github.com/oscarmonllor99/MASC): package associated with the paper [Imprints of the internal dynamics of galaxy clusters on the Sunyaev–Zeldovich effect](https://www.aanda.org/articles/aa/full_html/2024/06/aa48967-23/aa48967-23.html), by Óscar Monllor-Berbegal et al., <i>Astronomy & Astrophysics</i> (2024)

[stingray](https://github.com/obreschkow/stingray): mock cone facility for astrophysical applications, by Danail Obreschkow. Also [nbodyx](https://github.com/obreschkow/nbodyx) to run direct gravitational N-body simulations, [procorr](https://github.com/obreschkow/procorr) to compute several correlation functions of periodic 3D density fields in a cubic box, and [surfsuite](https://github.com/obreschkow/surfsuite), a suite of routines to handle the particle data (positions and velocities) in large cosmological simulations, especially the [SURFS simulations](https://research-repository.uwa.edu.au/en/publications/surfs-riding-the-waves-with-synthetic-universes-for-surveys) produced at ICRAR.

[TRECS](https://github.com/abonaldi/TRECS): code to produce radio sources catalogs with user-defined frequencies, area and depth, associated with the paper [The Tiered Radio Extragalactic Continuum Simulation (T-RECS)](https://academic.oup.com/mnras/article/482/1/2/5108200), by Anna Bonaldi et al., <i>Monthly Notices of the Royal Astronomical Society</i> (2019)

[universe-age](https://github.com/shu-yusa/universe-age): calculate the age of the universe for various parameters by integrating Friedmann Equation, by shu-yusa


### Galaxies, Star Clusters, and Stellar Populations

[DYnamics, Age and Metallicity Indicators Tracing Evolution (DYNAMITE)](https://github.com/dynamics-of-stellar-systems/dynamite): Schwarzschild- and stellar-population modelling of stellar systems

[evelchemevol](https://github.com/lukeshingles/evelchemevol): one-zone closed-box chemical evolution code written in Fortran with OpenMP, by lukeshingles

[galacticus](https://github.com/galacticusorg/galacticus): semi-analytic model of galaxy formation - a powerful toolkit for modeling the physics of how galaxies form

[GALAXEV-fortran](https://github.com/gbruzual/GALAXEV-fortran): Galaxy Spectral Evolution Library, by G. Bruzual and S. Charlot

[JSPAM](https://github.com/jfwallin/JSPAM): software for simulating interacting galaxies using a restricted three-body approximation, in Fortran, Java, JavaScript, and Python, by aholinch and John Wallin

[magmaps](https://github.com/glendama/magmaps): Generates magnification maps for extragalactic microlensing studies using the [Poisson and Inverse Polygon method](https://www.aanda.org/articles/aa/full_html/2021/09/aa40527-21/aa40527-21.html), by glendama. The code incorporates the presence of smoothly distributed matter, as well as two types of randomly distributed microlenses (stars and primordial black holes).

[magnetizer](https://github.com/luizfelippesr/magnetizer): post-processes the output of a semi-analytic model of galaxy formation and produces a catalogue of galaxies with detailed radial dependent ISM properties, including magnetic fields, by luizfelippesr

[MCGSuite](https://github.com/CIRADA-Tools/MCGSuite): set of codes designed to generate mock observations of tilted ring models, by Nate Deg and K. Spekkens. These mock observations mimic observations of axisymmetric HI gas disks. 

[MESSY](https://github.com/pau-amaro-seoane/MESSY): Hénon-style Monte-Carlo code to simulate spherical stellar clusters and galactic nuclei; i.e. Monte Carlo simulations for stellar dynamics, associated with the paper [Stellar Remnants in Galactic Nuclei: Mass Segregation](https://iopscience.iop.org/article/10.1086/506193), by Marc Freitag et al., Astrophysical Journal (2006)

[Nbody6++GPU - Beijing version](https://github.com/nbody6ppgpu/Nbody6PPGPU-beijing): N-body star cluster simulation code, by Rainer Spurzem and team. It is an offspring of Sverre Aarseth's direct N-body [codes](http://www.sverre.com/).

[python-fsps](https://github.com/dfm/python-fsps): Python bindings to Charlie Conroy's Flexible Stellar Population Synthesis (FSPS) Fortran code

[Starburst99](https://github.com/1digitaldesign/starburst99-v7.0.2): stellar population synthesis code for modeling the spectrophotometric and related properties of star-forming galaxies, by Claus Leitherer, updated by 1digitaldesign

[Yet Another Particle Simulation (YAPS)](https://github.com/Daniel-Harrington/YAPS): high-performance astrophysics simulation modeling black hole migration resulting from the merger of a large host galaxy with a smaller galaxy, by Daniel Harrington et al. The simulation uses CUDA acceleration and Fourier transforms to compute gravitational interactions between 100 million particles, including two supermassive black holes (SMBHs). 


### Radiative Transfer, Spectra, and Astrochemistry

[EQUIB](https://github.com/equib/EQUIB): solves the statistical equilibrium equation for each ion and yields atomic level populations and line emissivities for given physical conditions, namely electron temperature and electron density, appropriate to the zones in an ionized nebula where the ions are expected to exist, by I. D. Howarth et al.

[IONeq](https://github.com/efraingatuzz/IONeq): X-ray high-resolution photoabsorption model which compute the absorption coefficient assuming ionization equilibrium, associated with the paper [Probing the structure of the gas in the Milky Way through X-ray high-resolution spectroscopy](https://academic.oup.com/mnras/article/474/1/696/4569206), by Efraín Gatuzz and Eugene Churazov, Monthly Notices of the Royal Astronomical Society (2018)

[kcarta_gen](https://github.com/sergio66/kcarta_gen): fast, accurate, easy-to-use pseudo-monochromatic radiative transfer code, by sergio66

[kemimo](https://github.com/ssjensen92/kemimo): three-phase gas-grain astrochemical model, associated with the paper [Modeling chemistry during star formation: water deuteration in dynamic star-forming regions](https://www.aanda.org/articles/aa/full_html/2021/05/aa40196-20/aa40196-20.html), by S. S. Jensen et al., <i>Astronomy & Astrophysics</i> (2021)

[MCMax3D](https://github.com/michielmin/MCMax3D): Monte Carlo radiative transfer and disk modelling tool, described [here](https://www.exoclouds.com/Software/). It sets up a disk structure using physical processes or a parameterised structure.

[Molecular atmospheric Absorption with Rapid and Flexible Analysis (MARFA)](https://github.com/Razumovskyy/MARFA): tool designed to calculate volume absorption coefficients or monochromatic absorption cross-sections using initial spectroscopic data from spectral databases and atmospheric data from an external file, by Mikhail Razumovskiy

[myRadex](https://github.com/fjdu/myRadex): similar to [radex](https://github.com/uclchem/SpectralRadex), with a different way to solve the statistical equilibrium problem, by Fujun Du

[NEAT](https://github.com/rwesson/NEAT): calculates chemical abundances in photoionised nebulae, by Roger Wesson et al. It can propagate uncertainties and compensate for measurement biases affecting weak lines.

[Optab](https://github.com/nombac/optab): computes opacity based on user-provided chemical equilibrium abundances, and outputs mean opacities as well as monochromatic opacities, by Shigenobu Hirose. Consequently, one can have opacity tables consistent with one's equation of state.

[optool](https://github.com/cdominik/optool): computes complex dust particle opacities from the command line, by Carsten Dominik and Ryo Tazaki. It is derived from Michiel Min’s DHS [OpacityTool](https://dianaproject.wp.st-andrews.ac.uk/data-results-downloads/fortran-package/) and also implements Ryo Tazaki’s MMF theory for highly porous aggregates.

[pymoog](https://github.com/MingjieJian/pymoog): Python 3 wrapper for running the LTE spectrum synthesis part of the Fortran code [MOOG](https://www.as.utexas.edu/~chris/moog.html) by Chris Sneden

[RADMC-3D Version 2.0](https://github.com/dullemond/radmc3d-2.0): computes the observational appearance of an astrophysical object on the sky of the observer, by dullemond. It solves the non-local radiative transfer problem of dusty media, including thermal radiative transport and scattering.

[radtrancode](https://github.com/nemesiscode/radtrancode): radiative transfer calculations and retrievals, originally written in Oxford University.

[riaf-sed](https://github.com/rsnemmen/riaf-sed): computes spectral energy distributions of radiatively inefficient accretion flows (RIAFs) around black holes, by rsnemmen

[SpectralRadex](https://github.com/uclchem/SpectralRadex): Python library for spectral modelling and RADEX, by Jon Holdship et al. SpectralRadex uses F2PY to compile a version of RADEX written in modern Fortran, most importantly dropping the use of common blocks. As a result, running a RADEX model creates no subprocesses and can be parallelized.

[Turbospectrum_NLTE](https://github.com/bertrandplez/Turbospectrum_NLTE): synthetic stellar spectra calculator in local/non-local thermodynamic equilibirum (LTE/NLTE), by Bertrand Plez et al.

[UCLCHEM](https://github.com/uclchem/UCLCHEM): gas-grain chemical code for Astrochemistry

[vkompth](https://github.com/candebellavita/vkompth): code associated with paper [vKompth: a variable Comptonization model for low-frequency quasi-periodic oscillations in black hole X-ray binaries](https://academic.oup.com/mnras/article/515/2/2099/6649330), by Candela Bellavita et al., Monthly Notices of the Royal Astronomical Society (2022)


### Planetary Science and Exoplanets

[ATES-Code](https://github.com/AndreaCaldiroli/ATES-Code): ATES hydrodynamics code, by AndreaCaldiroli, computes the temperature, density, velocity and ionization fraction profiles of highly irradiated planetary atmospheres, along with the current, steady-state mass loss rate.

[BEAM_beta](https://github.com/NASA-Planetary-Science/BEAM_beta): Monte Carlo radiative transfer Code for studies of Saturn's rings, by Daniel Olson

[D-NEAs](https://github.com/Fenu24/D-NEAs): Asteroid Thermal Inertia Analyzer (ASTERIA) software. An associated paper is [The low surface thermal inertia of the rapidly rotating near-Earth asteroid](https://www.aanda.org/articles/aa/abs/2023/07/aa46160-23), by M. Fenucci et al., Astronomy and Astrophysics (2023)

[ellc](https://github.com/pmaxted/ellc): code associated with paper [ellc: A fast, flexible light curve model for detached eclipsing binary stars and transiting exoplanets](https://www.aanda.org/articles/aa/abs/2016/07/aa28579-16/aa28579-16.html), by Pierre Maxted, <i>Astronomy & Astrophysics</i> (2016)

[exotrending](https://github.com/oscaribv/exotrending): fast and easy-to-use light curve detrending software for exoplanets, from oscaribv

[GAS gianT modeL for Interiors (GASTLI)](https://github.com/lorenaacuna/GASTLI): coupled interior-atmosphere model to unveil gas giant composition, by Lorena Acuña. It allows the computation of mass-radius curves, thermal evolution curves, and interior composition retrievals to fit a interior structure model to mass, radius, age, and if available, atmospheric metallicity data.

[img2nc](https://github.com/ShinobuAmasaki/img2nc): converts planetary Digital Elevation Model (DEM) data into NetCDF, allowing one to draw a topographic map of the Moon, by ShinobuAmasaki. 

[Mars Subsurface Ice Model (MSIM)](https://github.com/nschorgh/MSIM): thermal and ice evolution models for Mars, by Norbert Schörghofer

[MGITM](https://github.com/dpawlows/MGITM): 3-D GCM of Mars atmosphere from the surface to 300 km aimed at solving for the dynamics of the upper atmosphere, by dpawlows

[Mini-chem](https://github.com/ELeeAstro/mini_chem): kinetic chemistry network solver primarily for gas giant atmospheric modelling, pared down from the large chemical networks, associated with paper [A mini-chemical scheme with net reactions for 3D general circulation models II. 3D thermochemical modelling of WASP-39b and HD 189733b](https://www.aanda.org/articles/aa/abs/2023/04/aa45473-22/aa45473-22.html), by Elspeth K. H. Lee, Shang-Min Tsai, Mark Hammond, and Xianyu Tan, Volume 672 (2023)  Astronomy&Astrophysics, 672 (2023) A110

[NASA Ames Legacy Mars Global Climate Model](https://github.com/nasa/legacy-mars-global-climate-model): uses a modified version of the ARIES/GEOS dynamical core coupled with a set of Mars physics packages to simulate the martian climate. 

[NASA Ames Mars Global Climate Model (AmesGCM)](https://github.com/nasa/AmesGCM): simulates the atmosphere and climate of the planet Mars using an external finite volume dynamical core to predict the global atmospheric state given various planetary parameters and physical parameters.

[NormalModes](https://github.com/js1019/NormalModes): applies a combination of several highly parallel algorithms to compute the planetary interior normal modes, by js1019

[PATMO](https://github.com/SophiaAtmo/PATMO): flexible code aimed at modelling 1D planetary atmospheres including (photo)chemistry, molecular/eddy diffusion, and multi-frequency radiative transfer, by Tommaso Grassi. It is partially based on [KROME](https://www.kromepackage.org/), as it produces optimized problem-dependent Fortran code by using a Python pre-processor.

[PhotochemPy](https://github.com/Nicholaswogan/PhotochemPy): photochemical model of rocky planet's atmospheres, by Nicholaswogan. Given inputs, like the stellar UV flux, the atmospheric temperature structure, etc., this code will find the steady-state chemical composition of an atmosphere, or evolve atmospheres through time. [Photochem](https://github.com/Nicholaswogan/photochem) is a rewrite in modern Fortran.

[Planetary Atmosphere Chemistry and Temperature (PACT)](https://github.com/marcelinoagundez/pact): computes self-consistently the 1D vertical distribution of temperature (through radiative-convective equilibrium) and disequilibrium chemical composition (including thermochemical kinetics, photochemistry, and vertical mixing) in a planetary atmosphere. An associated paper is [The mutual influence of disequilibrium composition and temperature in exoplanet atmospheres](https://arxiv.org/abs/2506.11658), by Marcelino Agundez, <i>Astronomy & Astrophysics</i> (2025). Also [Atmospheric Chemical Equilibrium (ACE)](https://github.com/marcelinoagundez/ace), a code that computes the chemical equilibrium composition for a given elemental composition and pressure-temperature profile.

[Planetary Code Collection](https://github.com/nschorgh/Planetary-Code-Collection): Thermal and Ice Evolution Models for Planetary Surfaces, by Norbert Schorghofer

[squishyplanet](https://github.com/ben-cassese/squishyplanet): package for modeling non-spherical exoplanets, by Ben Cassese et al, [published](https://joss.theoj.org/papers/10.21105/joss.06972) in the <i>Journal of Open Source Software</i> (2024)


### Solar Physics and Heliosphere

[ConFlow: Convective Flow Generator](https://github.com/predsci/ConFlow): computes a sequence of velocity maps for supergranule flows on the surface of the Sun, by R. M. Caplan and Raphael Attie. Such photospheric velocity fields are essential for developing and testing realistic flux transport models and the analysis techniques for observational data.

[FastQSL](https://github.com/el2718/FastQSL): code associated with Zhang, P., Chen, J., Liu, R. and Wang, C., [FastQSL: A Fast Computation Method for Quasi-separatrix Layers](https://iopscience.iop.org/article/10.3847/1538-4357/ac8d61). The Astrophysical Journal, 2022, 937, 26

[hazel2](https://github.com/aasensio/hazel2): synthesis and inversion of Stokes profiles caused by the joint action of atomic level polarization and the Hanle and Zeeman effects, by aasensio

[High-performance Flux Transport (HipFT)](https://github.com/predsci/HipFT): computational core of the upcoming Open-source Flux Transport (OFT) software suite, from Predictive Science. OFT is a complete system for generating full-Sun magnetograms through acquiring & processing observational data, generating realistic convective flows, and running the flux transport model.

[LAPS](https://github.com/chenshihelio/LAPS): UCLA-Pseudo-Spectral is a 3D MPI-parallelized Fourier-transform-based pseudo-spectral Hall-MHD code, with corotating-expanding-box-model implemented, by Chen Shi

[MHD](https://github.com/JaimanP1/MHD): outputs both binary and vdc data to generate Magnetic Flux ropes in quadrupolar photosphere topologies for Coronal Mass Ejections, by Jaiman Parekh and Satoshi Inoue

[POT3D: High Performance Potential Field Solver](https://github.com/predsci/POT3D): computes potential field solutions to approximate the solar coronal magnetic field using observed photospheric magnetic fields as a boundary condition. A version of POT3D that includes GPU-acceleration with both MPI+OpenACC and MPI+OpenMP was released as part of the Standard Performance Evaluation Corporation's (SPEC) beta version of the SPEChpc(TM) 2021 benchmark suites.

[SFT-1D](https://github.com/sr-dash/SFT-1D): surface flux transport modelling in one dimension (latitude), by Soumyaranjan Dash

[stochastic-parker](https://github.com/xiaocanli/stochastic-parker): solves the Parker’s transport equation (and its extensions) using the stochastic method. Associated paper: [Modeling Electron Acceleration and Transport in the Early Impulsive Phase of the 2017 September 10th Solar Flare](https://iopscience.iop.org/article/10.3847/1538-4357/ac6efe), by Xiaocan Li, Fan Guo, Bin Chen, and Chengcai Shen, and Lindsay Glesener, The Astrophysical Journal Jun 2022


### Magnetospheres, Ionospheres, and Space Weather

[AI-based Reconstruction of the Geospace Unified System (ARGUS)](https://github.com/grantkstephens/ARGUS): an associated paper is [Global Empirical Picture of Magnetospheric Substorms Inferred From Multimission Magnetometer Data](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2018JA025843), by G. K. Stephens et al., <i>JGR Space Physics</i> (2019)

[ALBUS_ionosphere](https://github.com/twillis449/ALBUS_ionosphere): determines the ionosphere total electron content (TEC) over any location on the Earth as a function of location and time, by Tony Willis. It then uses the TEC and a model of the Earth's magnetic field to compute the ionosphere's effect on the Faraday Rotion Measure (RM) observed for an astronomical radio source. The ionosphere's contribution to the RM can then be removed. 

[ARTEMIS-P](https://github.com/maserlib/ARTEMIS-P): Anisotropic Ray Tracer for Electromagnetism in Magnetospheres, Ionospheres and Solar wind, including Polarisation, by Baptiste Cecconi and C. Baskevitch

[dasilva-invariants](https://github.com/ddasilva/dasilva-invariants): Python package with Fortran code to calculate the adiabiatic invariants K and L* from gridded models of Earth’s magnetic field, by Daniel da Silva and Scot Elkington

[International Radiation Belt Environment Modeling (IRBEM) library](https://github.com/PRBEM/IRBEM): routines to compute magnetic coordinates for any location in the Earth's magnetic field, to perform coordinate conversions, to evaluate geophysics/space-physics models, and to propagate orbits in time.

[K2_Fortran_Modules](https://github.com/rootware/K2_Fortran_Modules): modules for space weather modelling by Shah Saad Alam, associated with paper [Simulation of radiation belt wave-particle interactions in an MHD-particle framework](https://www.frontiersin.org/articles/10.3389/fspas.2023.1239160/full), by Anthony A. Chan et al., Front. Astron. Space Sci. (2023)

[radbelt](https://github.com/jacobwilliams/radbelt): AE-8/AP-8 Van Allen belt model, describing the differential or integral, omnidirectional fluxes of electrons (AE-8) and protons (AP-8) in the inner and outer radiation belts, by Jacob Williams

[Saturn-Mag-Model](https://github.com/NASA-Planetary-Science/Saturn-Mag-Model): Saturnian magnetospheric empirical magnetic field model derived from [Cassini magnetometer](https://science.nasa.gov/mission/cassini/spacecraft/cassini-orbiter/magnetometer/) data

[spacepy](https://github.com/spacepy/spacepy): Space Science library for Python, calling Fortran code - contains superposed epoch classes, drift shell tracing, access to magnetic field models, streamline tracing, bootstrap confidence limits, time and coordinate conversions, etc.

[SWMF](https://github.com/SWMFsoftware/SWMF): Space Weather Modeling Framework is a software framework that provides a common operating environment for the various modeling components included. Each of the components models particular aspects of space weather (sun, heliosphere, magnetosphere, etc) and the various commands allow you to control how those models run and interact with each other.


### Data Reduction, Imaging, and Analysis

[aquila astrophotography package](https://github.com/gronki/aquila): small LRGB astrophotography reduction and processing package, by Dominik Gronkiewicz. The package consists of the programs aqstack for stacking and reduction of monochromatic CCD images and aqlrgb for compositing images from many filters into one color picture.

[Automatic Line Fitting Algorithm (ALFA)](https://github.com/rwesson/ALFA): identifies and fits hundreds of lines in emission line spectra in just a few seconds. It does this using a genetic algorithm to optimise the line parameters, by Roger Wesson

[cleanest](https://github.com/nicocardiel/cleanest): semiautomatic removal of cosmic rays in astronomical images, by Nicolás Cardiel and Sergio Pascual

[cufQUMC](https://github.com/sideguchi/cufQUMC): CUDA Fortran version of QU-fitting with replica exchange MCMC method (parallel tempering), with a Python interface, by Shinsuke Ideguchi

[DAOPHOT-MCMC](https://github.com/skterry/daophot_mcmc): modified version of the subroutine NSTAR.F which implements a Markov chain Monte Carlo (MCMC) routine for fitting highly blended stellar positions and fluxes, by Sean Terry. This code is installed and implemented within the overall DAOPHOT-II structure. 

[FEMlimb-Astrophysics](https://github.com/laya2020/FEMlimb-Astrophysics): algorithm described in the paper [Measuring limb darkening of stars in high-magnification microlensing events by the Finite Element Method](https://academic.oup.com/mnras/article-abstract/494/1/584/5809367), by L. Golchin and S. Rahvar, Monthly Notices of the Royal Astronomical Society (2020)

[FluxConserving](https://github.com/neutrinomuon/FluxConserving): Fortran code to compute the flux-density conservation, with a Python interface, by Jean Gomes

[Gadgetviewer](https://github.com/jchelly/gadgetviewer): program for visualisation of [Gadget](https://wwwmpa.mpa-garching.mpg.de/gadget/) N-body simulation snapshots, by John Helly et al. It can read Gadget type 1, type 2 and HDF5 snapshots and provides an interactive display of the particle distribution, optionally with SPH type smoothing and colouring by any quantity that can be read from the snapshot.

[IMage COMbination (IMCOM)](https://github.com/barnabytprowe/imcom): software associated with [Optimal Linear Image Combination](https://iopscience.iop.org/article/10.1088/0004-637X/741/1/46), by Barnaby Rowe, Barnaby, Christopher and Jason Rhodes, The Astrophysical Journal, Volume 741, Issue 1, (2011).

[Just Another Vehicle for Estimating Lags In Nuclei (JAVELIN)](https://github.com/nye17/javelin): version of the SPEAR algorithm written in Python to provide more flexibility in both functionality and visualization. One can use JAVELIN to model quasar variability using different covariance functions (Zu et al. 2013), and measure emission line lags using either spectroscopic light cruves (Zu et al. 2011) or photometric light curves (Zu et al. 2016).

[miriad](https://github.com/csiro/miriad): radio astronomy data reduction package designed for calibration, imaging, and analysis of interferometric observations. from CSIRO

[Multi-channel Image Reconstruction, Image Analysis, and Display (MIRIAD)](https://github.com/astroumd/miriad): radio interferometry data-reduction package, designed for taking raw data through to the image analysis stage, by Bob Sault et al.

[PyJKTEBOP](https://github.com/nmiller95/pyjktebop): Python interface by Nikki Miller for the Fortran code [JKTEBOP](https://www.astro.keele.ac.uk/jkt/codes/jktebop.html) for analyzing light and velocity curves of detached eclipsing binaries and transiting planets, by John Southworth

[splash](https://github.com/danieljprice/splash): visualisation tool for Smoothed Particle Hydrodynamics (SPH) simulations in one, two and three dimensions, developed mainly for astrophysics, by Daniel Price

[starlink](https://github.com/Starlink/starlink): astronomical data processing

[xnirspec](https://github.com/nicocardiel/xnirspec): program to visualise and manipulate FITS images, by Nicolás Cardiel, originally written to reduce
spectroscopic data obtained with near-infrared spectrograph NIRSPEC, installed in one of the Keck Telescopes (Hawaii)


### Other

[DarkLim](https://github.com/spice-herald/DarkLim): statistical tools for calculating dark matter exclusion limits and sensitivity estimates, from SPICE/HeRALD 

[madwave3](https://github.com/octavioroncero/madwave3): wave packet propagation program for reactive collisions and photodissociation of triatomic systems, by Octavio Roncero
