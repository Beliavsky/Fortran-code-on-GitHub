### Also see [fortran-lang package index](https://fortran-lang.org/packages/). Please suggest changes [here](https://github.com/Beliavsky/Fortran-code-on-GitHub/issues).
* [Art and Music](#art-and-music)
* [Automatic Differentiation](#automatic-differentiation)
* [Astronomy and Astrophysics](#astronomy-and-astrophysics)
* [Benchmarks and Benchmarking](#benchmarks-and-benchmarking)
* [Biology and Medicine](#biology-and-medicine)
* [Climate and Weather](#climate-and-weather)
* [Code Tools](#code-tools)
* [Compiler Tests](#compiler-tests)
* [Computational Chemistry](#computational-chemistry)
* [Computational Fluid Dynamics](#computational-fluid-dynamics)
* [Containers and Generic Programming](#containers-and-generic-programming)
* [Cryptography](#cryptography)
* [Databases](#databases)
* [Dates and Times](#dates-and-times)
* [Earth Science](#earth-science)
* [Economics](#economics)
* [Engineering](#engineering)
* [Error Handling](#error-handling)
* [Expression Parsers](#expression-parsers)
* [Fast Fourier Transform](#fast-fourier-transform)
* [File I/O](#file-io)
* [Finite Elements](#finite-elements)
* [Fortran Books and Tutorials](#fortran-books-and-tutorials)
* [Games and Puzzles](#games-and-puzzles)
* [Graphics, Plotting, and User Interfaces](#graphics-plotting-and-user-interfaces)
* [General Purpose](#general-purpose)
* [Interoperability](#interoperability)
* [Interpolation](#interpolation)
* [Linear Algebra](#linear-algebra)
* [Materials Science](#materials-science)
* [Molecular Dynamics](#molecular-dynamics)
* [Mesh Generation](#mesh-generation)
* [Multiple Precision](#multiple-precision)
* [Neural Networks and Machine Learning](#neural-networks-and-machine-learning)
* [Nonlinear Equations](#nonlinear-equations)
* [Numerical Methods](#numerical-methods)
* [Numerical Integration (Quadrature)](#numerical-integration-quadrature)
* [Ordinary Differential Equations](#ordinary-differential-equations)
* [Optimization](#optimization)
* [Parallel Programming](#parallel-programming)
* [Partial Differential Equations](#partial-differential-equations)
* [Particle Physics](#particle-physics)
* [Physics](#physics)
* [Plasma Physics](#plasma-physics)
* [Random Number Generation](#random-number-generation)
* [Reactor Physics](#reactor-physics)
* [Regular Expressions](#regular-expressions)
* [Root Finding](#root-finding)
* [Quantum Chemistry and Electronic Structure](#quantum-chemistry-and-electronic-structure)
* [Sorting](#sorting)
* [Special Functions](#special-functions)
* [Statistics](#statistics)
* [Strings](#strings)
* [Time Series](#time-series)
* [Unclassified](#unclassified)
* [Unit Testing](#unit-testing)
* [Web Programming](#web-programming)
* [XML](#xml)

## Art and Music
[Art1](https://github.com/ef1j/Art1): program written by Richard Williams in 1968. Its purpose was to give non-progammers access to an IBM System/360 Model 40 computer at the University of New Mexico in order to explore artistic and aesthetic uses of the machine.

[formidi](https://github.com/vmagnin/formidi): small Fortran MIDI sequencer for composing music and exploring algorithmic music, by Vincent Magnin

[forsynth](https://github.com/vmagnin/forsynth): small Fortran synthesizer to explore sound synthesis, sound effects, electronic music, algorithmic music, etc, by Vincent Magnin

[fynth](https://github.com/JeffIrwin/fynth): synthesizer and audio processor, by Jeff Irwin

[MUSICV](https://github.com/vlazzarini/MUSICV): Max Mathew's MUSIC V synthesis program, prepared by Bill Schottstaed for gfortran, with additions and fixes by Victor Lazzarini.

[MZ2SYNTH](https://github.com/frankenbeans/MZ2SYNTH): wavetable synthesizer by E. Lamprecht inspired by the ANS synthesizer built by Yevgeny Murzin

[Ruhe](https://github.com/mjwhite4/Ruhe): chess engine by mjwhite4. It connects legal move generation, a minimal alpha-beta negamax search, iterative deepening, static evaluation, and UCI interaction.

[TapTempo Fortran](https://github.com/vmagnin/TapTempo-Fortran): command line taptempo written in modern Fortran, by Vincent Magnin. Listen to a song and hit enter key with style and you'll get the corresponding number of beats per minute (BPM). 

[Tonbandfetzen](https://github.com/janberges/Tonbandfetzen): collection of command-line tools to compose music based on audio fragments generated from plain text input, by Jan Berges

[uzura3](https://github.com/cure-honey/uzura3): mpeg audio layer 3 encoder written in Fortran 90/95 (mp3 encoder), by cure-honey. There is also [uzura1_fpm](https://github.com/cure-honey/uzura1_fpm) that works with the Fortran Package Manager.

[XenakisFreeStochasticMusicFortran](https://github.com/ThemosTsikas/XenakisFreeStochasticMusicFortran): working versions of a Xenakis FORTRAN program (Xenakis 1971 Formalized Music p 149)

## Astronomy and Astrophysics
[1-D-Supernova-shock-radius-evolution](https://github.com/lollocava00/1-D-Supernova-shock-radius-evolution): 1-D version of the [ZEUS 2-D CODE](https://www.astro.princeton.edu/~jstone/zeus.html) which solves hydrodynamic equations is applied to a SuperNova Remnant (SNR), by Lorenzo Cavazzini

[Adaptive Spherical Overdensity Halo Finder (ASOHF)](https://github.com/dvallesp/ASOHF): primarily designed to identify bound dark matter structures (dark matter haloes), as well as their stellar counterparts (galaxies) in the outputs of cosmological simulations. Associated paper: [The halo-finding problem revisited: a deep revision of the ASOHF code](https://www.aanda.org/articles/aa/full_html/2022/08/aa43712-22/aa43712-22.html), by David Vallés-Pérez, Susana Planelles, and Vicent Quilis, Astronomy&Astrophysics, 664 (2022).

[AI-based Reconstruction of the Geospace Unified System (ARGUS)](https://github.com/grantkstephens/ARGUS): an associated paper is [Global Empirical Picture of Magnetospheric Substorms Inferred From Multimission Magnetometer Data](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2018JA025843), by G. K. Stephens et al., <i>JGR Space Physics</i> (2019)

[ALBUS_ionosphere](https://github.com/twillis449/ALBUS_ionosphere): determines the ionosphere total electron content (TEC) over any location on the Earth as a function of location and time, by Tony Willis. It then uses the TEC and a model of the Earth's magnetic field to compute the ionosphere's effect on the Faraday Rotion Measure (RM) observed for an astronomical radio source. The ionosphere's contribution to the RM can then be removed. 

[Algorithm for Void Identification in coSMology (AVISM)](https://github.com/oscarmonllor99/AVISM): void finder algorithm combining both geometrical and dynamical information in order to identify voids within a specific input region in which a given set of particles (or a grid) have matter (density) and velocities well defined, by Óscar Monllor-Berbegal et al.

[aquila astrophotography package](https://github.com/gronki/aquila): small LRGB astrophotography reduction and processing package, by Dominik Gronkiewicz. The package consists of the programs aqstack for stacking and reduction of monochromatic CCD images and aqlrgb for compositing images from many filters into one color picture.

[ARTEMIS-P](https://github.com/maserlib/ARTEMIS-P): Anisotropic Ray Tracer for Electromagnetism in Magnetospheres, Ionospheres and Solar wind, including Polarisation, by Baptiste Cecconi and C. Baskevitch

[astro-api](https://github.com/FrankThomasTveter/astro-api): makes the astronomical calculations for yr.no, by Frank Thomas Tveter et al. The astro-api software uses the JPL ephemeride tables and the SOFA astronomical library, along with algorithms for quick and precise searches, to provide astronomical data on demand, such as sun/moon rise/set, twilight, polar day/night, moon phase, eclipse, solstice times.

[astro-fortran](https://github.com/jacobwilliams/astro-fortran): modern Fortran implementations of standard models used in fundamental astronomy, by Jacob Williams. It is a refactoring of [IAU SOFA](https://github.com/jacobwilliams/IAU_SOFA).

[Astrodynamics-Toolkit](https://github.com/LoayGouda/Astrodynamics-Toolkit): includes useful tools, functions, and methods to solve prominent orbital dynamics problems, by Loay Gouda. Also [initial-orbit-determination](https://github.com/LoayGouda/initial-orbit-determination) implementing the Double-R method for preliminary (initial) orbit determination using three sets of right-ascension and declination angles.

[astroTools](https://github.com/AstroFloyd/astroTools): command-line tools for astronomy and astrophysics, by AstroFloyd

[ATES-Code](https://github.com/AndreaCaldiroli/ATES-Code): ATES hydrodynamics code, by AndreaCaldiroli, computes the temperature, density, velocity and ionization fraction profiles of highly irradiated planetary atmospheres, along with the current, steady-state mass loss rate.

[Automatic Line Fitting Algorithm (ALFA)](https://github.com/rwesson/ALFA): identifies and fits hundreds of lines in emission line spectra in just a few seconds. It does this using a genetic algorithm to optimise the line parameters, by Roger Wesson

[BEAM_beta](https://github.com/NASA-Planetary-Science/BEAM_beta): Monte Carlo radiative transfer Code for studies of Saturn's rings, by Daniel Olson

[BI-spectra and Non-Gaussianity Operator (BINGO)](https://github.com/dkhaz/bingo): numerically evaluates the scalar bi-spectrum and the non-Gaussianity parameter fNL in single field inflationary models involving the canonical scalar field, by dkhaz. The code is based on the Maldacena formalism to evaluate the bi-spectrum. 

[Cactus Code Thorn ICPertFLRW_GRH](https://github.com/robynlm/ICPertFLRW_GRH): a related paper is [Structure formation and quasispherical collapse from initial curvature perturbations with numerical relativity simulations](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.107.123536), by Robyn L. Munoz and Marco Bruni, <i>Physical Review D</i> (2023)

[CAMB](https://github.com/cmbant/CAMB): code for Anisotropies in the Microwave Background, by cmbant

[cleanest](https://github.com/nicocardiel/cleanest): semiautomatic removal of cosmic rays in astronomical images, by Nicolás Cardiel and Sergio Pascual

[code-ans-qnm-share](https://github.com/SYLau/code-ans-qnm-share): computes quasi-normal modes of anisotropic neutron stars, by Vincent Lau Shu Yan

[Collinear-Lagrange-Points](https://github.com/tstenborg/Collinear-Lagrange-Points): command line application demonstrating Newton-Raphson convergence on collinear solutions to the circular restricted three-body problem, by Travis Stenborg. Optional displacement of the collinear Lagrange points due to radiation pressure, relevant to small bodies such as asteroidal dust particles, is incorporated.

[Commander](https://github.com/Cosmoglobe/Commander): optimal Monte-carlo Markov chAiN Driven EstimatoR which implements fast and efficient end-to-end CMB posterior exploration through Gibbs sampling, from Cosmoglobe

[Compact Object Synthesis and Monte Carlo Investigation Code (COSMIC)](https://github.com/COSMIC-PopSynth/COSMIC): rapid binary population synthesis suite with a special purpose of generating realistic compact binary populations. COSMIC can also be used to evolve binaries with BSE in a python environment.

[Complete History of Interaction-Powered Supernovae (CHIPS)](https://github.com/DTsuna/CHIPS): simulates the circumstellar matter and light curves of interaction-powered transients, by DTsuna et al. Coupling the MESA stellar evolution code and codes implemented by the authors, the user can obtain the circumstellar matter profile and light curves of the interaction-powered supernovae.

[ConFlow: Convective Flow Generator](https://github.com/predsci/ConFlow): computes a sequence of velocity maps for supergranule flows on the surface of the Sun, by R. M. Caplan and Raphael Attie. Such photospheric velocity fields are essential for developing and testing realistic flux transport models and the analysis techniques for observational data.

[Cosmology Object Oriented Package (COOP)](https://github.com/zqhuang/COOP): Reference: [Observational effects of a running Planck mass](https://arxiv.org/abs/1511.02808), by Zhiqi Huang 

[CosmoSIS](https://cosmosis.readthedocs.io/en/latest/): cosmological parameter estimation code, by joezuntz et al. It is a framework for structuring cosmological parameter estimation with a focus on flexibility, re-usability, debugging, verifiability, and code sharing in the form of calculation modules.

[CUMC3D-Ver1.28](https://github.com/leon-astrophy/CUMC3D-Ver1.28): parallel code for high-energy astrophysical simulations, by Ho Sang (Leon) Chan et al. It includes basic MHD solvers and models for simulating accretion discs around supermassive black holes.

[cufQUMC](https://github.com/sideguchi/cufQUMC): CUDA Fortran version of QU-fitting with replica exchange MCMC method (parallel tempering), with a Python interface, by Shinsuke Ideguchi

[DAOPHOT-MCMC](https://github.com/skterry/daophot_mcmc): modified version of the subroutine NSTAR.F which implements a Markov chain Monte Carlo (MCMC) routine for fitting highly blended stellar positions and fluxes, by Sean Terry. This code is installed and implemented within the overall DAOPHOT-II structure. 

[DarkLim](https://github.com/spice-herald/DarkLim): statistical tools for calculating dark matter exclusion limits and sensitivity estimates, from SPICE/HeRALD 

[dasilva-invariants](https://github.com/ddasilva/dasilva-invariants): Python package with Fortran code to calculate the adiabiatic invariants K and L* from gridded models of Earth’s magnetic field, by Daniel da Silva and Scot Elkington

[D-NEAs](https://github.com/Fenu24/D-NEAs): Asteroid Thermal Inertia Analyzer (ASTERIA) software. An associated paper is [The low surface thermal inertia of the rapidly rotating near-Earth asteroid](https://www.aanda.org/articles/aa/abs/2023/07/aa46160-23), by M. Fenucci et al., Astronomy and Astrophysics (2023)

[dStar](https://github.com/nworbde/dStar): computing neutron star structure and evolution, by Edward Brown et al.

[DUMSES-hybrid](https://github.com/marcjoos-cea/dumses-hybrid): 3D MPI/OpenMP & MPI/OpenACC Eulerian second-order Godunov (magneto)hydrodynamic simulation code in cartesian, spherical and cylindrical coordinates, by Marc Joos

[DYnamics, Age and Metallicity Indicators Tracing Evolution (DYNAMITE)](https://github.com/dynamics-of-stellar-systems/dynamite): Schwarzschild- and stellar-population modelling of stellar systems

[ECLIPSE](https://github.com/CosmoTool/ECLIPSE): code for [paper](https://iopscience.iop.org/article/10.1088/1475-7516/2021/07/034) "ECLIPSE: a fast Quadratic Maximum Likelihood estimator for CMB intensity and polarization power spectra" (2021), by J.D. Bilbao-Ahedo et al.

[ellc](https://github.com/pmaxted/ellc): code associated with paper [ellc: A fast, flexible light curve model for detached eclipsing binary stars and transiting exoplanets](https://www.aanda.org/articles/aa/abs/2016/07/aa28579-16/aa28579-16.html), by Pierre Maxted, <i>Astronomy & Astrophysics</i> (2016)

[EQUIB](https://github.com/equib/EQUIB): solves the statistical equilibrium equation for each ion and yields atomic level populations and line emissivities for given physical conditions, namely electron temperature and electron density, appropriate to the zones in an ionized nebula where the ions are expected to exist, by I. D. Howarth et al.

[etfFinal](https://github.com/mgeshelley/etfFinal): Neutron star inner crust code, by mgeshelley

[evelchemevol](https://github.com/lukeshingles/evelchemevol): one-zone closed-box chemical evolution code written in Fortran with OpenMP, by lukeshingles

[exotrending](https://github.com/oscaribv/exotrending): fast and easy-to-use light curve detrending software for exoplanets, from oscaribv

[FastQSL](https://github.com/el2718/FastQSL): code associated with Zhang, P., Chen, J., Liu, R. and Wang, C., [FastQSL: A Fast Computation Method for Quasi-separatrix Layers](https://iopscience.iop.org/article/10.3847/1538-4357/ac8d61). The Astrophysical Journal, 2022, 937, 26

[fastSHT](https://github.com/liuhao-cn/fastSHT): code associated with the paper [Accelerating spherical harmonic transforms for a large number of sky maps](https://arxiv.org/abs/2208.10154), by Chi Tian, Siyu Li, and Hao Liu

[F-CUDA_corr](https://github.com/SangkaAnut/F-CUDA_corr): replacement for TreeCorr v5.1.4 delivering numerical parity (zero boundary-tie mismatches) across all 2-point and 3-point weak-lensing and clustering correlation functions, on both CPU and NVIDIA GPUs, by SangkaAnut

[FEMlimb-Astrophysics](https://github.com/laya2020/FEMlimb-Astrophysics): algorithm described in the paper [Measuring limb darkening of stars in high-magnification microlensing events by the Finite Element Method](https://academic.oup.com/mnras/article-abstract/494/1/584/5809367), by L. Golchin and S. Rahvar, Monthly Notices of the Royal Astronomical Society (2020)

[FLRWSolver_public](https://github.com/hayleyjm/FLRWSolver_public): provides cosmological initial conditions for the Einstein Telescope. A related preprint is [Inhomogeneous Cosmology with Numerical Relativity](https://arxiv.org/abs/1611.05447) by Hayley J. Macpherson et al., (2017).

[FluxConserving](https://github.com/neutrinomuon/FluxConserving): Fortran code to compute the flux-density conservation, with a Python interface, by Jean Gomes

[forApollo](https://github.com/forKernels/forApollo): Apollo-era Guidance, Navigation, and Control (GNC) algorithms reimplemented in modern Fortran+Zig, by David Clabaugh with Claude. Orbital mechanics, Kalman filtering, trajectory optimization, powered descent guidance.

[Fortran-Astro](https://github.com/cengizyildirim-aerospace/Fortran-Astro): module for calculating [orbital elements](https://en.wikipedia.org/wiki/Orbital_elements), by Cengiz Yıldırım

[fortran-astrodynamics](https://github.com/Yuricst/fortran-astrodynamics): astrodynamics routines by Yuricst

[Fortran-Astrodynamics-Toolkit](https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit): aims to be a comprehensive library, written in modern Fortran (Fortran 2003/2008), of all the standard orbital mechanics algorithms, by Jacob Williams

[fortranMR](https://github.com/jaiken17/fortranMR): library for reading output files generated by [MESA](https://github.com/MESAHub/mesa) (Modules for Experiments in Stellar Astrophysics), by Joshua Aiken. It extends [fortranDF](https://github.com/jaiken17/fortranDF) to read in files as a data frame.

[Gadgetviewer](https://github.com/jchelly/gadgetviewer): program for visualisation of [Gadget](https://wwwmpa.mpa-garching.mpg.de/gadget/) N-body simulation snapshots, by John Helly et al. It can read Gadget type 1, type 2 and HDF5 snapshots and provides an interactive display of the particle distribution, optionally with SPH type smoothing and colouring by any quantity that can be read from the snapshot.

[GaiaHub](https://github.com/AndresdPM/GaiaHub): Python/Fortran tool that computes proper motions combining data from Gaia and the Hubble Space Telescope, associated with paper [GaiaHub: A Method for Combining Data from the Gaia and Hubble Space Telescopes to Derive Improved Proper Motions for Faint Stars](https://ui.adsabs.harvard.edu/abs/2022ApJ...933...76D/abstract), by del Pino, Andrés et al., The Astrophysical Journal, Volume 933, Issue 1, id.76, 18 pp. (2022)

[galacticus](https://github.com/galacticusorg/galacticus): semi-analytic model of galaxy formation - a powerful toolkit for modeling the physics of how galaxies form

[GALAXEV-fortran](https://github.com/gbruzual/GALAXEV-fortran): Galaxy Spectral Evolution Library, by G. Bruzual and S. Charlot

[GAS gianT modeL for Interiors (GASTLI)](https://github.com/lorenaacuna/GASTLI): coupled interior-atmosphere model to unveil gas giant composition, by Lorena Acuña. It allows the computation of mass-radius curves, thermal evolution curves, and interior composition retrievals to fit a interior structure model to mass, radius, age, and if available, atmospheric metallicity data.

[GRAph Made Statistics for Cosmological Information (Gramsci)](https://github.com/csabiu/Gramsci): higher-order correlation function code driven by a custom graph database and a powerful kd-tree implementation, running in serial, OpenMP, MPI and hybrid parallel schemes, by Cristiano Sabiu et al.

[GR1D](https://github.com/evanoconnor/GR1D): general relativistic, spherically symmetry, neutrino transport code for stellar collapse. Associated paper: [An Open-Source Neutrino Radiation Hydrodynamics Code for Core-Collapse Supernovae](https://iopscience.iop.org/article/10.1088/0067-0049/219/2/24), by Evan O'Connor, Astrophysical Journal Supplement Series, Volume 219, Number 2 (2015)

[GYRE Stellar Oscillation Code](https://github.com/rhdtownsend/gyre): Given an input stellar model, GYRE calculates the eigenfrequencies and eigenfunctions for the normal oscillation modes of the model, by rhdtownsend et al. These data can be put to a variety of uses; the most common is to compare them against observed oscillation frequencies of a star, allowing constraints on the star's fundamental parameters (mass, radius, etc.) to be established — the discipline of asteroseismology.

[halo](https://github.com/jacobwilliams/halo): orbit solver that can be used to generate long-duration Earth-Moon halo orbits in the ephemeris model. Reference: J. Williams et al., [Targeting Cislunar Near Rectilinear Halo Orbits for Human Space Exploration](https://www.researchgate.net/publication/322526659_Targeting_Cislunar_Near_Rectilinear_Halo_Orbits_for_Human_Space_Exploration), 27th AAS/AIAA Space Flight Mechanics Meeting, 2017

[hazel2](https://github.com/aasensio/hazel2): synthesis and inversion of Stokes profiles caused by the joint action of atomic level polarization and the Hanle and Zeeman effects, by aasensio

[High-performance Flux Transport (HipFT)](https://github.com/predsci/HipFT): computational core of the upcoming Open-source Flux Transport (OFT) software suite, from Predictive Science. OFT is a complete system for generating full-Sun magnetograms through acquiring & processing observational data, generating realistic convective flows, and running the flux transport model.

[HMcode](https://github.com/alexander-mead/HMcode): augmented halo model for accurate non-linear matter power spectrum calculations, by Alexander Mead and Tilman Troester.

[HORMONE](https://github.com/ryosuke-hirai/HORMONE): 3D grid-based Godunov-type magnetohydrodynamics code that uses the HLLD approximate Riemann solver, by Ryosuke Hirai et al. The main feature is the "hyperbolic self-gravity" solver, which enhances the computational cost for Newtonian self-gravity simulations by a significant margin.

[IMage COMbination (IMCOM)](https://github.com/barnabytprowe/imcom): software associated with [Optimal Linear Image Combination](https://iopscience.iop.org/article/10.1088/0004-637X/741/1/46), by Barnaby Rowe, Barnaby, Christopher and Jason Rhodes, The Astrophysical Journal, Volume 741, Issue 1, (2011).

[img2nc](https://github.com/ShinobuAmasaki/img2nc): converts planetary Digital Elevation Model (DEM) data into NetCDF, allowing one to draw a topographic map of the Moon, by ShinobuAmasaki. 

[International Radiation Belt Environment Modeling (IRBEM) library](https://github.com/PRBEM/IRBEM): routines to compute magnetic coordinates for any location in the Earth's magnetic field, to perform coordinate conversions, to evaluate geophysics/space-physics models, and to propagate orbits in time.

[IONeq](https://github.com/efraingatuzz/IONeq): X-ray high-resolution photoabsorption model which compute the absorption coefficient assuming ionization equilibrium, associated with the paper [Probing the structure of the gas in the Milky Way through X-ray high-resolution spectroscopy](https://academic.oup.com/mnras/article/474/1/696/4569206), by Efraín Gatuzz and Eugene Churazov, Monthly Notices of the Royal Astronomical Society (2018)

[iso](https://github.com/aarondotter/iso): transforms MESA history files into a uniform basis for interpolation and then constructs new stellar evolution tracks and isochrones from that basis. An associated paper is [MESA Isochrones and Stellar Tracks (MIST) 0: Methods for the Construction of Stellar Isochrones](https://iopscience.iop.org/article/10.3847/0067-0049/222/1/8), by Aaron Dotter, The Astrophysical Journal Supplement Series (2016).

[JSPAM](https://github.com/jfwallin/JSPAM): software for simulating interacting galaxies using a restricted three-body approximation, in Fortran, Java, JavaScript, and Python, by aholinch and John Wallin

[Just Another Vehicle for Estimating Lags In Nuclei (JAVELIN)](https://github.com/nye17/javelin): version of the SPEAR algorithm written in Python to provide more flexibility in both functionality and visualization. One can use JAVELIN to model quasar variability using different covariance functions (Zu et al. 2013), and measure emission line lags using either spectroscopic light cruves (Zu et al. 2011) or photometric light curves (Zu et al. 2016).

[K2_Fortran_Modules](https://github.com/rootware/K2_Fortran_Modules): modules for space weather modelling by Shah Saad Alam, associated with paper [Simulation of radiation belt wave-particle interactions in an MHD-particle framework](https://www.frontiersin.org/articles/10.3389/fspas.2023.1239160/full), by Anthony A. Chan et al., Front. Astron. Space Sci. (2023)

[kcarta_gen](https://github.com/sergio66/kcarta_gen): fast, accurate, easy-to-use pseudo-monochromatic radiative transfer code, by sergio66

[kemimo](https://github.com/ssjensen92/kemimo): three-phase gas-grain astrochemical model, associated with the paper [Modeling chemistry during star formation: water deuteration in dynamic star-forming regions](https://www.aanda.org/articles/aa/full_html/2021/05/aa40196-20/aa40196-20.html), by S. S. Jensen et al., <i>Astronomy & Astrophysics</i> (2021)

[KiloNova Explosion Code (kNEC)](https://github.com/StevenWu1999/KNEC): simulates hydrodynamical evolution of BNS merger ejecta and the corresponding kilonova emission, by Zhenyu Wu. It is based on the SNEC code by Morozova et al., which is a Lagrangian radiation-hydrodynamics code for core-collapse supernova explosion.

[LAPS](https://github.com/chenshihelio/LAPS): UCLA-Pseudo-Spectral is a 3D MPI-parallelized Fourier-transform-based pseudo-spectral Hall-MHD code, with corotating-expanding-box-model implemented, by Chen Shi

[legolas](https://github.com/n-claes/legolas): modern tool for MHD spectroscopy, by n-claes

[Quadratic Interpolated State Transition (libqist)](https://github.com/DavidACunningham/libqist): library for fast propagation of second-order relative motion around arbitrary SPICE kernels, by David Cunningham and Ryan P. Russell. Since current and future space mission planning can require relative motion in regimes that are highly non-Keplerian and potentially non-linear, QIST is an attempt to build a generalized relative motion framework for a broad class of gravitational dynamics.

[libTheSky](https://github.com/MarcvdSluys/libTheSky): computes the positions and other properties of celestial bodies (Moon, planets, comets, asteroids, stars), events (e.g. lunar phases) and coordinate transformations, by Marc van der Sluys and AstroFloyd. It forms the core of the software that is used to create the Dutch popular-astronomy website http://hemel.waarnemen.com.

[madwave3](https://github.com/octavioroncero/madwave3): wave packet propagation program for reactive collisions and photodissociation of triatomic systems, by Octavio Roncero

[MAESTRO](https://github.com/AMReX-Astro/MAESTRO): solves the equations of low Mach number hydrodynamics for stratified atmospheres/stars with a general equation of state, from AMReX-Astro

[magnetizer](https://github.com/luizfelippesr/magnetizer): post-processes the output of a semi-analytic model of galaxy formation and produces a catalogue of galaxies with detailed radial dependent ISM properties, including magnetic fields, by luizfelippesr

[magmaps](https://github.com/glendama/magmaps): Generates magnification maps for extragalactic microlensing studies using the [Poisson and Inverse Polygon method](https://www.aanda.org/articles/aa/full_html/2021/09/aa40527-21/aa40527-21.html), by glendama. The code incorporates the presence of smoothly distributed matter, as well as two types of randomly distributed microlenses (stars and primordial black holes).

[Mars Subsurface Ice Model (MSIM)](https://github.com/nschorgh/MSIM): thermal and ice evolution models for Mars, by Norbert Schörghofer

[Mock AMR Sunyaev-Zeldovich Calculator (MASC)](https://github.com/oscarmonllor99/MASC): package associated with the paper [Imprints of the internal dynamics of galaxy clusters on the Sunyaev–Zeldovich effect](https://www.aanda.org/articles/aa/full_html/2024/06/aa48967-23/aa48967-23.html), by Óscar Monllor-Berbegal et al., <i>Astronomy & Astrophysics</i> (2024)

[MCGSuite](https://github.com/CIRADA-Tools/MCGSuite): set of codes designed to generate mock observations of tilted ring models, by Nate Deg and K. Spekkens. These mock observations mimic observations of axisymmetric HI gas disks. 

[MCMax3D](https://github.com/michielmin/MCMax3D): Monte Carlo radiative transfer and disk modelling tool, described [here](https://www.exoclouds.com/Software/). It sets up a disk structure using physical processes or a parameterised structure.

[mercury](https://github.com/smirik/mercury): N-Body integrator based on Bulirsh-Stoer, Everhart and other methods, originally by John E. Chambers, that can integrate any star system, such as the Solar System

[mercury](https://github.com/Fenu24/mercury): modified version of the N-body code mercury, by John E. Chambers, associated with the paper [Mercury and OrbFit packages for numerical integration of planetary systems: implementation of the Yarkovsky and YORP effects](https://doiserbia.nb.rs/Article.aspx?id=1450-698X2204051F), by 
M. Fenucci and B. Novaković, <i>Serbian Astronomical Journal</i> (2022)

[MESA_custom_colours](https://github.com/nialljmiller/MESA_custom_colours): extension for the Modules for Experiments in Stellar Astrophysics (MESA) toolkit, designed to enable synthetic photometry calculations and provide additional stellar evolution diagnostics, by Niall J. Miller and M. Joyce

[MESSY](https://github.com/pau-amaro-seoane/MESSY): Hénon-style Monte-Carlo code to simulate spherical stellar clusters and galactic nuclei; i.e. Monte Carlo simulations for stellar dynamics, associated with the paper [Stellar Remnants in Galactic Nuclei: Mass Segregation](https://iopscience.iop.org/article/10.1086/506193), by Marc Freitag et al., Astrophysical Journal (2006)

[METhod of Interpolation for Single Star Evolution (METISSE)](https://github.com/TeamMETISSE/METISSE): code package designed for rapidly computing the evolution of a large number of stars by interpolating within a set of pre-computed evolutionary tracks. An associated paper is [Modelling stellar evolution in mass-transferring binaries and gravitational-wave progenitors with metisse](https://academic.oup.com/mnras/article/525/1/933/7235087), by Poojan Agrawal et al., <i>Monthly Notices of the Royal Astronomical Society</i> (2023).

[MGITM](https://github.com/dpawlows/MGITM): 3-D GCM of Mars atmosphere from the surface to 300 km aimed at solving for the dynamics of the upper atmosphere, by dpawlows

[MHD](https://github.com/JaimanP1/MHD): outputs both binary and vdc data to generate Magnetic Flux ropes in quadrupolar photosphere topologies for Coronal Mass Ejections, by Jaiman Parekh and Satoshi Inoue

[Microphysics](https://github.com/starkiller-astro/Microphysics): collection of astrophysical microphysics routines for stellar explosions, by Michael Zingale et al.

[Mini-chem](https://github.com/ELeeAstro/mini_chem): kinetic chemistry network solver primarily for gas giant atmospheric modelling, pared down from the large chemical networks, associated with paper [A mini-chemical scheme with net reactions for 3D general circulation models II. 3D thermochemical modelling of WASP-39b and HD 189733b](https://www.aanda.org/articles/aa/abs/2023/04/aa45473-22/aa45473-22.html), by Elspeth K. H. Lee, Shang-Min Tsai, Mark Hammond, and Xianyu Tan, Volume 672 (2023)  Astronomy&Astrophysics, 672 (2023) A110

[Modules for Experiments in Stellar Astrophysics (MESA)](https://github.com/MESAHub/mesa): allow users to run experiments in stellar evolution. Stellar evolution calculations (i.e., stellar evolution tracks and detailed information about the evolution of internal and global properties) are a basic tool that enable a broad range of research in astrophysics. 

[Molecular atmospheric Absorption with Rapid and Flexible Analysis (MARFA)](https://github.com/Razumovskyy/MARFA): tool designed to calculate volume absorption coefficients or monochromatic absorption cross-sections using initial spectroscopic data from spectral databases and atmospheric data from an external file, by Mikhail Razumovskiy

[moonframe](https://github.com/jacobwilliams/moonframe): library to interpolate the MOON_PA reference frame, a high-accuracy Moon body-fixed frame, without using SPICE, by Jacob Williams

[MoonSun](https://github.com/AminKH/MoonSun): routines for computing Sun and Moon position in observer's sky, by Amin KHiabani. Also [Legendre-Polynomials](https://github.com/AminKH/Legendre-Polynomials) for Legendre fuctions and polynomials in physical geodesy and [SunDials](https://github.com/AminKH/SunDials), a program to create a table of coordinates (x,y) of shadow tip of gnomon, on sundial surface.

[msg](https://github.com/rhdtownsend/msg): Multidimensional Spectral Grids -- project for evaluating radiant properties of stellar atmospheres by rhdtownsend

[Multi-channel Image Reconstruction, Image Analysis, and Display (MIRIAD)](https://github.com/astroumd/miriad): radio interferometry data-reduction package, designed for taking raw data through to the image analysis stage, by Bob Sault et al.

[miriad](https://github.com/csiro/miriad): radio astronomy data reduction package designed for calibration, imaging, and analysis of interferometric observations. from CSIRO

[myRadex](https://github.com/fjdu/myRadex): similar to [radex](https://github.com/uclchem/SpectralRadex), with a different way to solve the statistical equilibrium problem, by Fujun Du

[NASA Ames Mars Global Climate Model (AmesGCM)](https://github.com/nasa/AmesGCM): simulates the atmosphere and climate of the planet Mars using an external finite volume dynamical core to predict the global atmospheric state given various planetary parameters and physical parameters.

[NASA Ames Legacy Mars Global Climate Model](https://github.com/nasa/legacy-mars-global-climate-model): uses a modified version of the ARIES/GEOS dynamical core coupled with a set of Mars physics packages to simulate the martian climate. 

[Naval Observatory Vector Astrometry Software (NOVAS)](https://github.com/jacobwilliams/NOVAS): integrated package of routines for computing various commonly needed quantities in positional astronomy, refactored by Jacob Williams. The package can provide, in one or two subroutine or function calls, the instantaneous coordinates of any star or planet in a variety of coordinate systems.

[Nbody6++GPU - Beijing version](https://github.com/nbody6ppgpu/Nbody6PPGPU-beijing): N-body star cluster simulation code, by Rainer Spurzem and team. It is an offspring of Sverre Aarseth's direct N-body [codes](http://www.sverre.com/).

[NEAT](https://github.com/rwesson/NEAT): calculates chemical abundances in photoionised nebulae, by Roger Wesson et al. It can propagate uncertainties and compensate for measurement biases affecting weak lines.

[NormalModes](https://github.com/js1019/NormalModes): applies a combination of several highly parallel algorithms to compute the planetary interior normal modes, by js1019

[NPI Ephemeris Propagation Tool with Uncertainty Extrapolation (NEPTUNE)](https://github.com/Space-Systems/neptune): state-of-the-art numerical orbit propagator, from Space-Systems. It allows the extrapolation of a state vector and the associated uncertainty forward and backward in time.

[NuLib](https://github.com/evanoconnor/NuLib): provides a basic standard set of neutrino matter interaction routines that can be readily incorporated in radiation-hydrodynamics codes for physics benchmarking, by Evan O'Connor et al.

[OrbFit](https://github.com/Fenu24/OrbFit): this version of the OrbFit package, by Marco Fenucci, contains a modified version of the orbit9 integrator. The integrator has been modified to integrate the spin axis dynamics of small asteroids, due to the Yarkovsky–O'Keefe–Radzievskii–Paddack (YORP) effect.

[oorb](https://github.com/oorb/oorb): contains the statistical orbital ranging method (hereafter referred to as Ranging). Ranging is used to solve the orbital inverse problem of computing non-Gaussian orbital-element probability density functions based on input astrometry.

[Optab](https://github.com/nombac/optab): computes opacity based on user-provided chemical equilibrium abundances, and outputs mean opacities as well as monochromatic opacities, by Shigenobu Hirose. Consequently, one can have opacity tables consistent with one's equation of state.

[optool](https://github.com/cdominik/optool): computes complex dust particle opacities from the command line, by Carsten Dominik and Ryo Tazaki. It is derived from Michiel Min’s DHS [OpacityTool](https://dianaproject.wp.st-andrews.ac.uk/data-results-downloads/fortran-package/) and also implements Ryo Tazaki’s MMF theory for highly porous aggregates.

[Pade-disk-code](https://github.com/NASA-Planetary-Science/Pade-disk-code): simulates hydrodynamic turbulence in protoplanetary disks using a Pade/compact scheme, by Karim Shariff

[PATMO](https://github.com/SophiaAtmo/PATMO): flexible code aimed at modelling 1D planetary atmospheres including (photo)chemistry, molecular/eddy diffusion, and multi-frequency radiative transfer, by Tommaso Grassi. It is partially based on [KROME](https://www.kromepackage.org/), as it produces optimized problem-dependent Fortran code by using a Python pre-processor.

[PEPPER](https://github.com/jacobwilliams/pepper): Planetary Ephemerides, Positions, Pointing, Events & Rotations, by Jacob Williams. It can be thought of as a modern, thread-safe reimagining and replacement for [SPICELIB](https://naif.jpl.nasa.gov/naif/toolkit.html), the Fortran 77 SPICE library that has been developed by NASA's NAIF for decades.

[phantom](https://github.com/danieljprice/phantom): 3D Smoothed Particle Hydrodynamics and Magnetohydrodynamics code for astrophysics, by Daniel Price and others

[PhotochemPy](https://github.com/Nicholaswogan/PhotochemPy): photochemical model of rocky planet's atmospheres, by Nicholaswogan. Given inputs, like the stellar UV flux, the atmospheric temperature structure, etc., this code will find the steady-state chemical composition of an atmosphere, or evolve atmospheres through time. [Photochem](https://github.com/Nicholaswogan/photochem) is a rewrite in modern Fortran.

[PIERNIK](https://github.com/piernik-dev/piernik): grid-based MHD code using conservative numerical schemes: relaxing TVD scheme (Pen et al., 2003; Trac & Pen, 2003) and the recently implemented HLLD approximate Riemann MHD solver (Miyoshi & Kusano, 2005) combined with the Dedner et al. (2002) divergence cleaning algorithm. 

[Planetary Atmosphere Chemistry and Temperature (PACT)](https://github.com/marcelinoagundez/pact): computes self-consistently the 1D vertical distribution of temperature (through radiative-convective equilibrium) and disequilibrium chemical composition (including thermochemical kinetics, photochemistry, and vertical mixing) in a planetary atmosphere. An associated paper is [The mutual influence of disequilibrium composition and temperature in exoplanet atmospheres](https://arxiv.org/abs/2506.11658), by Marcelino Agundez, <i>Astronomy & Astrophysics</i> (2025). Also [Atmospheric Chemical Equilibrium (ACE)](https://github.com/marcelinoagundez/ace), a code that computes the chemical equilibrium composition for a given elemental composition and pressure-temperature profile.

[Planetary Code Collection](https://github.com/nschorgh/Planetary-Code-Collection): Thermal and Ice Evolution Models for Planetary Surfaces, by Norbert Schorghofer

[POT3D: High Performance Potential Field Solver](https://github.com/predsci/POT3D): computes potential field solutions to approximate the solar coronal magnetic field using observed photospheric magnetic fields as a boundary condition. A version of POT3D that includes GPU-acceleration with both MPI+OpenACC and MPI+OpenMP was released as part of the Standard Performance Evaluation Corporation's (SPEC) beta version of the SPEChpc(TM) 2021 benchmark suites.

[Pulse_Profile_Simulation](https://github.com/edavurgun/Pulse_Profile_Simulation): code for a relativistic pulse profile simulation from a rotating neutron star with one or two hot spots on its surface, by Eda Vurgun, based on the paper [Hot spots on neutron stars - The near-field gravitational lens](https://ui.adsabs.harvard.edu/abs/1983ApJ...274..846P/abstract), by K. R. Pechenick et al., <i>Astrophysical Journal</i> (1983). Also [SPMHD](https://github.com/edavurgun/SPMHD) for numerical simulations with smoothed particle magnetohydrodynamics.

[pycalc11](https://github.com/aelanman/pycalc11): Python interface by Adam Lanman for running the CALC delay modeling tool, written in Fortran, by providing parameters as astropy objects. CALC aims to compute VLBI baseline delays to picosecond precision by incorporating general relativistic deflection from the Sun, Earth, and other planets, solid Earth and ocean tide loading, and atmospheric contributions

[PyJKTEBOP](https://github.com/nmiller95/pyjktebop): Python interface by Nikki Miller for the Fortran code [JKTEBOP](https://www.astro.keele.ac.uk/jkt/codes/jktebop.html) for analyzing light and velocity curves of detached eclipsing binaries and transiting planets, by John Southworth

[pymoog](https://github.com/MingjieJian/pymoog): Python 3 wrapper for running the LTE spectrum synthesis part of the Fortran code [MOOG](https://www.as.utexas.edu/~chris/moog.html) by Chris Sneden

[python-fsps](https://github.com/dfm/python-fsps): Python bindings to Charlie Conroy's Flexible Stellar Population Synthesis (FSPS) Fortran code

[radbelt](https://github.com/jacobwilliams/radbelt): AE-8/AP-8 Van Allen belt model, describing the differential or integral, omnidirectional fluxes of electrons (AE-8) and protons (AP-8) in the inner and outer radiation belts, by Jacob Williams

[RADMC-3D Version 2.0](https://github.com/dullemond/radmc3d-2.0): computes the observational appearance of an astrophysical object on the sky of the observer, by dullemond. It solves the non-local radiative transfer problem of dusty media, including thermal radiative transport and scattering.

[radtrancode](https://github.com/nemesiscode/radtrancode): radiative transfer calculations and retrievals, originally written in Oxford University.

[ramses](https://github.com/ALaDyn/ramses): models astrophysical systems, featuring self-gravitating, magnetised, compressible, radiative fluid flows. It is based on the Adaptive Mesh Refinement (AMR) technique on a fully-threaded graded octree.

[riaf-sed](https://github.com/rsnemmen/riaf-sed): computes spectral energy distributions of radiatively inefficient accretion flows (RIAFs) around black holes, by rsnemmen

[Saturn-Mag-Model](https://github.com/NASA-Planetary-Science/Saturn-Mag-Model): Saturnian magnetospheric empirical magnetic field model derived from [Cassini magnetometer](https://science.nasa.gov/mission/cassini/spacecraft/cassini-orbiter/magnetometer/) data

[semianalyticResonance](https://github.com/NicolasPan/semianalyticResonance): Python class by Nicolas Pan providing resonance information using semianalytic methods coded in Fortran and developed in the paper [Semianalytical model for planetary resonances. Application to planets around single and binary stars](https://www.aanda.org/articles/aa/pdf/2021/02/aa39764-20.pdf) by Tabaré Gallardo et al., <i>Astronomy & Astrophysics</i> (2021)

[SFT-1D](https://github.com/sr-dash/SFT-1D): surface flux transport modelling in one dimension (latitude), by Soumyaranjan Dash

[shark](https://github.com/ulebreui/shark): code associated with [Protostellar collapse simulations in spherical geometry with dust coagulation and fragmentation](https://academic.oup.com/mnras/article-abstract/518/3/3326/6815728) (2023), by Ugo Lebreuilly, Valentin Vallucci-Goy, Vincent Guillet, Maxime Lombart, and Pierre Marchand, Monthly Notices of the Royal Astronomical Society, Volume 518, Issue 3, Pages 3326–3343

[SMERCURY-T](https://github.com/SMKreyche/SMERCURY-T): upgrade of the SMERCURY orbital integrator that includes modules to enable the solar tidal spin torque as well as the general relativistic force, by Steven M. Kreyche

[Space geodesy data analysis software suite (SGDASS)](https://github.com/nasa/sgdass): collection of software programs with the primary goal of support of analysis of very long baseline interferometry (VLBI) observations, by Leonid Petrov et al.

[spacepy](https://github.com/spacepy/spacepy): Space Science library for Python, calling Fortran code - contains superposed epoch classes, drift shell tracing, access to magnetic field models, streamline tracing, bootstrap confidence limits, time and coordinate conversions, etc.

[SpectralRadex](https://github.com/uclchem/SpectralRadex): Python library for spectral modelling and RADEX, by Jon Holdship et al. SpectralRadex uses F2PY to compile a version of RADEX written in modern Fortran, most importantly dropping the use of common blocks. As a result, running a RADEX model creates no subprocesses and can be parallelized.

[spiralssched](https://github.com/lucasjord/spiralssched): schedules for the Southern Hemisphere Parallax Interferometric Radio Astrometry Legacy Project (SPiRALS) experiment series, including trigonometric parallax observations, test observations, compactness observations and 3D distance observations, by Lucas Hyland and Gabor Orosz

[splash](https://github.com/danieljprice/splash): visualisation tool for Smoothed Particle Hydrodynamics (SPH) simulations in one, two and three dimensions, developed mainly for astrophysics, by Daniel Price

[squishyplanet](https://github.com/ben-cassese/squishyplanet): package for modeling non-spherical exoplanets, by Ben Cassese et al, [published](https://joss.theoj.org/papers/10.21105/joss.06972) in the <i>Journal of Open Source Software</i> (2024)

[Starburst99](https://github.com/1digitaldesign/starburst99-v7.0.2): stellar population synthesis code for modeling the spectrophotometric and related properties of star-forming galaxies, by Claus Leitherer, updated by 1digitaldesign

[Starlib: Thermonuclear Rate Library](https://github.com/Starlib/Rate-Library): library of thermonuclear reaction and laboratory weak interaction rates. It can be used for studies of stellar models and nucleosynthesis.

[starlink](https://github.com/Starlink/starlink): astronomical data processing

[STARS](https://github.com/UoA-Stars-And-Supernovae/STARS): Aotearoa STARS code of the Jan Eldridge research group, forked from the original stellar evolution code of Peter Eggleton

[starsmasher](https://github.com/jalombar/starsmasher): smoothed particle hydrodynamics code for smashing stars (and planets), by jalombar

[stingray](https://github.com/obreschkow/stingray): mock cone facility for astrophysical applications, by Danail Obreschkow. Also [nbodyx](https://github.com/obreschkow/nbodyx) to run direct gravitational N-body simulations, [procorr](https://github.com/obreschkow/procorr) to compute several correlation functions of periodic 3D density fields in a cubic box, and [surfsuite](https://github.com/obreschkow/surfsuite), a suite of routines to handle the particle data (positions and velocities) in large cosmological simulations, especially the [SURFS simulations](https://research-repository.uwa.edu.au/en/publications/surfs-riding-the-waves-with-synthetic-universes-for-surveys) produced at ICRAR.

[stochastic-parker](https://github.com/xiaocanli/stochastic-parker): solves the Parker’s transport equation (and its extensions) using the stochastic method. Associated paper: [Modeling Electron Acceleration and Transport in the Early Impulsive Phase of the 2017 September 10th Solar Flare](https://iopscience.iop.org/article/10.3847/1538-4357/ac6efe), by Xiaocan Li, Fan Guo, Bin Chen, and Chengcai Shen, and Lindsay Glesener, The Astrophysical Journal Jun 2022

[SuperNu](https://github.com/lanl/SuperNu): Monte Carlo radiative transfer for supernova and kilonova spectra. An associated paper is [Radiation Transport for Explosive Outflows: Opacity Regrouping](https://iopscience.iop.org/article/10.1088/0067-0049/214/2/28), by Ryan T. Wollaeger and Daniel R. van Rossum, <i>Astrophysical Journal</i> (2024).

[swiftest](https://github.com/carlislewishard/swiftest): n-body Integrator for gravitational systems, by Carlisle Wishard et al. It contains the Wisdom-Holman Mapping (WHM), Regularized Mixed Variable Symplectic (RMVS), Democratic Heliocentric (HELIO), and Symplectic Massive Body Algorithm (SyMBA) numerical integrators.

[swiftest](https://github.com/MintonGroup/swiftest): models the long-term dynamical dynamics of n-body systems with a dominant central body, like the solar system, by David Minton et al. It is a re-write of the [Swifter](https://www.boulder.swri.edu/swifter/) software package that incorporates modern programming techniques and performance improvements.

[SWMF](https://github.com/SWMFsoftware/SWMF): Space Weather Modeling Framework is a software framework that provides a common operating environment for the various modeling components included. Each of the components models particular aspects of space weather (sun, heliosphere, magnetosphere, etc) and the various commands allow you to control how those models run and interact with each other.

[synow](https://github.com/eabaron/synow): embodiment of the [Elementary Supernova Framework](https://www.physics.unlv.edu/~jeffery/astro/radtran/jerus.pdf) as developed by David Branch and David Jeffery, by Adam Fisher et al.

[Toolkit for High-ORder Neutrino Radiation Hydrodynamics (thornado)](https://github.com/endeve/thornado): neutrino radiation-hydrodynamics code aiming to simulate core-collapse supernovae using discontinuous Galerkin methods, by Eirik Endeve et al.

[TRECS](https://github.com/abonaldi/TRECS): code to produce radio sources catalogs with user-defined frequencies, area and depth, associated with the paper [The Tiered Radio Extragalactic Continuum Simulation (T-RECS)](https://academic.oup.com/mnras/article/482/1/2/5108200), by Anna Bonaldi et al., <i>Monthly Notices of the Royal Astronomical Society</i> (2019)

[Triple stellar evolution (TSE)](https://github.com/stegmaja/TSE): single stellar evolution and binary interactions are modelled in Python using the binary population synthesis Fortran code [MOBSE](https://mobse-webpage.netlify.app/). An associated paper is [Evolution of massive stellar triples and implications for compact object binary formation](https://academic.oup.com/mnras/article/516/1/1406/6680250), by Jakob Stegmann et al., Monthly Notices of the Royal Astronomical Society (2022).

[TRIPTYCH](https://github.com/pau-amaro-seoane/triptych): simulates the collision of two stars, including the orbital trajectories, merger, and evolution of the merger product, by Pau Amaro Seoane and James C. Lombardi Jr. The code therefore joins three branches of stellar astrophysics: dynamics, hydrodynamics and evolution.

[Turbospectrum_NLTE](https://github.com/bertrandplez/Turbospectrum_NLTE): synthetic stellar spectra calculator in local/non-local thermodynamic equilibrium (LTE/NLTE), by Bertrand Plez et al.

[tycho](https://github.com/aerhianna/tycho): hydrodynamics/evolution code and suite of analysis programs. An associated paper is [TYCHO: Stellar evolution code](2013), by D. Arnett

[UCLCHEM](https://github.com/uclchem/UCLCHEM): gas-grain chemical code for Astrochemistry

[universe-age](https://github.com/shu-yusa/universe-age): calculate the age of the universe for various parameters by integrating Friedmann Equation, by shu-yusa

[vkompth](https://github.com/candebellavita/vkompth): code associated with paper [vKompth: a variable Comptonization model for low-frequency quasi-periodic oscillations in black hole X-ray binaries](https://academic.oup.com/mnras/article/515/2/2099/6649330), by Candela Bellavita et al., Monthly Notices of the Royal Astronomical Society (2022)

[weaklib](https://github.com/starkiller-astro/weaklib): code library for astrophysical applications, from starkiller-astro. It provides preprocessed equation of state (EoS) and neutrino opacity tables for use in neutrino transport calculations.

[White Dwarf Evolution Code (WDEC)](https://github.com/kim554/wdec): code associated with paper [WDEC: A Code for Modeling White Dwarf Structure and Pulsations](https://iopscience.iop.org/article/10.3847/1538-3881/aab70e) (2018), by Agnès Bischoff-Kim and Michael H. Montgomery

[WinNet](https://github.com/nuc-astro/WinNet): single zone nuclear reaction network, capable of calculating many different nucleosynthesis processes (i.e., r-process, nup-process, explosive nucleosynthesis, and many more), associated with paper [The Nuclear Reaction Network WinNet](https://iopscience.iop.org/article/10.3847/1538-4365/acf033), by M. Reichert et al., Astrophysical Journal (2023)

[XNet](https://github.com/starkiller-astro/XNet): thermonuclear reaction network for astrophysical applications, using a variety of temporal integration techniques, from starkiller-astro. It is written in portable modern Fortran and makes use of a variety of matrix solving packages to obtain excellent speed (as much as 50% of peak) on as many platforms as possible.

[xnirspec](https://github.com/nicocardiel/xnirspec): program to visualise and manipulate FITS images, by Nicolás Cardiel, originally written to reduce
spectroscopic data obtained with near-infrared spectrograph NIRSPEC, installed in one of the Keck Telescopes (Hawaii)

[Yale Rotating Evolution Code (YREC)](https://github.com/yreclab/yrec): pseudo-2D stellar evolution code with rotation, modern microphysics, and starspots, by Lyra Cao and Kaili Cao

[Yet Another Particle Simulation (YAPS)](https://github.com/Daniel-Harrington/YAPS): high-performance astrophysics simulation modeling black hole migration resulting from the merger of a large host galaxy with a smaller galaxy, by Daniel Harrington et al. The simulation uses CUDA acceleration and Fourier transforms to compute gravitational interactions between 100 million particles, including two supermassive black holes (SMBHs). 

## Automatic Differentiation
[AD_dnSVM](https://github.com/lauvergn/AD_dnSVM): Fortran Automatic Differentiation tool using forward mode for scalars (S), Vectors (V) and Matrices (M), by David Lauvergnat. It has no limit in terms of the number of independent variables (this number is defined at runtime) and can compute up to third derivatives.

[adjac](https://github.com/pv/adjac): automatic differentiation for generating sparse Jacobians, using Fortran 95 and operator overloading, by Pauli Virtanen

[Audito](https://github.com/Michel-Heinz/Audito): automatic differentiation tool for Fortran, by Michel V. Heinz. The mathematical operators have been overloaded to work with the newly defined types, which include not only the function value, but also the gradient, Hessian and Laplacian.

[autodiff](https://github.com/sgeard/autodiff): automatic differentiation for up to 4th derivatives, by Simon Geard

[Auto-Diff](https://github.com/zoziha/Auto-Diff): implementation in Modern Fortran of backward mode automatic differentiation, by zoziha

[Differentia](https://github.com/Nicholaswogan/Differentia): allows for the computation for derivatives, gradients and Jacobians of Fortran subroutines or functions using forward mode automatic differentiation (AD), by Nicholas Wogan, inspired by [DNAD](https://github.com/joddlehod/dnad) and [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl)

[diffstruc](https://github.com/nedtaylor/diffstruc): library that provides automatic differentiation capabilities through use of an array derived type, by Ned Thaddeus Taylor. It has implemented both forward and reverse mode automatic differentiation.

[Dual Number Automatic Differentiation (DNAD)](https://github.com/joddlehod/dnad): update of code from Yu, W. and Blair, M.: "DNAD, a Simple Tool for Automatic Differentiation of Fortran Codes Using Dual Numbers," Computer Physics Communications, vol. 184, 2013, pp. 1446-1452, by oddlehod. Related project: [Fortran_DNAD](https://github.com/nickbrady/Fortran_DNAD)

[Dual Numbers for Arbitrary Order Automatic Differentiation (DNAOAD)](https://github.com/fpenunuri/DNAOAD): implementation of automatic differentiation capable of handling derivatives of arbitrary order using dual numbers, by F. Peñuñuri et al. This implementation employs a direct approach to represent dual numbers without relying on recursive or nested structures, with associated preprint [here](https://arxiv.org/abs/2501.04159).

[fazang](https://github.com/yizhang-yiz/fazang): library for reverse-mode automatic differentiation, inspired by Stan/Math library, by Yi Zhang

[fortad](https://github.com/lazy-fortran/fortad): source-transformation automatic differentiation (AD): it reads a procedure and writes its derivative as standard Fortran, with no runtime library or compiler plug-in, by Christian Albert

[hyperdualize-fortran](https://github.com/atmmod/hyperdualize-fortran): Python script that converts Fortran source code by replacing standard numeric type declarations (e.g., `real`, `double precision`, `int`, `integer`) with a custom Fortran type `type(hyperdual)`, from atmmod. It also converts variable initializations—including scalars and arrays—to calls to the hyperdual constructor and automatically inserts a `use HDMod` statement into modules, programs, subroutines, or functions that need it.

[m_ad](https://github.com/octoflar/m_ad): collection of matrix derivative tests for forward and reverse mode algorithmic differentiation, by R. Quast. Associated paper: Giles, M. (2008) [Collected matrix derivative results for forward and reverse mode algorithmic differentiation](https://link.springer.com/chapter/10.1007/978-3-540-68942-3_4), Advances in Automatic Differentiation pp 35–44

## Benchmarks and Benchmarking
[Assessment of Programming Languages for Computational Numerical Dynamics](https://github.com/arturofburgos/Assessment-of-Programming-Languages-for-Computational-Numerical-Dynamics): compares different programming languages performance in order to solve CFD and Heat Transfer problems, by arturofburgos

[Bandwidth Benchmark (Fortran version)](https://github.com/RRZE-HPC/TheBandwidthBenchmark-F90): collection of simple streaming kernels for teaching purposes, from RRZE-HPC. It is heavily inspired by John McCalpin's [STREAM](https://www.cs.virginia.edu/stream/).

[Basic Comparison of Various Computing Languages: Python, Julia, Matlab, IDL, R, Java, Scala, C, Fortran](https://github.com/JulesKouatchou/basic_language_comparison) by Jules Kouatchou and Alexander Medema

[bench_density_gradient_wfn](https://github.com/zyth0s/bench_density_gradient_wfn): analyze the performance of evaluating the density gradient with various language implementations (C++/Fortran/Rust/Julia), by zyth0s

[benchio](https://github.com/davidhenty/benchio): simple Fortran parallel IO benchmark for teaching and benchmarking purposes, by David Henty

[Benchmark.f](https://github.com/davidpfister/benchmark.f): KISS library for benchmarking functions and subroutines with precision, by David Pfister

[benchmarks](https://github.com/HPCL/benchmarks): high performance computing benchmarks and associated performance analysis workflows, from HPCL

[Comparison of Programming Languages in Economics](https://github.com/jesusfv/Comparison-Programming-Languages-Economics): code referenced in the paper "A Comparison of Programming Languages in Economics" by S. Borağan Aruoba and Jesús Fernández-Villaverde

[Compiler-benchmark-suites](https://github.com/quepas/Compiler-benchmark-suites): list of benchmark suites (and some loose kernels) in C and Fortran used in the research related to compilers, program performance, scientific computations etc.

[cumsum_benchmark](https://github.com/ivan-pi/cumsum_benchmark): benchmarks for the cumulative sum of an array, in Fortran, C++, Matlab, and Python, using various methods

[do-conc-order](https://github.com/marshallward/do-conc-order): comparison of non-parallel do concurrent(i,j) vs. do concurrent(j,i), using gfortran, ifort, ifx, and nvfortran, by Marshall Ward

[ForBenchmark](https://github.com/gha3mi/forbenchmark): a Fortran library for benchmarking (with support for coarrays). There are [dot_product](https://github.com/gha3mi/forbenchmark/tree/main/benchmarks/dot) benchmark results, by Seyed Ali Ghasemi

[fortran_benchmarks](https://github.com/jannisteunissen/fortran_benchmarks): small benchmarks for allocation, intrinsic functions, function pointers vs. if statements, and `select case`, by Jannis Teunissen

[Fortran Coarray Micro-Benchmark Suite (cafbench)](https://github.com/davidhenty/cafbench): set of benchmarks to measure the performance of various parallel operations involving Fortran coarrays, by David Henty. These include point-to-point ("ping-pong") data transfer patterns, synchronisation patterns and halo-swapping for 3D arrays.

[fortran-math-tests](https://github.com/lyuwen/fortran-math-tests): test programs for Fortran math libraries, by L. Fu

[fortran-speed](https://github.com/alex-robinson/fortran-speed): compares speed of looping over individual arrays of variables with multiple dimensions to looping over arrays of derived types, where e.g., the last dimension is contained within the derived type, by Alex Robinson

[Fortran-Stencil-Microbenchmarks](https://github.com/CogGrinder/Fortran-Stencil-Microbenchmarks): assesses the performance of different memory-bound finite difference kernels, by Vincent Meduski and Hugo Brunie. Compares the results using different hardware and software variables for use as machine-specific best practices.

[Himeno Benchmark in Modern Fortran](https://github.com/degawa/Himeno-Benchmark-in-Modern-Fortran): [Himeno benchmark](https://i.riken.jp/en/supercom/documents/himenobmt/) to evaluate performance of incompressible fluid analysis code, written in Modern Fortran style, achieving almost the same execution performance as the original version, by Tomohiro Degawa. In this program, global variables are eliminated, and some variable names and subroutine names are refactored.

[hpc-medley](https://github.com/moutai/hpc-medley): two publicly available hpc benchmarks: NPB (NAS) and the HPL part of the HPCC challenge. It is used to determine the performance of clustered computing resources.

[Julia, Matlab, Octave, and Fortran FEM Benchmark and Comparison](https://github.com/rdeits/julia-matlab-fortran-fem-benchmark): Benchmark and comparison of Julia, Matlab, Octave, and Fortran for a 2D Poisson problem solved on a unit square, by rdeits. The problem is discretized with Q1 bilinear Lagrange finite elements.

[julia-numpy-fortran-test](https://github.com/mdmaas/julia-numpy-fortran-test): comparing Julia vs Numpy vs Fortran for performance and code simplicity, by mdmaas

[julia-pde-benchmark](https://github.com/johnfgibson/julia-pde-benchmark): benchmarks a very simple numerical integration algorithm for a 1d nonlinear partial differential equation (PDE) in Julia, Python, Matlab, C++, C, and Fortran, by John F. Gibson and Frank Otto. Results include execution time versus size of discretized system, and execution time versus lines of code.

[Julia Syntax: Comparison with Fortran](https://github.com/pnavaro/fortran-vs-julia): simple cheatsheet and some performance comparison for scientific programmers who are interested in discover Julia, by Pierre Navaro

[LINPACK](https://github.com/zaniyah/LINPACK): original (1000x1000 double precision) LINPACK benchmark, with bugfixes, by zaniyah

[mandelbrot-f](https://github.com/jesper-olsen/mandelbrot-f): Mandelbrot benchmark in Fortran by Jesper Olsen, who also has versions in Rust, Erlang, and Mojo

[matmul](https://github.com/certik/matmul): matrix multiplication benchmark by Ondřej Čertík

[Microbenchmarks](https://github.com/JuliaLang/Microbenchmarks): micro benchmark comparison of Julia against other languages, including Fortran, from JuliaLang

[miniApps-for-hpc](https://github.com/vlkale/miniApps-for-hpc): set of small codes representative of larger application programs run on supercomputers, by Vivek Kale. The reason that these codes were developed was to experiment with performance optimizations done on larger application programs.

[NetworkDynamicsBenchmarks](https://github.com/PIK-ICoNe/NetworkDynamicsBenchmarks): scripts for benchmarking dynamical systems on networks, from paper "NetworkDynamics.jl -- Composing and simulating complex networks in Julia", by Michael Lindner et al.

[NPB](https://github.com/LLNL/NPB): fork of the NASA Advanced Supercomputing Division's NAS Parallel Benchmarks, extended to include new benchmarks for unstructured adaptive meshes, parallel I/O, multi-zone applications, and computational grids

[nwchem-tce-triples-kernels](https://github.com/jeffhammond/nwchem-tce-triples-kernels): NWChem TCE CCSD(T) loop-driven kernels for performance optimization experiments, by jeffhammond

[Performance comparison R, Julia, Fortran for Bayesian binary probit](https://github.com/driesbenoit/benchmark_R_Julia_Fortran) by driesbenoit

[pi_examples](https://github.com/UCL-RITS/pi_examples): calculate pi using numerical integration of `1/(1+x**2)`, using Fortran with do concurrent, MPI, OpenMP, OpenACC, and other languages, by Owain Kenway et al.

[plb2](https://github.com/attractivechaos/plb2): nqueen,	matmul,	sudoku, and	bedcov benchmarks in Fortran, C, Lisp, Go, Java, JavaScript, Julia, Python, Rust, and other languages

[Python Performance](https://github.com/scivision/python-performance): performance benchmarks of Python, Numpy, etc. vs. other languages such as Matlab, Julia, Fortran, from scivision

[raytracer](https://github.com/edin/raytracer): raytracer benchmark in dozens of languages, by edin. Associated with paper M. Moreira-Soares, R. Coimbra, L. Rebelo, J. Carvalho & R. D. M. Travasso. "Angiogenic Factors produced by Hypoxic Cells are a leading driver of Anastomoses in Sprouting Angiogenesis–a computational study". Scientific Reports 8, 8726 (2018)

[ScalSALE](https://github.com/Scientific-Computing-Lab-NRCN/ScalSALE): Scalable SALE Benchmark Framework for Supercomputers, from Scientific Computing Lab NRCN

[Simple N-Body with LeapFrog integrator](https://github.com/marblestation/benchmark-leapfrog): Implementation in C, Fortran, Go, Julia and Rust of a very simple N-Body simulator with 3 particles using a LeapFrog integrator. Presented in What can the programming language Rust do for astrophysics?, to appear in the Proceedings of the IAU Symposium 325 on Astroinformatics.

[STREAM2](https://github.com/jklinkenberg-benchmarks/STREAM2): STREAM2 is an attempt to extend the functionality of the STREAM benchmark in two important ways: STREAM2 measures sustained bandwidth at all levels of the cache hierarchy and more clearly exposes the performance differences between reads and writes

[Traveling Salesman Problem Exact algorithm](https://github.com/harveytriana/TspApproach): fastest to slowest are C++, Rust, Go, C#, Fortran, Dart, and Python, by 
Luis Harvey Triana Vega

[Whetstone](https://github.com/akrivitsky7/Whetstone): Whetstone performance testing in Java, C, Fortran and Free Pascal, by Anatoly S. Krivitsky

## Biology and Medicine
[AHA-R1](https://github.com/sbudaev/AHA-R1): large scale simulation model that implements a general decision-making architecture in evolutionary agents, by Sergey Budaev. Each agent is programmed as a whole virtual organism including the genome, rudimentary physiology, the hormonal system, a cognitive architecture and behavioural repertoire.

[All Ages Lead Model (AALM)](https://github.com/USEPA/AALM): evaluates the impact of lead exposures on lead levels in humans, from the U.S. Environmental Protection Agency. It rapidly estimates the effect of exposures on lead concentrations in tissues of children and adults; can assess exposures of a day or more, as well as chronic exposures; and can be applied to specific individuals or to groups of similarly exposed individuals.

[ANCC](https://github.com/YoushanLiu/ANCC): Python scripts and Fortran code for ambient noise tomography, such as computing cross-correlation (with parallel computing), and extracting dispersion curves, by Youshan Liu

[angio](https://github.com/phydev/angio): 3D phase-field modelling for tumor angiogenesis, by phydev. Associated with [paper](https://www.nature.com/articles/s41598-018-27034-8) M. Moreira-Soares, R. Coimbra, L. Rebelo, J. Carvalho & R. D. M. Travasso. Angiogenic Factors produced by Hypoxic Cells are a leading driver of Anastomoses in Sprouting Angiogenesis–a computational study. Scientific Reports 8, 8726 (2018)

[Asexual Penna model](https://github.com/jben-estrada/asexual-penna-model): implementation of a biological aging model, as introduced in the paper by Thadeu Penna, [A Bit-String Model for Biological Aging](https://link.springer.com/article/10.1007/BF02180147), Journal of Statistical Physics 78 (1995)

[BrainTumors](https://github.com/veneciachm/BrainTumors): time and space evolution of a brain tumor in 3D using the reaction-diffusion equation and finite differences to solve it numerically, by veneciachm

[CardiacFEM](https://github.com/Levrero/CardiacFEM): cardiac electro-mechanics solver based on ParaFEM, by Levrero

[CAMI-Gz-Effects-Model-CGEM-](https://github.com/AAM-631/CAMI-Gz-Effects-Model-CGEM-): resource flow-based model of symptom induction and recovery from Gz accelerations in aeronauts. Associated report: [Cerebral Blood Flow Based Computer
Modeling of Gz-Induced Effects](https://pubmed.ncbi.nlm.nih.gov/37069756/), by Kyle Copeland and James E. Whinnery, Civil Aerospace Medical Institute (CAMI) (2023)

[Charge_inversion_and_nanoscales_of_human_cells](https://github.com/Mtanaka77/Charge_inversion_and_nanoscales_of_human_cells): studies giant charge inversion and/or nanoscale phenomena for living cells and does molecular dynamics simulations. An associated paper is [DNA in Nanopores: Counterion Condensation and Coion Depletion](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.94.148103), by Yitzhak Rabin and Motohiko Tanaka, Physical Review Letters (2005).

[Chromatin_Code](https://github.com/achalmahajan1/Chromatin_Code): simulates the genome organization at a resolution of ~100 kbp, along with phase separation of active and silent regions of the genome using first principles. Associated paper: [Euchromatin Activity Enhances Segregation and Compaction of Heterochromatin in the Cell Nucleus](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.12.041033), by Achal Mahajan et al., Phys. Rev. X (2022)

[COVID-testbias](https://github.com/dkhaz/COVID-testbias): Understanding the Bias between the Number of Confirmed Cases and Actual Number of Infections in the COVID-19 Pandemic, by dkhaz and xingangchen

[covid19-vac-st](https://github.com/wcota/covid19-vac-st): code and data for the paper [Effects of infection fatality ratio and social contact matrices on vaccine prioritization strategies](https://pubs.aip.org/aip/cha/article-abstract/32/9/093102/2835812/Effects-of-infection-fatality-ratio-and-social), by A. Schulenburg, W. Cota, G. S. Costa, and S. C. Ferreira, Chaos. 2022 Sep;32(9):093102

[DISCOVER](https://github.com/NKI-CCB/DISCOVER): co-occurrence and mutual exclusivity analysis for cancer genomics data. An associated paper is [A novel independence test for somatic alterations in cancer shows that biology drives mutual exclusivity but chance explains most co-occurrence](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-1114-x), by Sander Canisius et al., <i>Genome Biology</i> (2016).

[droplets_simulation](https://github.com/Enehentaro/droplets_simulation): simulation of virus-laden droplets behavior from AFDET (Advanced Fluid Dynamics and Energy Transfer Lab)

[dynSIS](https://github.com/wcota/dynSIS): code for paper [Optimized Gillespie algorithms for the simulation of Markovian epidemic processes on large and heterogeneous networks](https://www.sciencedirect.com/science/article/abs/pii/S0010465517301893), by Wesley Cota and Silvio C. Ferreira, Computer Physics Communications v. 219 (2017) pp 303-312

[ECOSYS](https://github.com/jinyun1tang/ECOSYS): code for terrestrial ecosystem biogeochemistry, by Robert Grant. A related project is [EcoSim](https://github.com/jinyun1tang/EcoSIM).

[EpiDetector](https://github.com/pecanka/epidetector): identifies epistasis (i.e., gene-to-gene interactions) in a genome-wide analysis setting, by Jakub Pecanka. EpiDetector implements several flavors of a two-stage testing approach. The underlying methodology is described in this [paper](https://academic.oup.com/biostatistics/article/18/3/477/2970370?) and [book chapter](https://link.springer.com/protocol/10.1007/978-1-0716-0947-7_6).

[Euplectella_HPC](https://github.com/giacomofalcucci/Euplectella_HPC): code for paper [Extreme flow simulations reveal skeletal adaptations of deep-sea sponges](https://www.nature.com/articles/s41586-021-03658-1), by Giacomo Falcucci et al., Nature volume 595, pp 537–541 (2021)

[Fortran-based-NRM-construction-tool](https://github.com/hadeeul/Fortran-based-NRM-construction-tool): fast, lightweight utility for animal breeding and quantitative genetics that constructs the Numerator Relationship Matrix and its Sparse Inverse from pedigree records using Henderson’s Rules (ignoring inbreeding in Mendelian sampling variance), by Hadeeul Islam

[Fortran Image Processing](https://github.com/hpcnpatel/Fortran_Image_Processing): processing, manipulating, and filtering CT scan data, by Nisarg Patel. A CT scan data could be binary RAW data or VTK data.

[FSATOOL](https://github.com/fsatool/fsatool): fast sampling and analysis tool for biomolecules, by haomiao et al.

[GENeralized-Ensemble SImulation System (GENESIS)](https://github.com/genesis-release-r-ccs/genesis-2.0): molecular dynamics and modeling software for bimolecular systems such as proteins, lipids, nucleic acids, glycans, and their complexes. Main site is [here](https://www.r-ccs.riken.jp/labs/cbrt/).

[Genetic load, eco-evolutionary feedback and extinction in metapopulations](https://github.com/O23325/Genetic-load-eco-evolutionary-feedback-and-extinction-in-metapopulations): simulations by Oluwafunmilola Olusanya et al.

[GR-Eye](https://github.com/fbraeu90/GR-Eye): 3D Homogenized Constrained Mixture Model for Eye Growth and Remodeling - A Model of Staphyloma Formation, implemented as an Abaqus UMAT, by Fabian A. Braeu

[Haemflow-cl0](https://github.com/abdrysdale/Haemflow-cl0): cardiovascular model by Alex Drysdale for the venous and arterial systems based on the paper [A concentrated parameter model for the human cardiovascular system including heart valve dynamics and atrioventricular interaction](https://www.sciencedirect.com/science/article/abs/pii/S1350453305002195), by Theodosios Korakianitis and Yubing Shi, <i>Medical Engineering & Physics</i> (2006)

[Hierarchical Clustering of Correlation Patterns (HCCP)](https://github.com/yesint/hccp): algorithm and software for dynamic domain identification in proteins. An associated paper is [Hierarchical clustering of the correlation patterns: New method of domain identification in proteins](https://www.sciencedirect.com/science/article/abs/pii/S0301462205001523), by S. O. Yesylevskyy et al., <i>Biophysical Chemistry</i> (2006)

[hole2](https://github.com/osmart/hole2): analysis and visualisation of the pore dimensions of the holes through molecular structures of ion channels, by Oliver Smart et al.

[ichthyotox](https://github.com/oceanicsdotio/ichthyotox): simulates drunk fish in dynamic environments, by Keeney

[Illustrate](https://github.com/ccsb-scripps/Illustrate): biomolecular illustration tool. Associated paper: Goodsell, D.S., Autin, L, Olson, A.J.,Goodsell, D. S., Autin, L., & Olson, A. J. (2019). [*Illustrate*: Software for biomolecular illustration](https://www.cell.com/structure/fulltext/S0969-2126(19)30282-5). *Structure*, 27(11), 1716-1720.e1.

[ktz-phasediag](https://github.com/mgirardis/ktz-phasediag): generates phase diagram for the KTz Neuron. Code written for the paper Girardi-Schappo M, Bortolotto GS, Stenzinger RV, Gonsalves JJ, Tragtenberg MHR (2017) [Phase diagrams and dynamics of a computationally efficient map-based neuron model](https://github.com/mgirardis/ktz-phasediag). PLoS ONE 12(3): e0174621.

[lungsim (Aether)](https://github.com/LungNoodle/lungsim): pulmonary simulation library

[Motility Analysis of T-Cell Histories in Activation (MATCHA)](https://github.com/BerkeleyLab/matcha): designs virtual T cells that move like biological T cells, from  BerkeleyLab and Northern New Mexico College. The virtual T cells will match the speed and turning angle distributions of biological cells.

[MycoplasmaGenitalium](https://github.com/ccsb-scripps/MycoplasmaGenitalium): modelling of Mycoplasma genitalium based on the WC computational model, by Ludovic Autin and Martina Maritan

[NuPoP_Fortran](https://github.com/jipingw/NuPoP_Fortran): code to predict the nucleosome positioning based on DNA sequences underlying the [NuPoP](https://bioconductor.org/packages/release/bioc/html/NuPoP.html) R package. Associated paper: [Predicting nucleosome positioning using a duration Hidden Markov Model](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-11-346), by Liqun Xi et al., BMC Bioinformatics (2010).

[Open Continuum Mechanics, Imaging, Signal processing and System identification (OpenCMISS-Iron)](https://github.com/OpenCMISS/iron): computational back-end for a mathematical modelling environment that enables the application of finite element analysis techniques to a variety of complex bioengineering problems, by Chris Bradley et al.

[ParizPLOS2021](https://github.com/ITNG/ParizPLOS2021): code associated with paper Pariz A, Fischer I, Valizadeh A, Mirasso C (2021) [Transmission delays and frequency detuning can regulate information flow between brain regions](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1008129). PLoS Comput Biol 17(4)

[Parse](https://github.com/stevewhitten/Parse): predicts protein regions that are disordered, and which subset of those can undergo phase separation. Associated paper: Paiz, E.A., Allen, J.H., Correia, J.J., Fitzkee, N.C., Hough, L.E., Whitten, S.T. [Beta turn propensity and a model polymer scaling exponent identify intrinsically disordered phase-separating proteins](https://www.jbc.org/article/S0021-9258(21)01149-2/fulltext) J. Biol. Chem. 297, 101343 (2021).

[Phytoplankton Individual-Based Model (PIBM)](https://github.com/BingzhangChen/PIBM): an associated paper is [PIBM 1.0: An individual-based model for simulating phytoplankton acclimation, diversity, and evolution in the ocean](https://gmd.copernicus.org/preprints/gmd-2024-130/), by Iria Sala and Bingzhang Chen, <i>Geoscientific Model Development</i> (2024)

[PLOSCB2022](https://github.com/mholla/PLOSCB2022): code associated with [Orchestrated neuronal migration and cortical folding: A computational and experimental study](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1010190), by Shuolun Wang et al., PLOS Computational Biology (2022)

[QMCube (ren-qm3)](https://github.com/sergio-marti/ren-qm3): suite written in Python, calling Fortran codes, initially focused
on multiscale QM/MM simulations of biological systems, but open enough to address other kinds of problems. Associated paper: [QMCube (QM3): An all-purpose suite for multiscale QM/MM calculations](https://onlinelibrary.wiley.com/doi/abs/10.1002/jcc.26465), by Sergio Martí, J. Comput. Chem. 2021, 42, 447-457

[qptabsearch](https://github.com/stivalaa/qptabsearch): tableau-based protein substructure search using quadratic programming. Associated paper: Stivala, A., Wirth, A. and Stuckey, P., [Tableau-based protein substructure search using quadratic programming](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-10-153), BMC Bioinformatics 2009, 10:153

[RBC3D](https://github.com/comp-physics/RBC3D): spectral boundary integral solver for cell-scale blood flow. Associated paper: Bryngelson, S. H., Guéniat, F., & Freund, J. B. (2019), [Irregular dynamics of cellular blood flow in a model microvessel](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.100.012203), Physical Review E, 100, 012203.

[Reproductive Simulation Library (reprosim)](https://github.com/VirtualPregnancy/reprosim): placenta and uterus simulation libraries by Monika Byrne et al.

[sequoia_notR](https://github.com/JiscaH/sequoia_notR): stand-alone equivalent to the R package [sequoia](https://cran.r-project.org/web/packages/sequoia/index.html), associated with paper [Pedigree reconstruction from SNP data: parentage assignment, sibship clustering and beyond](https://onlinelibrary.wiley.com/doi/10.1111/1755-0998.12665), by Jisca Huisman, Molecular Ecology Resources (2017). A related project is [sequoiaExtra](https://github.com/JiscaH/sequoiaExtra), a collection of R functions and Fortran programs loosely associated with R package sequoia and/or for general population genetics purposes.

[Smallpox-in-Aboriginal-Australia](https://github.com/mcnitschke/Smallpox-in-Aboriginal-Australia): stochastic epidemiological models to test the origin and demographic impact of smallpox on Aboriginal Australians in the 18th Century, by Matthew Cody Nitschke and Corey Bradshaw

[snakedali](https://github.com/Doudna-lab/snakedali): program for protein structural alignment and structure database search, based on the Dali (distance matrix alignment) method, from Doudna-lab

[songbird-evo-model-FORTRAN](https://github.com/Kaw-Han/songbird-evo-model-FORTRAN): models evolution in a genetically simple population of songbirds, by Kaw-Han

[SPECIES](https://github.com/jipingw/SPECIES): R package for species number estimation with underlying Fortran code, by Ji-Ping Wang

[svFSI](https://github.com/SimVascular/svFSI): multi-physics finite element solver for patient-specific blood flow simulation including fluid-structure interaction and cardiac electrophysiology, by Vijay Vedula et al.

[System for Processing Image Data from Electron microscopy and Related fields (SPIDER)](https://github.com/spider-em/SPIDER): image processing system for electron microscopy, especially useful for single-particle reconstruction, by Joachim Frank et al.

[siQ-ChIP: sans spike-in Quantitative ChIP-seq](https://github.com/BradleyDickson/siQ-ChIP): small package of bash and Fortran codes used to quantify ChIP-seq data without requiring "spike-ins" to be added to the ChIP-seq protocol. Associated with [paper](https://www.jbc.org/article/S0021-9258(17)50412-3/fulltext) J Biol Chem. 2020 Nov 20;295(47):15826-15837. "A physical basis for quantitative ChIP-sequencing" by Bradley M Dickson, Rochelle L Tiedemann, Alison A Chomiak, Evan M Cornett, Robert M Vaughan, and Scott B Rothbart

[Texture-Toolbox](https://github.com/cgreen259/Texture-Toolbox): allows the user to input a 2D or 3D image, in the form of a NumPy array and calculate 43 commonly used, texture features of the image, by cgreen259. Quantisation methods are also avaiable to improve feature stability in the form of Fixed Bin Width (FBW) and Fixed Bin Number (FBN).

[TRIDENT](https://github.com/TRIBO-Pprime/TRIDENT): program for [dental microwear analysis](https://en.wikipedia.org/wiki/Dental_microwear), by Arthur Francisco

[umat_cartilage](https://github.com/shayansss/umat_cartilage): subroutines for a multiphasic and fibril-reinforced model of articular cartilage, by shayansss

## Climate and Weather
[2L-DRM](https://github.com/erickjomp/2L-DRM): code associated with paper [Two-Layer Dynamic Recycling Model (2L-DRM): Learning from Moisture Tracking Models of Different Complexity](https://journals.ametsoc.org/view/journals/hydr/21/1/jhm-d-19-0101.1.xml), by F. Dominguez et al., <i>Journal of Hydrometeorology</i> (2020)

[asgs](https://github.com/StormSurgeLive/asgs): the ADCIRC Surge Guidance System (ASGS), from 
StormSurgeLive, provides software infrastructure for automating ADCIRC for real time or operational deployments, as well as a variety of tools for pre- and post-processing ADCIRC data.

[Automatic Lidar and Ceilometer Processing Framework (ALCF)](https://github.com/alcf-lidar/alcf): tool for processing of automatic lidar and ceilometer (ALC) data and intercomparison with atmospheric models such as general circulation models (GCMs), numerical weather prediction models (NWP) and reanalyses with a lidar simulator using the COPS instrument simulator framework running offline on model output

[bin-microphysics-model](https://github.com/UoM-maul1609/bin-microphysics-model): bin-microphysics cloud model used in research and teaching, by Paul J. Connolly, who has other projects for cloud physics

[CAPE](https://github.com/KlemensBarfus/CAPE): calculates Convectively Available Potential Energy (CAPE), which describes the instability of the atmosphere and provides an approximation of updraft strength within a thunderstorm, by Klemens Barfus

[C_ClWxSim](https://github.com/RosesHaveThorns/C_ClWxSim): very simplistic weather and climate simulator for worldbuilding, from RosesHaveThorns

[Climate Modelling and Diagnostics Toolkit (climt)](https://github.com/CliMT/climt): Python based library which provides a modular and intuitive approach to writing numerical models of the climate system. climt provides state-of-the art components and an easy-to-use interface to allow writing research quality models without modifying the underlying Fortran code.

[Cloud-J](https://github.com/geoschem/Cloud-J): multi-scattering eight-stream radiative transfer model for solar radiation based on [Fast-J](https://www.ess.uci.edu/group/prather/scholar_software), originally developed by Michael J. Prather (UCI)

[Cloud Layers Unified By Binormals (clubb_release)](https://github.com/larson-group/clubb_release): single-column atmospheric model, with associated preprint [CLUBB-SILHS: A parameterization of subgrid variability in the atmosphere](https://arxiv.org/pdf/1711.03675.pdf), by Vincent E. Larson

[Cloud Model 1 (CM1)](https://github.com/NCAR/CM1): three-dimensional, non-hydrostatic, non-linear, time-dependent numerical model designed for idealized studies of atmospheric phenomena, by David Ahijevych and George H. Bryan

[convert_mpas](https://github.com/mgduda/convert_mpas): general conversion utility for MPAS-Atmosphere output files, by Michael Duda and David Ahijevych

[CRUST](https://github.com/ClimaticResearchUnit/CRUST): Climatic Research Unit Standardisation of Tree-ring data

[CTSM](https://github.com/ESCOMP/CTSM): Community Terrestrial Systems Model (includes the Community Land Model of CESM), from ESCOMP

[dinsol-v1.0-linux](https://github.com/Emerson-D-Oliveira/dinsol-v1.0-linux): simulates the incoming solar radiation at the top of the atmosphere following the Milankovitch cycles theory, by Emerson Damasceno Oliveira. The tool is ideal for preparing the boundary conditions of climate models, beyond being a helpful tool for educational purposes.

[Dutch Atmospheric Large Eddy Simulation (DALES)](https://github.com/dalesteam/dales): An associated paper is [Large-Eddy Simulation Comparison of Neutral Flow Over a Canopy: Sensitivities to Physical and Numerical Conditions, and Similarity to Other Representations](https://link.springer.com/article/10.1007/s10546-016-0182-5), by H.G. Ouwersloot et al., <i>Boundary-Layer Meteorology</i> (2017)

[dwarf-p-cloudsc](https://github.com/ecmwf-ifs/dwarf-p-cloudsc): standalone mini-app of the ECMWF cloud microphysics parameterization, by Michael Lange, Willem Deconinck, and Balthasar Reuter

[E3SM](https://github.com/E3SM-Project/E3SM): Energy Exascale Earth System Model source code, by E3SM-Project

[easyclimate-backend](https://github.com/shenyulu/easyclimate-backend): back end for the [Easy Climate](https://easyclimate.readthedocs.io/en/latest/overview.html) project for climate data analysis, by Yi Zhang 

[ecrad](https://github.com/ecmwf/ecrad): offline version of a radiation scheme suitable for use in atmospheric weather and climate models, from ecmwf

[ExoRT](https://github.com/storyofthewolf/ExoRT): reasonably flexible two-stream radiative transfer code designed for use with 3D climate models, by Eric T. Wolf. In this software, contained are builds for a 1-D offline version, and for directly interfacing with CESM/CAM4.

[firedanger](https://github.com/ARVE-Research/firedanger): convert monthly meteorology into daily estimates of weather and fire danger, by Leo Lai

[flash-drought](https://github.com/jb6465/flash-drought): code for [flash drought](https://www.drought.gov/what-is-drought/flash-drought) decomposition, by Jessica Bhardwaj and Mike Hobbins

[FMS](https://github.com/NOAA-GFDL/FMS): Flexible Modeling System (FMS), from NOAA-GFDL, is a software environment that supports the efficient development, construction, execution, and scientific interpretation of atmospheric, oceanic, and climate system models

[fortran-open-meteo](https://github.com/tkdhss111/fortran-open-meteo): Weather Forecasts Download Server for [Open-meteo](https://open-meteo.com/), by Hisashi Takeda

[fst-tools](https://github.com/ECCC-ASTD-MRD/fst-tools): tools to manipulate [RPN standard files](https://web.unbc.ca/~funnel0/fst2grib/resources/fstd.pdf), from Meteorological Research Informatics Services of Canada

[gcm](https://github.com/pqnelson/gcm): Toy General Circulation Model in Literate Fortran, by pqnelson

[Global ECMWF Fire Forecast (GEFF) model (geff)](https://github.com/ecmwf-projects/geff): calculates fire danger indices from atmospheric inputs. It implements the Fire Weather Index, the National Fire Danger Rating System and the McArthur ratings in one single infrastructure.

[GEOCLIM-dynsoil-steady-state](https://github.com/piermafrost/GEOCLIM-dynsoil-steady-state): computes geographically-distributed chemical weathering rates (along with associated parameters) at steady-state, according to the given climatology (temperature and runoff) for several CO2 levels (2 at least), the topographic slope and the lithology fraction in each grid cell, by Nick Swanson-Hysell and Yuem Park

[Global-Regional Integrated Forecast System (GRIST)](https://github.com/GRIST-Dev/GRIST): atmospheric model framework system that aims at the development of global-regional and weather-climate integration. An associated paper is [Intercomparison of two model climates simulated by a unified weather-climate model system (GRIST), part II: Madden–Julian oscillation](https://link.springer.com/article/10.1007/s00382-024-07527-1), by Zhen Fu et al., <i>Climate Dynamics</i> (2025).

[Finite Element Sea Ice-Ocean Model (FESOM2)](https://github.com/FESOM/fesom2): Multi-resolution ocean general circulation model that solves the equations of motion describing the ocean and sea ice using finite-element and finite-volume methods on unstructured computational grids. The model is developed and supported by researchers at the Alfred Wegener Institute, Helmholtz Centre for Polar and Marine Research (AWI), in Bremerhaven, Germany.

[fv3gfs](https://github.com/NOAA-EMC/fv3gfs): Finite­ Volume Cubed-Sphere dynamical core (FV3) Global Forecasting System (GFS), from NOAA-EMC

[GARD](https://github.com/NCAR/GARD): Generalized Analog Regression Downscaling code, from NCAR

[GemmesF90](https://github.com/timongo/GemmesF90): code corresponding to paper "Financial impacts of climate change mitigation policies and their macroeconomic implications: a stock-flow consistent approach." Climate Policy 20.2 (2020): 179-198, by timongo

[GFDL_atmos_cubed_sphere](https://github.com/NOAA-GFDL/GFDL_atmos_cubed_sphere): GFDL atmos_cubed_sphere dynamical core code, from NOAA-GFDL

[Global Environmental Multiscale Model (GEM)](https://github.com/ECCC-ASTD-MRD/gem): integrated forecasting and data assimilation system developed by the Atmospheric Numerical Prediction Research Section, Meteorological Research Division, of Environment and Climate Change Canada.

[Gridded Meteorological Ensemble Tool (GMET)](https://github.com/NCAR/GMET): software for created gridded meteorological datasets for precipitation and temperature, by Andy Newman. The current applications have been at a daily timestep, yielding daily total precipitation, mean temperature and temperature range.

[GVTD-X](https://github.com/tomonori-93/GVTD-X): implements numerical method to retrieve tangential and radial wind components in atmospheric vortices from single-Doppler radar observations, which is named from pronounciation of a abbreviation "GVTD-HeCs" (Generalized Velocity Track Display with the Helmholtz-decomposition-based Closure assumption). By Satoki Tsujino.

[gwgen_f90](https://github.com/ARVE-Research/gwgen_f90): globally applicable weather generator, associated with the paper [A globally calibrated scheme for generating daily meteorology from monthly statistics: Global-WGEN (GWGEN) v1.0](https://gmd.copernicus.org/articles/10/3771/2017/), by Philipp S. Sommer and Jed O. Kaplan, <i>Geoscientific Model Development</i> (2017)

[Hail Trajectory Clustering](https://github.com/adams-selin/trajectory_clustering): groups three-dimensional hail trajectories into similar clusters. Associated with paper Adams-Selin, R., 2023: A three-dimensional trajectory clustering technique. Monthly Weather Review

[HexKloud](https://github.com/louiswicker/HexKloud): Joe Klemp's toy cloud model modified by NSSL scientists

[High-resolution Intermediate Complexity Atmospheric Research model (HICAR)](https://github.com/HICAR-Model/HICAR): variant of the Intermediate Complexity Atmospheric Research (ICAR) model developed for sub-kilometer resolutions. Associated preprint: Reynolds, D. S., et al., [The High-resolution Intermediate Complexity Atmospheric Research (HICAR v1.0) Model Enables Fast Dynamic Downscaling to the Hectometer Scale](https://gmd.copernicus.org/preprints/gmd-2023-16/gmd-2023-16.pdf), Geosci. Model Dev. (2023) in review

[Himawari_HSD_Reader](https://github.com/simonrp84/Himawari_HSD_Reader): reader for data from Japan's [Himawari satellite](https://en.wikipedia.org/wiki/Himawari_8), by Simon Proud. This utility reads 'raw' HSD format data and can convert it into more friendly formats such as NetCDF4.

[Hurricane Analysis and Forecast System (HAFS)](https://github.com/hafs-community/HAFS): Unified Forecast System (UFS) hurricane application, an FV3 (Finite­ Volume Cubed-Sphere Dynamical Core) based multi-scale model and data assimilation system capable of providing tropical cyclone (TC, including hurricane and typhoon) analyses and forecasts of the inner core structure

[icar](https://github.com/NCAR/icar): Intermediate Complexity Atmospheric Research Model (ICAR), from NCAR, a simplified atmospheric model designed primarily for climate downscaling, atmospheric sensitivity tests, and hopefully educational uses

[libsim](https://github.com/ARPA-SIMC/libsim): libraries from ARPA-SIMC include a general purpose ''base'' library with modules for handling character variables, csv files, command-line arguments, physical constants, date and time computations, georeferenced coordinates, growable arrays and list structures of any type and other. Another set of libraries is specific to Meteorology and Earth Science and allows to work with gridded and sparse georeferenced data, perform interpolations, statistical processing in time, data quality control, thermodynamic computations.

[libtdlpack](https://github.com/NOAA-MDL/libtdlpack): subset of subroutines from the MOS-2000 Software System for the TDLPACK data format, from NOAA-MDL

[LMDZE](https://github.com/lguez/LMDZE): simplified version of the [LMDZ](http://lmdz.lmd.jussieu.fr/) atmospheric general circulation model, by Lionel Guez. It has evolved aiming at clarity and robustness of the source code, taking advantage of modern features of the Fortran language.

[MITgcm](https://github.com/MITgcm/MITgcm): A numerical model designed for study of the atmosphere, ocean, and climate, MITgcm’s (General Circulation Model) flexible non-hydrostatic formulation enables it to efficiently simulate fluid phenomena over a wide range of scales; its adjoint capabilities enable it to be applied to sensitivity questions and to parameter and state estimation problems.

[Ml2pl](https://github.com/lguez/Ml2pl): interpolates atmospheric data at model levels to pressure levels, by Lionel Guez. Input and output are in NetCDF format.

[Model Coupling Toolkit (MCT)](https://github.com/MCSclimate/MCT): toolkit to support the construction of highly portable and extensible high-performance couplers for distributed memory parallel coupled models, by Robert Jacob et al.

[Model for Prediction Across Scales (MPAS)](https://github.com/MPAS-Dev/MPAS-Model): develops atmosphere, ocean, and other earth-system simulation components for use in climate, regional climate, and weather studies. The primary development partners are the climate modeling group at Los Alamos National Laboratory (COSIM) and the National Center for Atmospheric Research.

[Model of an idealized Moist Atmosphere (MiMA)](https://github.com/mjucker/MiMA): intermediate-complexity General Circulation Model with interactive water vapor and full radiation. It is published in M Jucker and EP Gerber, 2017: [Untangling the annual cycle of the tropical tropopause layer with an idealized moist model](https://journals.ametsoc.org/view/journals/clim/30/18/jcli-d-17-0127.1.xml), Journal of Climate 30, 7339-7358.

[multio](https://github.com/ecmwf/multio): package developed by ECMWF that provides an application programming interface (API) for I/O-server functionality for distributed earth-system models and post-processing pipelines of a user-programmable list of actions

[National Ocean Service Operational Forecast System from NCEP Central Operations (nosofs-NCO)](https://github.com/ioos/nosofs-NCO): copy from NOAA's PMB website. This repository contains updates needed to run using GCC/GFortran compilers.

[NCAR Command Language (NCL)](https://github.com/NCAR/ncl): scripting language for the analysis and visualization of climate and weather data, from NCAR

[NCEPLIBS G2](https://github.com/NOAA-EMC/NCEPLIBS-g2): Utilities for coding/decoding GRIB2 messages, by Hang Lei et al. This library contains Fortran 90 decoder/encoder routines for GRIB edition 2, as well as indexing/searching utility routines.

[NoahMP](https://github.com/ESMWG/NoahMP): Noah with multiparameterization options (NoahMP) land surface model, from ESMWG

[Noah-OWP-Modular](https://github.com/NOAA-OWP/noah-owp-modular): extended, refactored version of the [Noah-MP](https://github.com/NCAR/noahmp/) land surface model, by K. Jennings et al. In order to ease readability, adaptability, and interoperability, the model has been broken out into a series of modules and data types that represent various components of model information and parameters as well as the energy and water balances.

[OGSTM](https://github.com/inogs/ogstm): offline transport reaction model used to solve temporal evolution of 3D Eulerian advection and diffusion processes, by Giorgio Bolzon and Paolo Lazzari. The tool is employed in the context of operational oceanography and to perform climate scenario simulations.

[PrecisionSpec-Analyzer](https://github.com/Razumovskyy/PrecisionSpec-Analyzer), a high-precision tool for atmospheric absorption calculations over narrow spectral ranges, focusing on detailed spectroscopic analysis using HITRAN and HITEMP data with standard and custom line shapes for terrestrial atmospheric studies, by Mikhail Razumovskiy

[prepbufr_decoder](https://github.com/ShawnMurdzek-NOAA/prepbufr_decoder): decode prepBUFR files to CSVs and encode CSVs to prepBUFR files, by Shawn Murdzek. BUFR (Binary Universal Form for the Representation of meteorological data) is Table Driven Data Representation Forms approved by the World Meteorological Organization (WMO) for operational use since 1988. 

[prodsim](https://github.com/ARPA-SIMC/prodsim): collection of shell scripts and Fortran programs based on libsim, by Davide Cesari and ddales3. It is designed for processing raw numerical weather prediction (NWP) model output data and perform physically-based operations in order to obtain postprocessed data

[pytdlpack](https://github.com/eengl/pytdlpack): Python interface for reading and writing TDLPACK data, by eengl

[RegCM](https://github.com/ictp-esp/RegCM): Regional Climate Model system RegCM, originally developed at the National Center for Atmospheric Research (NCAR), is maintained in the Earth System Physics (ESP) section of the ICTP.

[Regional Atmospheric Modeling System (RAMS)](https://github.com/RAMSmodel/RAMS): highly versatile numerical code
developed by several groups over the years, including the scientists at Colorado State University, the ASTER division of Mission Research Corporation, and ATMET. RAMS is used for
simulating and forecasting meteorological phenomena. 

[RTE+RRTMGP](https://github.com/earth-system-radiation/rte-rrtmgp) computes radiative fluxes in planetary atmospheres, from earth-system-radiation. RTE+RRTMGP is described in a paper in Journal of Advances in Modeling Earth Systems.

[Scalable Computing for Advanced Library and Environment (SCALE)](https://github.com/scale-met/scale): basic library for weather and climate model of the earth and planets aimed to be widely used in various models. The SCALE library is developed with co-design by researchers of computational science and computer science.

[scream](https://github.com/E3SM-Project/scream): global atmosphere model targeted towards 3 km ("cloud resolving") resolution. It is part of the Energy Exascale Earth System Model (E3SM)

[shumlib](https://github.com/metomi/shumlib): libraries which are used by the UM; the UK Met Office's Unified Model, that may be of use to external tools or applications where identical functionality is desired. The hope of the project is to enable developers to quickly and easily access parts of the UM code that are commonly duplicated elsewhere.

[simple atmospheric models](https://github.com/mathewbarlow/simple-atmospheric-models): simple models of the atmosphere (and ocean), for classroom examples, by Mathew Barlow

[SPARTACUS-Surface - Canopy radiation scheme](https://github.com/ecmwf/spartacus-surface): computes radiative transfer in complex 3D surface canopies, such as forests and cities, by Robin Hogan and VakankGrang. It makes use of the "SPARTACUS" technique, originally developed for clouds. 

[speedy.f90](https://github.com/samhatfield/speedy.f90): intermediate complexity atmospheric general circulation model written in modern Fortran, by Sam Hatfield and Leo Saffin It is based on [SPEEDY](http://users.ictp.it/~kucharsk/speedy-net.html), developed by Fred Kucharski, Franco Molteni and Martin P. King.

[SPEEDY-ML](https://github.com/Arcomano1234/SPEEDY-ML): combines the atmospheric general circulation model (AGCM) SPEEDY with a reservoir computing-based machine learning algorithm for weather prediction and climate simulations, by Troy Arcomano.

[swirltran](https://github.com/pueo-labs/swirltran): fluid & weather simulator, geophysical data lab, and numerical benchmark in luminous OKLab CRT phosphor, by Nick Seal

[System for Atmospheric Modeling (SAM_SRCv6.11)](https://github.com/KuangLab-Harvard/SAM_SRCv6.11): evolved from the Large-Eddy Simulation (LES) model, from KuangLab-Harvard. Documented [here](https://harvardwiki.atlassian.net/wiki/spaces/climatemodeling/pages/54006192/SAM).

[tcane_fortran](https://github.com/eabarnes1010/tcane_fortran): evaluate pre-trained artificial neural networks to estimate consensus hurricane intensity and track errors, as well as the associated uncertainties of the network predictions. Associated paper: Barnes, Elizabeth A., Randal J. Barnes and Nicolas Gordillo, 2021: [Adding Uncertainty to Neural Network Regression Tasks in the Geosciences](https://arxiv.org/abs/2109.07250)

[TorchClim](https://github.com/dudek313/torchclim): framework that allows the introduction of ML/AI models that were trained using PyTorch into a climate model (aka GCM), by dudek313 and ktrapeznikov. It facilitates a fast turnover of the train-test-run workflow allowing for quick development of ML/AI-based parametrizations into parallel and distributed environments.

[UCLALES-SALSA](https://github.com/UCLALES-SALSA/UCLALES-SALSA): large-eddy model coupled with a detailed sectional microphysics module for aerosol, clouds and precipitation, by Juha Tonttila et al.

[urban Dutch Atmospheric Large Eddy Simulation (u-dales)](https://github.com/uDALES/u-dales): large-eddy simulation (LES) model for urban environments. LES is an approach to turbulence modelling used in computational fluid dynamics to simulate turbulent flows over a wide range of spatial and temporal scales.

[Unified Forecast System (UFS) weather model](https://github.com/ufs-community/ufs-weather-model): weather model is used in several of the UFS applications, including the medium-range weather application and the short-range weather application.

[WAve Model (WAM)](https://github.com/myWAveModel/WAM): spectral wave model, by r-hartmann et al. A related paper is [The WAM Model -- A Third Generation Ocean Wave Prediction Model](https://journals.ametsoc.org/view/journals/phoc/18/12/1520-0485_1988_018_1775_twmtgo_2_0_co_2.xml), <i>Journal of Physical Oceanography</i> (1988).

[wavetrisk_hydrostatic](https://github.com/kevlahan/wavetrisk_hydrostatic): dynamically adaptive wavelet-based experimental climate model that provides global three-dimensional atmosphere or ocean models, by kevlahan and Thomas Dubos. It solves the multilayer shallow water equations with Lagrangian vertical coordinates in Boussinesq form using a mimetic method similar to that of [DYNAMICO](https://github.com/terrayl/Dynamico).

[weather-buoys](https://github.com/modern-fortran/weather-buoys): Processing weather buoy data in parallel, from modern-fortran

[WRF](https://github.com/wrf-model/WRF): Weather Research and Forecasting (WRF) model

## Code Tools
[bench-cli](https://github.com/Lateralus138/bench-cli): cross-platform command line tool to benchmark commands and other executables/scripts in command lines written in Fortran, by Lateralus138. Very precise and fast.

[dbrew-for](https://github.com/ivan-pi/dbrew-for): interfaces to the DBrew library for Dynamic Binary Rewriting by Ivan Pribec

[exception_handling](https://github.com/tillackseb/exception_handling): tools for exception handling and tracing, by Sebastian Tillack

[exceptions](https://github.com/arjenmarkus/exceptions): experiment with exceptions in Fortran via a simple preprocessing step, by Arjen Markus

[f2f90](https://github.com/btrettel/f2f90): utility to convert FORTRAN 77 fixed source form to Fortran 90 free source form, by Michael Metcalf, Peter A. Rochford, and Ben Trettel

[fdoc](https://github.com/jacobwilliams/fdoc): documentation generator for modern Fortran, by Jacob Williams. It reads the same project files and doc comments as [FORD](https://github.com/Fortran-FOSS-Programmers/ford), so it can take over from FORD on an existing project without changing the code, and it is much faster.

[ffixed2free](https://github.com/MeteoSwiss/ffixed2free): converts FORTRAN fixed-format source code (FORTRAN 77 style) to free-format source code (Fortran 90 style), by Pirmin Kaufmann and Martin Schraner. Ffixed2free does not require the fixed-format code to be restricted to the FORTRAN 77 standard.

[fformat](https://github.com/jacobwilliams/fformat): formatter for free-form Fortran, by Jacob Williams. It re-indents code (statements by nesting depth, continuation lines by alignment with brackets, assignments, only: and ::, comment lines like the code around them), adjusts the blanks around operators, splits code lines that are too long, and can change the letter case of keywords and operators and the spelling of relational operators.

[flavanaly](https://github.com/degawa/flavanaly): wrapper for [Fortran-stdlib logger](https://stdlib.fortran-lang.org/page/specs/stdlib_logger.html) that enhances log messages with purpose classification and message categorization, by Tomohiro Degawa

[Flint](https://github.com/marshallward/flint): command-line tool for exploring and maintaining source code, by Marshall Ward et al. One can use it to find where a name appears, see how a module is organized, review formatting changes, or generate reference pages from source comments.

[format-fortran](https://github.com/jmriff/format-fortran): lightweight pretty-printer (indenter) for free-form Fortran source code, by J. Riff

[fortcache](https://github.com/lazy-fortran/fortcache): compiler cache for Fortran, by Christopher Albert. It wraps a gfortran compilation, keys it by the compiler, the arguments, the (preprocessed) source, its include files and the module files it uses, and restores the stored object and module files when nothing changed.

[fortran2018-conditional-memory](https://github.com/kevinmatthes/fortran2018-conditional-memory): library for the conditional allocation and deallocation of allocatable objects of Fortran intrinsic types, by Kevin Matthes 

[Fortran Debug Utilities](https://github.com/plevold/fortran-debug-utils): collection of some utilities useful for debugging code, by Pål Levold

[fortran-git](https://github.com/interkosmos/fortran-git): Fortran 2008 ISO C binding interfaces to [libgit2](https://github.com/libgit2/libgit2), by interkosmos

[fortran-logger](https://github.com/tkdhss111/fortran-logger): simple multi-threaded logger for Fortran, with ANSI coloring on terminal {Fatal, Error, Warn, Debug, Info} and email capability with "sendmail" argument, by Hisashi Takeda

[Fortran-RefCount](https://github.com/LadaF/Fortran-RefCount): simple reference counting for Fortran

[fortsym](https://github.com/lazy-fortran/fortsym): computer algebra for Fortran: derive expressions symbolically, generate Fortran and CUDA kernels from them, and check generated or hand-written code against the symbolic definition, all inside the normal build and test run, by Christopher Albert

[fpm-deps](https://github.com/ivan-pi/fpm-deps): generates dependency graphs of Fortran packages, by Ivan Pribec

[fpm-gdb](https://github.com/urbanjost/fpm-gdb): plugin for FPM that runs gdb in vim on Linux, by urbanjost

[fpm-makefile](https://github.com/urbanjost/fpm-makefile): fpm plugin that resolves a project's dependency graph and generates a standalone, portable GNU Makefile, by urbanjost

[fpm-modules](https://github.com/davidpfister/fpm-modules): FPM module to generate module dependency charts, by David Pfister

[fpm-search](https://github.com/urbanjost/fpm-search): finds information about registered fpm (Fortran Package Manager) packages, by urbanjost

[fpm-watch](https://github.com/gha3mi/fpm-watch): plugin for the Fortran Package Manager that automatically rebuilds, tests or runs a project whenever relevant source files change, by Seyed Ali Ghasemi. It supports dependency awareness, low CPU idle mode and automatic restart capability.

[fpx.f](https://github.com/davidpfister/fpx.f): simple, embeddable, open-source preprocessor written in modern Fortran, by David Pfister. It is mostly compliant to a C preprocessor, fine-tuned for the specificity of the Fortran language.

[libfde](https://github.com/Zorkator/libfde): Fortran Development Extensions (library), by Zorkator

[m_err2](https://github.com/mgoonde/m_err2): independent error-storing and reporting type, using the __FILE__ and __LINE__ macros of the C-preprocessor, by Miha Gunde

[mk-fdeps](https://github.com/lsmenicucci/mk-fdeps): extracts dependencies between Fortran program units across multiple free format source files and generates corresponding Make recipes, by Lucas Menicucci. Preprocessing and submodules are supported.

[prep](https://github.com/urbanjost/prep): streamlined pre-processor primarily designed for use with Fortran, by urbanjost. It does not support procedural macros but does support variable substitution and reusable free-format text blocks which allows for basic templating as well as easy construction of multi-line CHARACTER variables; and is quite capable of supporting traditional conditional compilation.

[progress-bar](https://github.com/zoziha/progress-bar): simple progress bar module that is typically used to display the time integration process, by zoziha

[progRESS+repORT (progrep}](https://github.com/SomajitDey/progrep): utility to show live progress, status and stats of a running simulation or any compute job that executes a given number of iterations, by SomajitDey. Progrep can report for both serial (single-core) and parallel (multi-core/multi-node - e.g. OpenMP/MPI) jobs.

[ps2-fortran](https://github.com/cabra-lat/ps2-fortran): bare-metal port of GNU libgfortran (GCC 15.2.0, `mips64r5900el-ps2-elf-gfortran`) targeting the Sony PlayStation 2 Emotion Engine (MIPS R5900 N32 ABI) and `ps2dev/ps2sdk`, verified end-to-end on real PlayStation 2 hardware over `ps2link`, by cabra.su

[symengine.f90](https://github.com/symengine/symengine.f90): Fortran wrappers by Rikard Nordgren and Ondřej Čertík of SymEngine, a fast symbolic manipulation library, written in C++

[to_f90](https://github.com/jbdv-no/to_f90): Alan Miller's tool for converting Fortran 77 code to free-form Fortran 90 code, from jbdv-no

[uf90](https://github.com/nnardoto/uf90): translates Unicode mathematical notation into standard Fortran, by Nathanael Nardoto Batista. It supports Greek letters, calculus prefixes, numeric subscripts, alphanumeric subscripts, and superscripts. 

[urclfortran](https://github.com/Verlio-H/urclfortran): work-in-progress Fortran compiler written in modern fortran, currently targeting 16 bit URCL, by Verlio-H. Also [urcl-ld](https://github.com/Verlio-H/urcl-ld) to link URCL files.

[version-f](https://github.com/minhqdao/version-f): implementation of [Semantic Versioning 2.0.0](https://semver.org/) by Minh Dao that aims to be a user-friendly tool for handling versions in Fortran projects.

## Compiler Tests
[AdHoc](https://github.com/rouson/bug-reports): archives ad hoc tests for modern Fortran compilers used by Sourcery Institute, Sourcery, Inc., their collaborators, sponsors, and clients. These tests emphasize support for the Fortran 2003 and 2008 standards along with features proposed for Fortran 2015 in technical specification TS 29113 Further Interoperability with C and the draft technical specification TS 18508 Additional Parallel Features in Fortran.

[chk-fortran-features](https://github.com/arjenmarkus/chk-fortran-features): collection of small programs to check if a compiler support particular language features and extensions and to to test run-time behavior, by Arjen Markus

[compiler-bugs](https://github.com/btrettel/compiler-bugs): bug reports for Fortran compilers made by Ben Trettel

[compiler-test-suite](https://github.com/fujitsu/compiler-test-suite): test suite for C/C++/Fortran compilers developed by Fujitsu

[FCVS_95](https://github.com/gklimowicz/FCVS_95): modified version of NIST F77 validation suite, updated for Fortran 95. The original is [FCVS](https://github.com/gklimowicz/FCVS).

[fortran-bugs](https://github.com/JorgeG94/fortran-bugs): minimal reproducers for compiler bugs, one directory each, with a Makefile and a README.md per case, by Jorge Luis Gálvez Vallejo

[fortran-compiler-tests](https://github.com/nncarlson/fortran-compiler-tests): collection of Fortran compiler bug examples and tests, by nncarlson

[fortran-compiler-tests](https://github.com/imciner2/fortran-compiler-tests): various tests files/scripts to compare how different Fortran compilers implement features or warnings, by Ian McInerney

[fortran_conformance_tests](https://github.com/certik/fortran_conformance_tests): conformance tests for the Fortran standard, by Ondřej Čertík

[fortran_oo](https://github.com/pletzer/fortran_oo): tests compiler support of object-oriented programming features, by Alex Pletzer and Wolfgang Hayek

[Fortran Tests](https://github.com/lanl/fortran-tests): set of tests for Modern Fortran, by Galen M. Shipman

[fortran_unitialised_vars](https://github.com/MartinDix/fortran_unitialised_vars): simple subroutines that check the ability of gfortran, ifort, and ifx to to detect uninitialized variables, by Martin Dix

[fortran-wringer-tests](https://github.com/klausler/fortran-wringer-tests): collection of non-portable Fortran usage, standard-conformant or otherwise, by Peter Klausler, accumulated during the development of the f18 Fortran compiler (also known as "LLVM Flang")

[gfortran-testsuite](https://github.com/lazy-fortran/gfortran-testsuite): GNU Fortran (gfortran) test suite from GCC, enabling testing of any gfortran-compatible compiler without building GCC, by Christopher Albert

[infnan](https://github.com/zaikunzhang/infnan): functions for checking Inf/NaN, Zaikun Zhang. They should work even if the compilers are invoked with aggressive optimization flags such as `gfortran -Ofast`.

[lfortran](https://github.com/lfortran/lfortran): integration tests of the LFortran compiler, by Ondřej Čertík et al., are [here](https://github.com/lfortran/lfortran/tree/48c6778773c167bd5396f3508e30062c7d167074/integration_tests)

[llvm-test-suite](https://github.com/llvm/llvm-test-suite/): LLVM test-suite repository

[reproducers](https://github.com/HPC-Bugs/reproducers): place to submit information necessary for reproducing bugs encountered at HPC centers, by Brad Richardson and Katherine Rasmussen. The intent is that in concert with submitting a bug report to a vendor or open source project the information is also submitted here so that other HPC centers can confirm the bug, and point users to the information.

[test_compiler](https://github.com/zaikunzhang/test_compiler): tests the applicability of Fortran compilers in a project that develops optimization solvers, by Zhang Zaikun

## Computational Chemistry
[Aerosol Inorganic-Organic Mixtures Functional groups Activity Coefficients (AIOMFAC)](https://github.com/andizuend/AIOMFAC): thermodynamic group-contribution model to describe non-ideal mixing in liquid solutions

[BayesApp](https://github.com/Niels-Bohr-Institute-XNS-StructBiophys/BayesApp): calculates the pair distance distribution function, p(r), from a SAXS/SANS dataset by a Bayesian indirect Fourier transformation (BIFT) algorithm, by Steen Hansen

[Cassandra](https://github.com/MaginnGroup/Cassandra): Monte Carlo package developed in the Maginn group at the University of Notre Dame to perform atomistic simulations of molecules composed of rings, chains, or both. Cassandra is suited to compute the thermodynamic properties of fluids and phase equilibria.

[CDMSreader](https://github.com/banana-bred/CDMSreader): reads molecular transition data from the Cologne Database for Molecular Spectroscopy (CDMS) catalogue to determine the radiative lifetimes of the various states involved in the transitions, by banana-bred

[Chemical Graph Theory Library (chemGTlib)](https://github.com/edugirao/chemGTlib): aims to support the study of periodic and finite networks using graph-theory tools, by Eduardo Girao. Its development was motivated by the study of molecular systems, and it comprises tools for basic tasks and more elaborate problems such as searching and listing all perfect matching configurations for a general graph; cycle search; and finding alternating cycles in perfect matching configurations.

[chemfiles.f03](https://github.com/chemfiles/chemfiles.f03): Fortran 2003 binding to the [chemfiles](https://github.com/chemfiles/chemfiles) library, by Guillaume Fraux et al.

[Chemical Mechanism Integrator (Cminor)](https://github.com/rug-l/Cminor): package for the computational simulation of skeletal and detailed chemical kinetic systems derived from atmospheric and combustion chemistry, by Levin Rug and Willi Schimmel

[Chemistry discovery engine (CDE)](https://github.com/ScottHabershon/cde): implements several different calculation types associated with chemical reaction-path analysis, by Joe Gilkes and Scott Habershon

[chempeslib](https://github.com/rmeanapa/chempeslib): library of 561 callable potential energy surfaces and diabatic potential energy matrices across 159 systems, with standalone export and numerical regression testing, by Rubén Meana-Pañeda et al.

[chempotpy](https://github.com/shuyinan/chempotpy): Python library for analytic representation of single-state and multi-state potential energy surfaces and couplings that generates Fortran subroutines. An associated paper is [ChemPotPy: A Python Library for Analytic Representations of Potential Energy Surfaces and Diabatic Potential Energy Matrices](https://pubs.acs.org/doi/10.1021/acs.jpca.3c05899), by Yinan Shu et al., Journal of Physical Chemistry A (2023).

[ciaaw](https://github.com/MilanSkocic/ciaaw): library providing the standard and abridged atomic weights, the isotopic abundance and the isotopes' standard atomic weights, by Milan Skocic. It also provides a API for the C language.

[ClassyMC](https://github.com/mrnucleation/ClassyMC): General Purpose Object Oriented Molecular Monte Carlo code. Classy is designed to be used for Metropolis Monte Carlo and other similar sampling methods in molecular simulations.

[CoarseAIR](https://github.com/simoneventuri/CoarseAIR): Fortran 2008 Code for State-to-State and Coarse-Grained Quasi-Classical Trajectory (QCT) Method. Reference: S Venturi - "Machine Learning and Uncertainty Quantification Framework for Predictive Ab Initio Hypersonics" - Ph.D. Thesis, University of Illinois at Urbana-Champaign (2021)

[cofimaker](https://github.com/skoerbel/cofimaker): command-line tool for manipulating atomic coordinate files, by skoerbel

[crest](https://github.com/grimme-lab/crest): Conformer-Rotamer Ensemble Sampling Tool based on the xtb Semiempirical Extended Tight-Binding Program Package, from grimme-lab

[critic2](https://github.com/aoterodelaroza/critic2): manipulation and analysis of structural and chemical information in molecules and periodic solids, by aoterodelaroza et al.

[Donostia Natural Orbital Functional Software (DoNOFsw)](https://github.com/DoNOF/DoNOFsw): performs computational chemistry calculations based on the Natural Orbital Functional Theory (NOFT), including PNOF5, PNOF6 and PNOF7. Correlation corrections after PNOF calculations can be estimated by second order perturbation theories.

[DSAS](https://github.com/fuxingke0601/DSAS): uses the modified phase-retrieval algorithm to determine the anomalous scattering substructure, by Fu Xingke et al. There is an automated parameters setting method that can automatically solve the optimal algorithm parameters for different SAD data sets

[duo](https://github.com/Trovemaster/Duo): diatomic code for solving a fully coupled rovibronic Schroedinger equation, by Trovemaster

[Dynemol](https://github.com/lgcrego/Dynemol): tools for studying Dynamics of Electrons in Molecules, by Luis G. C. Rego and albertotrj

[ecx](https://github.com/MilanSkocic/ecx): library providing formulas for electrochemistry with a C API, by Milan Skocic

[EMsoft](https://github.com/EMsoft-org/EMsoft): computation and visualization of scanning electron microscopy diffraction patterns, notably EBSD, ECP, TKD, and EKP, by Marc de Graef et al. In addition, there are programs for TEM defect image contrast, CBED, PED, Laue x-ray diffraction, and a new series of programs for computational polarized light microscopy. [EMsoftOO](https://github.com/EMsoft-org/EMsoftOO) is an object-oriented version under development in Fortran 2018.

[Equilibrate](https://github.com/Nicholaswogan/Equilibrate): chemical equilibrium solver by Nick Wogan which is based on [EasyChem](https://gitlab.com/EliseLei/easychem), which itself is a clone of the NASA CEA tool (described in [Gordon and McBride 1994](https://ntrs.nasa.gov/api/citations/19950013764/downloads/19950013764.pdf))

[ewald-summation](https://github.com/Jonas-Finkler/ewald-summation): efficient and easy-to-use implementation of the Ewald summation method, by Jonas-Finkler

[fcc_tools](https://github.com/jcerezochem/fcc_tools): tools by Javier Cerezo to facilitate input generation and analysis of [FCclasses](http://www.iccom.cnr.it/en/fcclasses/), a code that computes vibronic spectra and nonradiative rates based on the harmonic approximation

[Flexible Atomic Code (fac)](https://github.com/flexible-atomic-code/fac): software package for the calculation of various atomic processes, by Ming Feng Gu

[fenvelopes](https://github.com/ipqa-research/fenvelopes): calculate phases boundaries of multicomponent systems using Equations of State, currently supporting PT envelopes and PX envelopes with partial three-phase-behaviour, by Federico E. Benelli

[Fermi-orbital descriptor Monte-Carlo (fodMC)](https://github.com/pyflosic/fodMC): generator for Fermi-orbital descriptor (FOD) positions
to be used in the Fermi-Löwdin orbital self-interaction correction (FLO-SIC) method, described in paper [Interpretation and automatic generation of Fermi-orbital descriptors](https://onlinelibrary.wiley.com/doi/full/10.1002/jcc.26062), S. Schwalbe, K. Trepte, et al., Journal of Computational Chemistry, vol. 40, pp. 2843-2857, 2019    
[FREZCHEM](https://github.com/MarcNeveu/frezchem): includes chloride, bromide, perchlorate, nitrate, sulfate, and bicarbonate-carbonate salts, strong acid chemistry, ferrous and ferric iron chemistry, aluminum and silicon chemistries, ammonia and ammonium chemistries, methane, ethane, and propane chemistries, and gas hydrate chemistry, by Giles Marion. This version includes both temperature and pressure dependencies.

[forsus](https://github.com/ipqa-research/forsus): provides a simple API to read json files containing pure component information, which can be used in other projects, by José Antonio Scilipoti

[freemol](https://github.com/mariotti/freemol): framework for computational chemistry, containing the programs <b>adfrom</b>, a code to work with ADF (Amsterdam Density Functional), <b>ch4sym2cart</b> to convert coordinates from symmetric to Cartesian for CH4 (Methane)-like molecules, <b>CSMG</b> to compute the CSM "Continuous Symmetry Measure" of weighted point objects using Gaussian functions, <b>fit1Dpol</b> to fit 1-D functions, and <b>XY4Coord</b> and <b>XY4PolySphere</b> for coordinate transformations, by Fabio Mariotti

[gibbs2](https://github.com/aoterodelaroza/gibbs2): calculates pressure and temperature dependent thermodynamic properties of solids from ab initio results, by aoterodelaroza

[GWMlib](https://github.com/dmr-dj/GWMlib): Generic Water isotope Modelling Library, by Didier M. Roche

[Hess](https://github.com/Entroforce/Hess): platform for computational chemistry, providing functionality for empirical molecular docking, by Rafael Temirgaliev
and Dmitry Pavlov. It uses BFGS for local optimization and two different forms of Monte Carlo method for global optimization. 

[HFB](https://github.com/knappf/HFB): Hartree-Fock-Bogolyubov code for (hyper)nuclear structure calculations (version by P. Vesely)

[hibridon](https://github.com/hibridon/hibridon): solves the close-coupled equations which occur in the quantum treatment of inelastic atomic and molecular collisions. Gas-phase scattering, photodissociation, collisions of atoms and/or molecules with flat surfaces, and bound states of weakly-bound complexes can be treated.

[HICOLM: Multi-Methods for Molecules and Condensed Systems](https://github.com/flavianowilliams/HICOLM): molecular modelling of condensed systems. Reference: F. W. Fernandes, HICOLM: High-Performance Platform of Physical Simulations by Using Low Computational Cost Methods. doi: 10.22456/2175-2745.92486.

[International Association for the Properties of Water and Steam (iapws)](https://github.com/MilanSkocic/iapws): library providing the formulas for computing light and heavy water properties, by Milan Skocic, with interfaces to C and (in [pyiapws](https://github.com/MilanSkocic/pyiapws)) Python

[kanon](https://github.com/aslozada/kanon): program to compute chirality indices and assess molecular symmetry, by Asdrubal Lozada-Blanco

[Kinetic Monte Carlo of Systems (kmcos)](https://github.com/kmcos/kmcos): lattice based kinetic Monte Carlo with a Python front-end and Fortran back-end, by Max Hoffmann et al.

[Kinetic PreProcessor (KPP)](https://github.com/KineticPreProcessor/KPP): tool that assists the computer simulation of chemical kinetic systems, by Adrian Sandu et al. Also [KPP-AR-boxmodel](https://github.com/KineticPreProcessor/KPP-AR-boxmodel), a box-model for a KPP-generated chemistry mechanism using the auto-reduce feature to speed up computation

[linemake](https://github.com/vmplacco/linemake): atomic and molecular line list generator, by Chris Sneden et al. Rather than a replacement for a number of well-established atomic and molecular spectral databases, linemake aims to be a lightweight, easy-to-use tool to generate formatted and curated lists suitable for spectral synthesis work.

[local_dielectric_saturation](https://github.com/janneforsman/local_dielectric_saturation): Metropolis Monte-Carlo program to study local dielectric saturation in Restricted Primitive Model electrolytes, by David Ribar and janneforsman. Also [modified_widom](https://github.com/janneforsman/modified_widom) to study the structure and thermodynamics of ionic fluids

[M-ANEOS](https://github.com/isale-code/M-ANEOS): program for the construction of thermodynamic equations of state, which extends the ANEOS computer code developed at Sandia National Laboratories, by S. L. Thompson et al.

[mobbrmsd](https://github.com/yymmt742/mobbrmsd): molecular-oriented branch-and-bound for Root Mean Squared Deviation (RMSD), one of the most common metrics for comparing the similarity of three-dimensional chemical structures, by yymmt742

[MobCal-MPI](https://github.com/HopkinsLaboratory/MobCal-MPI): parallelization of the commonly used MobCal suite to calculate ion mobilities and collision cross sections, by Christian Ieritano and Scott Hopkins

[Modular computation tool chain library (mctc-lib)](https://github.com/grimme-lab/mctc-lib): common tool chain to use molecular structure data in various applications, from grimme-lab. This library provides a unified way to perform operations on molecular structure data, like reading and writing to common geometry file formats.

[MolAlignLib](https://github.com/qcuaeh/molalignlib): Fortran and Python library based on random rotations and quasi-local RMSD minimizations to align rigid molecules and clusters. Associated paper: M. Vasquez-Perez, L. A. Zarate-Hernandez, C. Z. Gomez-Castro, U. A. Nolasco-Hernandez. [A Practical Algorithm to Solve the Near-Congruence Problem for Rigid Molecules and Clusters](https://pubs.acs.org/doi/10.1021/acs.jcim.2c01187), Journal of Chemical Information and Modeling (2023)

[molecular-tools](https://github.com/jcerezochem/molecular-tools): modules that undertake a number of basic molecular modelling / computational chemistry analysis and manipulations, such as structure file reading and writing (including pdb, gro, g96, xyz), and parsing output files from programs as Gaussian (fchk and log) and Molpro retrieving informations such as geometry, frequencies, normal modes, Hessian, Gradient, molecular orbital coefficients, etc., by Javier Cerezo

[multimash](https://github.com/jruneson/multimash): Multi-state Mapping Approach to Surface Hopping, by jruneson

[multiple-layered dynamics perturbation analysis (mdpa)](https://github.com/mingdengming/mdpa): calculates the regions where ligands tend to bind to a given protein structure, by Dengming Ming.

[mstore](https://github.com/grimme-lab/mstore): molecular structure store for testing, from grimme-lab

[multi-crystal indexing data processing suite in macromolecular crystallography (MCDPS)](https://github.com/gengzhi-ihep/multi-lattice-indexing): associated with paper Zhou, Q., Gao, Z.Q., Dong, Z., Jiang, Y.M., She,Z., Geng, Z.& Dong, Y.H.(2021). [A reference-based multi-lattice indexing method integrating prior information correction and iterative refinement in protein crystallography](https://scripts.iucr.org/cgi-bin/paper?S2053273321003521). Acta Cryst. A77

[Non-Adiabatic Transfer Rates Calculations (NATRC)](https://github.com/Arthur140/NATRC): calculates non-adiabatic transition rates between two states in molecules, by  Arthur I. Martynov and Alexander S. Belov. Calculations are carried out based on the classical and modified Bixon-Jortner-Plotnikov models.

[nemo_eos](https://github.com/gnurser/nemo_eos): Fortran versions of equation of state of seawater as used by [NEMO](https://github.com/NEMO-ocean), wrapped in Python, by George Nurser

[numsa](https://github.com/grimme-lab/numsa): solvent accessible surface area calculation, from grimme-lab

[pbepack](https://github.com/HugoMVale/pbepack): package to solve population balance equations for particulate processes, associated with the paper [Solution of the Population Balance Equation for Two-Component Aggregation by an Extended Fixed Pivot Technique](https://pubs.acs.org/doi/10.1021/ie050179s), by Hugo M. Vale and Timothy F. McKenna, Industrial & Engineering Chemistry Research (2005)

[PICLas](https://github.com/piclas-framework/piclas): parallel, three-dimensional PIC-DSMC solver developed cooperatively by the Institute of Space Systems, Institute of Aerodynamics and Gas Dynamics at the University of Stuttgart and the spin-off boltzplatz. PICLas is a flexible particle-based plasma simulation suite.

[PGLWrapper](https://github.com/PGLadmin/PGLWrapper): code for Chapters 6-9 of [The Properties of Gases and Liquids, 6th ed.](https://www.mhprofessional.com/the-properties-of-gases-and-liquids-sixth-edition-9781260116342-usa), by J. Richard Elliott et al., focusing on equations of state (EOSs) to correlate and predict thermodynamic properties of pure compounds and mixtures

[pmflib](https://github.com/kulhanek/pmflib): toolkit for Free Energy Calculations, by kulhanek

[postg](https://github.com/aoterodelaroza/postg): calculates the dispersion energy and related quantities in gas-phase systems using the exchange-hole dipole moment (XDM) model. An associated paper is [Non-covalent interactions and thermochemistry using XDM-corrected hybrid and range-separated hybrid density functionals](https://pubs.aip.org/aip/jcp/article-abstract/138/20/204109/566187/Non-covalent-interactions-and-thermochemistry), by A. Otero-de-la-Roza and Erin R. Johnson, Journal of Chemical Physics (2013).

[pydock3](https://github.com/docking-org/pydock3): Python package wrapping the [DOCK](https://dock.compbio.ucsf.edu/Overview_of_DOCK/index.htm) Fortran program that provides tools to help standardize and automate the computational methods employed in molecular docking. Docking is the identification of the low-energy binding modes of a small molecule, or ligand, within the active site of a macromolecule, or receptor, whose structure is known.

[Python-Fortran-Fluids (PyForFluids)](https://github.com/fedebenelli/PyForFluids): Python package focused in the calculation of Fluid properties based on Equations of State (EoS), by Federico E. Benelli et al. It provides a simple interface to work from Python but also exploits the high performance Fortran code for the more heavy calculations.

[RocketCEA](https://github.com/sonofeft/RocketCEA): Python wrapper for the the NASA Fortran [Chemical Equilibrium with Applications](https://www1.grc.nasa.gov/research-and-engineering/ceaweb/) (CEA) code, which calculates chemical equilibrium compositions and properties of complex mixtures. Applications include assigned thermodynamic states, theoretical rocket performance, Chapman-Jouguet detonations, and shock-tube parameters for incident and reflected shocks.

[QCxMS](https://github.com/qcxms/QCxMS): quantum chemical (QC) based program that enables users to calculate mass spectra (MS) using Born-Oppenheimer Molecular Dynamics (MD), by Jeroen Koopman and Sebastian Ehlert. It is the successor of the QCEIMS program, in which the EI part is exchanged to x (x=EI, CID) to account for the greater general applicability of the program. [Plot Mass Spectra (PlotMS)](https://github.com/qcxms/PlotMS) is an associated plotting program.

[QMC=Chem](https://github.com/TREX-CoE/qmcchem2): Reference: [Quantum Monte Carlo for large chemical systems: Implementing efficient strategies for petascale platforms and beyond](https://onlinelibrary.wiley.com/doi/10.1002/jcc.23216), by Anthony Scemama , Michel Caffarel, Emmanuel Osere.t and William Jalby (2013), Journal of Computational Chemistry, 34:11(938--951)

[rate](https://github.com/acooksy/rate): code for fitting and predicting chemical kinetic data, by Andrew L. Cooksy

[Reference Interaction-Site Model integrated Calculator (RISMiCal)](https://github.com/rismical-dev/rismical): code associated with paper [The Reference Interaction Site Model Integrated Calculator (RISMiCal) program package for nano- and biomaterials design](https://iopscience.iop.org/article/10.1088/1757-899X/773/1/012062), by N. Yoshida, <i>IOP Conf. Series: Materials Science and Engineerging</i> (2020)

[SPECIAL_BLEND](https://github.com/akira-harada/SPECIAL_BLEND): Supernova Parameter Estimation Code based on Insight on Analytic Late-time Burst Light-curve at Earth Neutrino Detector, by Akira Harada

[string-amber](https://github.com/kzinovjev/string-amber): adaptive string method implementation in [sander](https://ambermd.org/AmberTools.php) (AmberTools 22.3). Associated paper: [Adaptive Finite Temperature String Method in Collective Variables](https://pubs.acs.org/doi/10.1021/acs.jpca.7b10842), by Kirill Zinovjev and Iñaki Tuñón, J. Phys. Chem. A 2017, 121, 51, 9764–9772 (2017).

[structure analysis on the command line (struca)](https://github.com/hokru/struca): simple tool to help compare structures and compute trajectory data on the command line, by Holger Kruse

[Surface Assessment via Grid Evaluation (SuAVE)](https://github.com/SuAVE-Software/source_v2.0): accounts for the effect of curvature in the calculations of structural properties of chemical interfaces regardless of the chemical composition, asymmetry, and level of atom coarseness, by Denys E. S. Santos et al. It employs differential geometry techniques, enabling the representation of chemical surfaces as fully differentiable.  

[symm](https://github.com/watfros/symm): integration and modification of [VMD](https://www.ks.uiuc.edu/Research/vmd/) and [SYVA](https://www.sciencedirect.com/science/article/abs/pii/S0010465517300310) software to analyze the symmetrical elements and point groups of molecules, as well as to visualize them, associated with the paper [Visualizing Symmetry: A Resource for Chemical Education with VMD and SYVA Programs](https://pubs.acs.org/doi/10.1021/acs.jchemed.4c00530), by Qingyan Zeng and Jinglin Mu, <i>Journal of Chemical Education</i> (2024)

[taurus_vap](https://github.com/project-taurus/taurus_vap): solves the variation after particle-number projection equations for real general Bogoliubov quasi-particle states represented in a spherical harmonic oscillator basis, from project-taurus

[teokem-archeology](https://github.com/mlund/teokem-archeology): Metropolis Monte Carlo simulation of multicomponent electrolyte solutions, by Bo Jönsson et al. Ions are modelled as charged, hard particles using the primitive model of electrolytes.

[THERMOCHIMICA](https://github.com/ORNL-CEES/thermochimica): computational library for chemical thermodynamics. It determines a unique combination of phases and their compositions for a prescribed chemical composition, temperature and pressure, from ORNL-CEES.

[Thermopack](https://github.com/jabirali/thermopack): thermodynamic model library for fluid properties and PVT (pressure-volume-temperature) calculations, from [SINTEF Energy Research](https://www.sintef.no/en/sintef-energy/)

[tinker](https://github.com/TinkerTools/tinker): Tinker molecular modeling software is a complete and general package for molecular mechanics and dynamics, with some special features for biopolymers.

[TROVE](https://github.com/Trovemaster/TROVE): Theoretical ROVibrational Energies: A variational program for accurate nuclear motion calculations, by Trovemaster

[UniMoVib](https://github.com/zorkzou/UniMoVib): unified interface for molecular harmonic vibrational frequency calculations, by zorkzou and smutao

[XIAM-2NQ](https://github.com/SvenHerbers/XIAM-2NQ): spectral fitting code that handles up to two quadrupolar nuclei and 4 internal rotors. An associated paper is [XIAM-NQ: Implementation of exact quadrupole coupling](https://www.sciencedirect.com/science/article/abs/pii/S0022285224000778), by Sven Herbers, 
<i>Journal of Molecular Spectroscopy</i> (2024).

[YA_EoS](https://github.com/fedebenelli/yaeos): thermodynamic equations of state library with both automatic and analytical derivation capabilities, by Federico E. Benelli

## Containers and Generic Programming
[any](https://github.com/degawa/any): user-defined type for mimicking procedures that can return different types, by Tomohiro Degawa

[array_range](https://github.com/degawa/array_range): provides user-defined types array_range{1|2|3}d_type to improve the manipulation of bounds of Fortran arrays, by Tomohiro Degawa

[bitfield](https://github.com/PierUgit/bitfield): implementation of 1D bit array, by PierUgit

[ClassicalDataStructuresF95](https://github.com/truongd8593/ClassicalDataStructuresF95): classical data structures such as the singly linked list and stack, by truongd and Sesshōmaru

[collections](https://github.com/jchristopherson/collections): set of types supporting collections in Fortran, by Jason Christopherson. Currently, the library contains a generic, dynamically sizable list and a generic linked-list type.

[DataFort](https://github.com/rngil/DataFort): dataframes library, providing pandas/polars/dplyr-like functionality for scientific computing and data analysis, by Renee Gil

[DataFrame](https://github.com/Beliavsky/DataFrame): `DataFrame` is a Fortran derived type with indices, columns, and values of type `integer`, `character`, and `real(kind=dp)`, and `Table` is similar but has indices of type `character`, by Beliavsky. With the `DataFrame` and `Table` and associated procedures, it is simple to read CSV files and compute and display associated statistics.

[dict_interop](https://github.com/mgoonde/dict_interop): interoperable dictionary structure, by miha gunde

[enhanced-allocatables](https://github.com/PierUgit/enhanced-allocatables): proposal to extend allocatable arrays to be dynamically reallocatable/resizable, with an implementation that calls C++, by PierUgit

[farena](https://github.com/dacarnazzola/farena): simple Fortran Arena Allocator for Real Arrays, by dacarnazzola. It supports arrays from rank 1-15, and will take either 32-bit or 64-bit integer dimensions for 1D requests.

[fdata](https://github.com/Atlas-Foundation-Org/fdata): handy in-memory netCDF Dataset for 1-D arrays only (making it similar to a pandas DataFrame), by HvK Oklawingu. It is a modernized fork of the original [dataset1d](https://github.com/perrette/dataset1d) project by perrette.

[fll](https://github.com/libm3l/fll): multi-level linked list library with parallel I/O, used in a project described in [Recent Developments in Fun3D and LoCi/CHEM CFD Codes Towards Multiphysics Modeling](https://arc.aiaa.org/doi/10.2514/6.2020-1033), by A. Jirasek and J. Seidel (2020)

[for_fifo_queue](https://github.com/jordan4ibanez/for_fifo_queue): dense linked fifo queue, by jordan4ibanez. It is dense because it allows unlimited polymorphism in the queue without using additional indirection.

[Fortran_competitive_library](https://github.com/osada-yum/Fortran_competitive_library): library for solving [AtCoder](https://atcoder.jp/) problems, implementing a binary indexed tree, hash table, linked list, tuples, and merge and selection sort

[Fortran_Container](https://github.com/zhenkunl/Fortran_Container): Python-like heterogeneous container library (any, list, tuple, dict, set, deque, stack, queue), by Zhenkun Li

[fortran_hash_table](https://github.com/pdebuyl/fortran_hash_table): implements a "<string,string>" hash table based on the [djb2](http://www.cse.yorku.ca/~oz/hash.html) hash function, by Pierre de Buyl

[Fortran Library based on Interfaces and Templates (FLIT)](https://github.com/lanl/flit): generic library providing a number of useful functionalities for computational geophysics and beyond, by Kai Gao. These functionalities include several single/multi-dimensional array manipulation functions/subroutines, flexible parameter reading from textual file or command line arguments, signal and image filtering and processing, integral transforms, interpolation, statistical functions, and so on. 

[Fortran mimetic abstraction language (Formal)](https://github.com/BerkeleyLab/formal): supports research on mimetic software abstractions for tensor calculus by providing
derived types that mimic tensor fields and differential and integral operators for writing tensor expressions, by Damian Rouson and Dan Bonachea

[fortran-table](https://github.com/tkdhss111/fortran-table): pure functions for table manipulation, such as `select`, `filter`, `join`, `insert_or_replace`, `write_csv`, `read_csv`, and conversion of columns to a specified type, by Hisashi Takeda. It provides SQL-like table manipulation, with all data are stored as character variables.

[enumul](https://github.com/degawa/enumul): incomplete typed enumerator emulator for Fortran, by Tomohiro Degawa

[fdict](https://github.com/zerothi/fdict): native Fortran 90 dictionary with hash tables for retaining any data-type in a Python-like dictionary, by Nick Papior

[fhash](https://github.com/LKedward/fhash): hash table with support for generic keys and values, by Laurence Kedward

[ffhash](https://github.com/jannisteunissen/ffhash): generic and fast hash table similar to khash in C, by Jannis Teunissen

[fh_table](https://github.com/dbartilson/fh_table): modern Fortran hash functions and hash tables, by dbartilson

[flinkedlist](https://github.com/sakamoti/flinkedlist): object-oriented library providing an simple linked list, with the ability to sort elements with a user-defined function, apply a user-defined function in each node, and a convenience method to aid print debugging by automatically displaying variables of built-in types and providing a dedicated display function for user-defined types, by Yuichiro Sakamoto

[flist](https://github.com/jacobwilliams/flist): modern Fortran linked lists using unlimited polymorphic derived types, by Jacob Williams

[FMacro](https://github.com/hsnyder/FMacro): template preprocessor for Fortran, by Harris Snyder. Aims to address Fortran's lack of support for generic programming with a simple preprocessor, modeled after some of the language committee's early ideas for a template language feature, to be included in a future Fortran standard.

[fortran-container](https://github.com/dongli/fortran-container): resizable array, hash table, and linked list, by Li Dong et al.

[fortranDF](https://github.com/jaiken17/fortranDF): data frame that can have columns of different types, by Joshua Aiken

[fortran-dictionary](https://github.com/keksipurkki/fortran-dictionary): implementation of a hashmap aka dictionary, by Elias Toivanen

[Fortran Elements Library](https://github.com/gronki/fortran-elements): list, dictionary, shared pointer, and error handler, by Dominik Gronkiewicz

[Fortran Implementation of Abstract Types (FIAT)](https://github.com/Fortran-FOSS-Programmers/FIAT): aims to implement various common data structures in Fortran, by Chris MacMackin and gitter-badger. These will be implemented in a generic manner using a container type. This was originally developed in [PolyCon](https://github.com/cmacmackin/PolyCon) but has since been folded into FIAT, with some improvements.

[Fortran-Linked-List](https://github.com/ChetanKarwa/Fortran-Linked-List): linked list module for stdlib of fortran-lang, by ChetanKarwa

[fortran-list](https://github.com/LadaF/fortran-list): generic list implementation in Fortran 2003, by Vladimír Fuka. Uses unlimited polymorphics or parametric polymorphism.

[Fortran Parameter List (FPL)](https://github.com/victorsndvg/FPL): Fortran 2003 library that can manage the parameters of a program from a single point, by victorsndvg. FPL is an extendible container (dictionary) of <Key, Value> pairs, where the Key is a character string and the Value can be, by the default, of the basic data types.

[Fortran Preprocessor Templates for Dynamic Data Structures (FPT-DDS)](https://github.com/alexispaz/FortranTemplates): implements Fortran templates to create dynamic data structures using preprocessor directives, by Sergio Alexis Paz. A data structure for an arbitrary data type can be easily constructed by defining a few preprocessor variables and including the corresponding files distributed in the include folder.

[Fortran Template Library (FTL)](https://github.com/SCM-NV/ftl): generic containers, versatile algorithms, easy string manipulation, and more, by Robert Rüger and Tomáš Trnka. It is heavily inspired by C++'s standard library, especially the part that is commonly referred to as the Standard Template Library (STL).

[Fortran Template Library (FTL)](https://github.com/ffadrique/FTL): object-oriented implementation of generic containers similar to the C++ STL (Standard Template Library), by Fran Martinez Fadrique. Not all elements present in STL are implemented in FTL, yet the documentation in http://www.cplusplus.com/reference/stl/ can be used as generic conceptual reference.

[fortran_vector](https://github.com/jordan4ibanez/fortran_vector): bindings to c-vector by jordan4ibanez. [C-vector](https://github.com/eteran/c-vector) is a dynamic array implementation in C similar to the one found in standard C++.

[fortran_vector](https://github.com/Euler-37/fortran_vector): derived type for vector of integers, with procedures `init`, `append`, `size`, `pop`, `remove`, `delete`, `unique`, `sort`, `cut`, and `clear`, by Euler-37

[fstack](https://github.com/jake-87/fstack): custom stack type for Fortran 2003 that implements a C-style stack, by jake-87. The advantage of this model is that one can have multiple stacks at any one time, so there is no need to juggle them -- just allocate another one.

[FTObjectLibrary](https://github.com/trixi-framework/FTObjectLibrary): provides a collection of reference counted Fortran 2003 classes to facilitate writing generic object oriented Fortran programs, by David A. Kopriva et al.

[fxarray](https://github.com/openEarthModelling/fxarray): library for labeled multi-dimensional arrays, inspired by [xarray](https://github.com/pydata/xarray), by Fan Zhang. It provides registry-based state management for scientific simulations, with support for NetCDF/HDF5 I/O, parallel computing via MPI, and GPU/parallel kernel dispatch via Kokkos.

[gFTL](https://github.com/Goddard-Fortran-Ecosystem/gFTL): provides a mechanism to easily create robust containers and associated iterators which can be used within Fortran applications, from Goddard-Fortran-Ecosystem. The primary methods are intended to be as close to their C++ STL analogs as possible. Also see [gFTL-shared](https://github.com/Goddard-Fortran-Ecosystem/gFTL-shared)

[grizzly](https://github.com/samharrison7/grizzly): native library for tabular data analysis and manipulation using pandas-, Polars- and Arrow-like dataframes, by Sam Harrison. Supported types are int32, int64, real32, real64, logical and string.

[hashmap_f90](https://github.com/jordan4ibanez/hashmap_f90): bindings to [hashmap.c](https://github.com/tidwall/hashmap.c), by jordan4ibanez

[hashtable](https://github.com/jvdp1/hashtable): hash tables by Jeremie Vandenplas based on the function hashword in [lookup3.c](http://burtleburtle.net/bob/c/lookup3.c) by Bob Jenkins. Five derived types are available, for character, integer, and real scalars, and for integer and real arrays

[integer_set](https://github.com/jordan4ibanez/integer_set): simple unoptimized 32-bit and 64-bit integer sets, by jordan4ibanez

[LinkedList](https://github.com/pedro-ricardo/LinkedList): simple implementation of heterogeneous linked list in a single module, by Pedro Ricardo C. Souza

[LinkedList](https://github.com/degawa/LinkedList): doubly linked list for Fortran 2003, by Tomohiro Degawa. The list is based on object-oriented programming, so the list can treat all types Fortran supports, including integer, real, character and derived types by using the unlimited polymorphism feature.

[list](https://github.com/grofz/list): easy-to-use implementation of Python-like lists, with methods append(), clear(), copy(), count(), extend(), insert(), pop(), remove(), reverse(), sort(), by Zdenek Grof

[M_anything](https://github.com/urbanjost/M_anything): use polymorphism to allow promoting, casting and molding intrinsic types, by urbanjost

[maps](https://github.com/degawa/maps): wrapper by Tomohiro Degawa for [stdlib_hashmaps](https://stdlib.fortran-lang.org/page/specs/stdlib_hashmaps.html) that simplifies adding a key-value mapping and getting the value mapped to a key

[M_flatten](https://github.com/urbanjost/M_flatten): provides a procedure which returns a rank one array pointer which points to a scalar or an array of any shape, by urbanjost. This allows a procedure with an explicit interface to have an argument that is a scalar or multi-dimensioned array as well as a vector passed without having to define a generic interface.

[M_hashkeys](https://github.com/urbanjost/M_hashkeys): collection of hash key generator modules, by urbanjost

[mheap](https://github.com/trifling/mheap): implementation of the heap data structure, by Daniel Peña

[MORTon Indexer (Z-order) Fortran environment (MORTIF)](https://github.com/szaghi/MORTIF): library to encode and decode multidimensional integer indexes into Morton's Z-order, by Stefano Zaghi and Francesco Salvadore

[Multidimensional Array Containers (MAC)](https://github.com/irukoa/MAC): library to create and manipulate arrays of any rank, by Álvaro R. Puente-Uriona, meant to serve as a building block for codes that expand on "rank-agnostic" programming

[multidim_loop_iterator](https://github.com/grofz/multidim_loop_iterator): versatile iterator for multi-dimensional loops with customizable lower bounds, upper bounds, and strides for each dimension, by Zdenek Grof. It simplifies the process of iterating over multi-dimensional arrays by abstracting the complexities of nested loops.

[murmur3f](https://github.com/marshallward/murmur3f): implementation of Murmur3, a non-cryptographic hash function, by Marshall Ward

[parameter-list](https://github.com/nncarlson/parameter-list): library providing a hierarchical, type-safe container of named values for passing configuration options and structured input data between software components, by Neil Carlson. Parameter lists can be nested to mirror the structure of an application.

[PolyCon](https://github.com/cmacmackin/PolyCon): abstract container derived type which can be used as a sort of unlimited polymorphic entity whose contents are retrievable with type-guards, by Chris MacMackin. Different subclasses are created in order to hold different data-types.

[repot](https://github.com/degawa/repot): abstract data types designed for the repository pattern for reading configuration files in Fortran, by Tomohiro Degawa. The repository pattern is a design pattern that makes an object persistent in a repository and reconstructs it from the repository. [Repot_examples](https://github.com/degawa/repot_examples) has practical usage examples.

[qContainers](https://github.com/darmar-lt/qcontainers): container library for Fortran language. It enables one to store any internal Fortran data type and any derived data type to the container. It implements containers for key/value pairs: tree table and hash table, and containers for objects: list and vector.

[quadtree-fortran](https://github.com/gidonbauer/quadtree-fortran): quadtree implementation by Gidon Bauer

[rearrayfx](https://github.com/aradi/rearrayfx): demonstrates a reallocatable array structure with overprovision at re-allocation in order to decrease the number of reallocations, by Bálint Aradi

[slinked-list](https://github.com/zoziha/slinked-list): simple generic singly linked list module for in-memory storage of small amounts of data, by zoziha

[smart-pointers](https://github.com/sourceryinstitute/smart-pointers): tracks references to program resources and automates the freeing of those resources if and only if the reference count drops to zero, by Damian Rouson et al. Most commonly, the reference is a pointer and the resource is memory.

[Traits-for-Fortran](https://github.com/difference-scheme/Traits-for-Fortran): A traits system for Fortran is described, by Konstantinos Kifonidis et al. Its aim is to endow the language with state-of-the-art capabilities for both compile-time and run-time polymorphism, that are similar to those of the Swift, Rust, Go, or Carbon languages.

[unlimited_polymorphic_lists_f2008](https://github.com/paulovcmedeiros/unlimited_polymorphic_lists_f2008): doubly-linked lists for unlimited polymorphic objects, by Paulo V. C. Medeiros

[VectorClass](https://github.com/thchang/VectorClass): Fortran 2003 dynamic memory array that functions similarly (but not identically) to the C++ Vector class, by Tyler Chang

[Yet Another Fortran Tree (yaftree)](https://github.com/gronki/yaftree): single-module lightweight implementation of a dictionary (key--value pairs) and set (only keys), by Dominik Gronkiewicz. Some features, such as interface for popular data types (INTEGER, CHARACTER etc) are intentionally omitted to keep the size down to the minimum.

## Computational Fluid Dynamics
[2DEulerSolver](https://github.com/FrostyNip/2DEulerSolver): numerically solve the Euler equations over a channel with a bump using Jameson scheme finite volume analysis, by FrostyNip

[2DHydro](https://github.com/sudarshanphy/2DHydro): solve 2D Euler equations for simple systems and create videos of the simulations with Python, by Sudarshan Neopane. [Wave_2D_MPI_HDF5](https://github.com/sudarshanphy/Wave_2D_MPI_HDF5) solves the wave equation with a source term in 2D, using the finite difference method in parallel, with output written in hdf5 format.

[4A2_CFD](https://github.com/fancliff/4A2_CFD): codes for a course in computational fluid dynamics, by Freddie Ancliff

[adflow](https://github.com/mdolab/adflow): flow solver developed by the MDO Lab at the University of Michigan. It solves the compressible Euler, laminar Navier–Stokes and Reynolds-averaged Navier–Stokes equations using structured multi-block and overset meshes.

[Advanced Finite Difference flow solver with Multiple Resolution and Phase-Field implementations (AFiD-MuRPhFi)](https://github.com/chowland/AFiD-MuRPhFi): highly parallel application for simulating canonical flows in a channel domain, by Chris Howland

[AerOpt](https://github.com/DrBenEvans/AerOpt): aerodynamic optimisation code based on control node parameterisation, by Ben Evans et al.

[afivo-streamer](https://github.com/MD-CWI/afivo-streamer): code for fluid simulations of streamer discharges, from Multiscale Dynamics - CWI. It is based on the [afivo](https://github.com/MD-CWI/afivo) framework, which provides adaptive mesh refinement (AMR) and a multigrid solver for Poisson's equation.

[AMR-LBM-OpenMP-2D](https://github.com/AbbasHub/AMR-LBM-OpenMP-2D): Adaptive Mesh Refinement (AMR) technique utilized with the Lattice-Boltzmann Method (LBM) for numerical simulation of multiphase flows, by AbbasHub. OpenMP is used for parallelization of the code on share-memory machines.

[asimov-ccs](https://github.com/asimovpp/asimov-ccs): CFD and combustion code designed to scale to large numbers of cores. It follows a "separation of concerns' design that separates interfaces from implementations, and physics from parallelisation.

[astr](https://github.com/astr-code/astr): high-order finite-difference flow solver for compressible turbulence research, by Jian Fang et al.

[BGK2D_GPU](https://github.com/gamati01/BGK2D_GPU): 2D CFD Lattice Boltzmann Method code developed to 1) give an efficient implementation of LBM 2) Exploit mulithreading 3) Assess performance using (different) GPUs, by Giorgio Amati. Also [BGK3D_GPU](https://github.com/gamati01/BGK3D_GPU).

[Broadcast](https://github.com/onera/Broadcast): discretises the compressible Navier-Stokes equations and then extracts the linearised N-derivative operators through Algorithmic Differentiation (AD), providing a toolbox for laminar flow dynamics. Associated paper: [BROADCAST: A high-order compressible CFD toolbox for stability and sensitivity using Algorithmic Differentiation](https://www.sciencedirect.com/science/article/abs/pii/S0010465522002764), by Arthur Poulain et al., Computer Physics Communications, Volume 283, 2023, 108557. 

[C81-Interface](https://github.com/cibinjoseph/C81-Interface): parses and creates C81 formatted airfoil tables, by Cibin Joseph

[Canonical Large-Eddy Simulation (CaLES)](https://github.com/soaringxmc/CaLES): GPU-accelerated finite-difference solver designed for large-eddy simulations (LES) of incompressible wall-bounded flows in massively parallel environments, built upon the existing direct numerical simulation (DNS) solver CaNS, by Pedro Costa et al.

[CaNS](https://github.com/CaNS-World/CaNS): fast, massively-parallel direct numerical simulations (DNS) of canonical flows, by p-costa and nscapin. Also [CaNS-Fizzy](https://github.com/CaNS-World/CaNS-Fizzy) for fast, massively-parallel simulations of two-phase flows with heat transfer

[cemfDEM](https://github.com/hamidrezanorouzi/cemfDEM): code corresponding to the book [Coupled CFD-DEM Modeling: Formulation, Implementation and Application to Multiphase Flows](https://www.wiley.com/en-us/Coupled+CFD+DEM+Modeling%3A+Formulation%2C+Implementation+and+Application+to+Multiphase+Flows-p-9781119005292) by Hamid Reza Norouzi et al.

[CFD](https://github.com/brli3/CFD): basic CFD schemes implemented in Fortran using Finite-Volume and Finite-Difference Methods, by brli3. Sample simulations and figures are provided.

[CFD Utility Software Library (CFDTOOLS)](https://github.com/nasa/cfdtools): contains nearly 30 numerical analysis libraries and close to 100 utility applications built upon those libraries. These utilities were developed over a rougly fifty year span to support aerospace research and development activities at NASA Ames Research Center (ARC).

[CFL3D](https://github.com/nasa/CFL3D): structured-grid, cell-centered, upwind-biased, Reynolds-averaged Navier-Stokes (RANS) code, by Chris Rumsey et al. It can be run in parallel on multiple grid zones with point-matched, patched, overset, or embedded connectivities.

[CGNS](https://github.com/CGNS/CGNS): the CFD General Notation System (CGNS) provides a standard for recording and recovering computer data associated with the numerical solution of fluid dynamics equations

[channel](https://github.com/davecats/channel): direct numerical simulation of an incompressible turbulent channel flow with two dimensional parallelization, by Davide Gatti

[Channel3d](https://github.com/GongZheng-Justin/Channel3d): efficient second- /fourth-order finite-difference direct numerical simulation (DNS) solver with versatile viscous treatments, also with the ability to handle different boundary conditions, by GongZheng-Justin

[CMPLXFOIL](https://github.com/mdolab/CMPLXFOIL): version of Mark Drela's [XFOIL](https://web.mit.edu/drela/Public/web/xfoil/) code for the design and analysis of subsonic isolated airfoils with the GUI features removed and gradient computation implemented with the [complex-step method](https://mdolab.engin.umich.edu/wiki/guide-complex-step-derivative-approximation), from mdolab

[CloverLeaf_ref](https://github.com/UK-MAC/CloverLeaf_ref): solves the compressible Euler equations on a Cartesian grid, using an explicit, second-order accurate method, from UK-MAC. Each cell stores three values: energy, density, and pressure. 

[CO2GraVISim](https://github.com/ajobutler/CO2GraVISim): reduced physics model of the flow of CO2 injected into a porous reservoir, by ajobutler

[code_saturne](https://github.com/code-saturne/code_saturne): CFD software handling either incompressible or expandable flows with or without heat transfer and turbulence

[Compressible-Flow](https://github.com/obdwinston/Compressible-Flow): Riemann solver for the Euler equations on an unstructured triangular mesh using the finite volume method, by Winston Ong. The HLLC fluxes are computed by solving the x-split Riemann problem at each face, taking advantage of the rotational invariance of the flux vectors. Also [Incompressible-Flow](https://github.com/obdwinston/Incompressible-Flow) which implements Chorin's projection method to solve the incompressible Navier-Stokes equations on an unstructured triangular mesh using the finite volume method.

[contur](https://github.com/aldorona/contur): code in Appendix D of J.C. Sivells, [A computer program for the aerodynamic design of axisymmetric and planar nozzles for supersonic and hypersonic wind tunnels](https://apps.dtic.mil/sti/citations/ADA062944), ARO Inc., a Sverdrup Corporation Company, ADEC TR 78 63, December 1978.
The code uses a combination of analytical solutions, the method of  characteristics, and centerline distributions in order to calculate the divergent section of a convergent-divergent de Laval nozzle.

[Couette-Poiseuille-Flow](https://github.com/anand-me/Couette-Poiseuille-Flow): computation of Couette-Poiseuille flow with a mixing-length model of turbulence, by Akshay Anand

[CP3d](https://github.com/GongZheng-Justin/CP3d): code associated with Z. Gong, Z. Wu, C. An, B. Zhang, X. Fu, CP3d: [A comprehensive Euler-Lagrange solver for direct numerical simulation of particle-laden flows](https://journals.scholarsportal.info/details/00104655/v286icomplete/nfp_cacesfdnsopf.xml), Computer Physics Communications, 286 (2023) 108666.

[cruna-toolkit](https://github.com/cruna-toolkit/public): (aero)acoustic solver that can find, reconstruct, or optimize sound sources with impedance boundary conditions, by Lewis Stein and Mathias Lemke. The solver utilizes adjoint-based optimization techniques and includes the full non-linear Euler and Navier-Stokes equations in a finite-difference time-domain approach.

[CUBic Equation of state Navier-Stokes (CUBENS)](https://github.com/pcboldini/CUBENS): massively-parallel GPU-accelerated high-order solver for direct numerical simulations of non-ideal wall-bounded flows, by 
Pietro Carlo Boldini

[DesignTurb](https://github.com/YYgroup/DesignTurb): offers a versatile method for constructing the vorticity of vortex tubes with customizable centerline topology, differential twist, and variable thickness. An associated paper is [Role of internal structures within a vortex in helicity dynamics](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/role-of-internal-structures-within-a-vortex-in-helicity-dynamics/5D9EA732FBF63696BA498525BA35D113), by Weiyu Shen et al., Journal of Fluid Mechanics (2023).

[Drops](https://github.com/nikoscham/Drops): simulation code for predicting the equilibrium shape of a droplet on a structured substrate by solving the Young-Laplace equation of capillary hydrostatics. An associated paper is [Enabling efficient energy barrier computations of wetting transitions on geometrically patterned surfaces](https://pubs.rsc.org/en/content/articlelanding/2013/sm/c3sm51377g), by Nikolaos T. Chamakos et al., <i>Soft Matter</i> (2013).

[EOF](https://github.com/parkeryang69/EOF): simulation of electro-osmotic flow by Lattice Boltzmann method, by parkeryang69

[EPIC](https://github.com/matt-frey/epic): Elliptical Parcel-in-Cell model for fluid dynamics, by Matt Frey

[euler2D-kfvs-Fortran2003](https://github.com/truongd8593/euler2D-kfvs-Fortran2003): compressible Euler equations solver using kinetic flux vector splitting (KFVS) scheme, by truongd8593

[EulerFV](https://github.com/ackirby88/EulerFV): 2D unstructured finite volume Euler equation solver, by Andrew C. Kirby

[Exact_Riemann_Solver](https://github.com/bgiacoma/Exact_Riemann_Solver): code associated with [The exact solution of the Riemann problem in relativistic magnetohydrodynamics](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/exact-solution-of-the-riemann-problem-in-relativistic-magnetohydrodynamics/96301C50DDB8E673859CF715B0813F3B), by B. Giacomazzo and L. Rezzolla, Journal of Fluid Mechanics 562, 223 (2006)

[FEST-3D](https://github.com/FEST3D/FEST-3D): solves Navier-Stokes equations on a structured grid using state of the art finite-volume numerical methods. It is a modular, multiblock finite-volume code developed to solve compressible flow problems encountered in the field of aerodynamics.

[flexi](https://github.com/flexi-framework/flexi): High-Order Unstructured Discontinuous Galerkin Fluid Dynamics Solver

[Flexible Aerodynamic Solver Technology (FAST)](https://github.com/onera/Fast): set of Python modules implementing HPC solvers for computational fluid dynamics, calling Fortran code, from ONERA, the French Aerospace Lab

[flop](https://github.com/degawa/flop): operator-oriented library for two-dimensional incompressible fluid flow simulation, by Tomohiro Degawa

[FLOW36](https://github.com/MultiphaseFlowLab/FLOW36): pseudo-spectral code for direct numerical simulation of multiphase turbulence based on a phase-field model approach. An associated paper is [FLOW36: A Spectral solver for phase-field based multiphase turbulence simulations on heterogeneous computing architectures](https://www.sciencedirect.com/science/article/pii/S0010465525001420), by Alessio Roccon et al., <i>Computer Physics Communications</i> (2025).

[Flow81](https://github.com/corygoates/Flow81): basic CFD solvers by corygoates

[flowmol](https://github.com/edwardsmith999/flowmol): molecular dynamics solver for molecular fluid dynamics simulation, by David Trevelyan and Ed Smith

[Fluid2d](https://github.com/pvthinker/Fluid2d): versatile Python-Fortran CFD code that solves a large class of 2D flows, by Guillaume Roullet et al. It is designed to be used easily by Students learning Fluid Mechanics or Geophysical Fluid Dynamics and by their professors willing to illustrate their course and to organize numerical practicals. 

[fluidity](https://github.com/FluidityProject/fluidity): open source, general purpose, multiphase computational fluid dynamics code capable of numerically solving the Navier-Stokes equation and accompanying field equations on arbitrary unstructured finite element meshes in one, two and three dimensions

[FLUSI](https://github.com/pseudospectators/FLUSI): Fluid-Structure-Interaction / MHD Research Code, from pseudospectators. Relies on Fourier transforms for derivatives and the volume penalization method to include obstacles.

[Fluid Transport Accelerated Solver (FluTAS)](https://github.com/Multiphysics-Flow-Solvers/FluTAS): modular, multiphysics code for multiphase fluid dynamics simulations. The code is written following a "functional programming" approach and aims to accommodate various independent modules. One of the main purposes of the project is to provide an efficient framework able to run both on many-CPUs (MPI) and many-GPUs (MPI+OpenACC+CUDA-Fortran).

[fluxo](https://github.com/project-fluxo/fluxo): solves linear and nonlinear advection diffusion equations, for example the compressible Navier-Stokes equations, the resistive magneto-hydrodynamic equations and others

[Fortran Environment for Numerics (FEN)](https://github.com/fradevita/FEN): environment for performing numerical simulations, including a finite difference solver for the incompressible Navier-Stokes equations, fast direct solver for the solution of the Poisson equation, volume of Fluid solver (MTHINC) for multiphase simulations, 
direct forcing immersed boundary method for simulation of flow around solid objects, and computational parallelism by MPI, by Francesco De Vita

[Fortran LBM](https://github.com/samieeme/Fortran-LBM-MSc-2013): Lattice Boltzmann solver for fluid flows, by Mehdi Samiee

[FortranVortexIdentify](https://github.com/RickXie43/FortranVortexIdentify): identifies discrete vortices from the velocity field data, using MPI, which are the result of a [DaVis PIV](https://www.lavision.de/en/products/davis-software/) process, by RickXie43

[fosolvers](https://github.com/mianzhi/fosolvers): suite of free and open source solvers, created with the goals of solving practical engineering problems and being easy to hack, by mianzhi

[freeCappuccino](https://github.com/nikola-m/freeCappuccino): three-dimensional fully unstructured finite volume code for Computational Fluid Dynamics which comes in serial and parallel version, by nikola-m. FreeCappuccino is also a Fortran library for manipulation of discrete tensor fields, defined over polyhedral meshes.

[FSILBM3D](https://github.com/gaoak/FSILBM3D): fluid-structure interaction solver based on Lattice Boltzmann method, by Ankang Gao

[fvm-source-wb](https://github.com/hanveiga/fvm-source-wb): finite volume method code for Euler equations with source and well balancedness, by Maria Veiga. Also [1d-dg-nn](https://github.com/hanveiga/1d-dg-nn), a 1D discontinuous Galerkin code integrated with a neural net.

[fvortex](https://github.com/slitvinov/fvortex): implements vortex method, with applications to Elliptic Lamb–Oseen vortex and Melander, McWilliams, and Zabusky vortex, by Sergey Litvinov

[GATT_DNS](https://github.com/marlonsmathias/GATT_DNS): Direct Numerical Simulation code for the compressible Navier-Stokes equations, associated with the thesis of Marlon Sproesser Mathias, [Computational study of the hydrodynamic stability of gaps and cavities in a subsonic compressible boundary layer](https://www.teses.usp.br/teses/disponiveis/18/18161/tde-29032022-085318/en.php) (2021)

[Geophysical High-Order Suite for Turbulence (GHOST)](https://github.com/pmininni/GHOST): accurate and highly scalable pseudospectral code that solves a variety of PDEs often encountered in studies of turbulent flows. It is mainly developed by Pablo Mininni and Duane Rosenberg, with contributions from many users.

[Glenn Flux Reconstruction (GFR)](https://github.com/nasa/GFR): high-order computational fluid dynamics code for large-eddy simulations, by scspiegel and Jason Duley. It is based on the simple and efficient flux reconstruction method and accurate to arbitrary order through a user-supplied input parameter.

[HeatFlow](https://github.com/ExeQuantCode/HeatFlow): software package for modelling dynamical heat transport in systems using finite difference methods, by Harry Mclean et al. The software is primarily designed to utilise the Cattaneo method, but the Fourier method can be used instead.

[HIT36](https://github.com/aroccon/HIT36): pseudo-spectral code for Direct Numerical Simulation (DNS) of homogenous isotropic turbulence, by Alessio Roccon

[Homogeneous Isotropic Turbulence in 3D (hit3d)](https://github.com/schumakov/hit3d): pseudo-spectral DNS code for simulation of homogeneous isotropic incompressible turbulence in three dimensional space, associated with the paper [Scaling properties of subgrid-scale energy dissipation](https://pubs.aip.org/aip/pof/article-abstract/19/5/058104/256754/Scaling-properties-of-subgrid-scale-energy), by Sergei G. Chumakov, <i>Physics of Fluids</i> (2007)

[HORSES3D High-Order (DG) Spectral Element Solver](https://github.com/loganoz/horses3d): multiphysics environment where the compressible Navier-Stokes equations, the incompressible Navier–Stokes equations, the Cahn–Hilliard equation and entropy–stable variants are solved. Arbitrary high–order, p–anisotropic discretisations are used, including static and dynamic p–adaptation methods (feature-based and truncation error-based).

[IBM_TENO](https://github.com/FallenCastle/IBM_TENO): GPU-accelerated solver for simulating supersonic flows using a combination of the Immersed Boundary Method (IBM) and Targeted Essentially Non-Oscillatory (TENO) schemes, by FallenCastle. It is designed to handle complex geometries efficiently on CUDA-enabled GPUs. Also [MHD_GDDC_GPU](https://github.com/FallenCastle/MHD_GDDC_GPU), a GPU-accelerated code based on the TENO and Gradient Descent Divergence Cleaning method (GDDC) to solve the ideal magnetohydrodynamics equations.

[IMEXLB-1.0](https://github.com/lucaso19891019/IMEXLB-1.0): Lattice Boltzmann Method (LBM) proxy application code-suite for heterogeneous platforms (such as ThetaGPU). A ProxyApp, by definition, is a proxy for a full-fledged application code that simulates a wider array of problems.

[Improved_Phase-Field_LBM_2D](https://github.com/AbbasHub/Improved_Phase-Field_LBM_2D): Improved conservative phase-field LBM code for multiphase flows in a 2D periodic domain, by Abbas Fakhari. It is a sample Lattice-Boltzmann solver for two-phase flows.

[incomp3D](https://github.com/hirotori/incomp3D): Incompressible Fluid FLow Solver For Equal-Spaced Rectilinear Mesh, by hirotori

[Incompact3d](https://github.com/xcompact3d/Incompact3d): Fortran-MPI based, finite difference high-performance code for solving the incompressible Navier-Stokes equation and as many as needed scalar transport equations

[interpolate-fields](https://github.com/p-costa/interpolate-fields): interpolates DNS data to a new grid using linear interpolation, by Pedro Costa. It can run and store the interpolated data in a massively-parallel setting using MPI I/O. For now, it assumes two regular Cartesian grids with the file format of CaNS.

[Inverse-gas-dynamic-tables-and-codes](https://github.com/anillals/Inverse-gas-dynamic-tables-and-codes): programs and input data files for finding the Mach number through inverses of supersonic area ratio, subsonic area ratio, and Prandtl-Meyer angle, by anillals

[ISBN9784274224706-fortran](https://github.com/DSCF-1224/ISBN9784274224706-fortran): code from the book [Learning Computational Fluid Dynamics in Python](https://www.ohmsha.co.jp/book/9784274224706/) (2020) by Takazo Fujii and Tomoaki Tachikawa translated by DSCF-1224

[jCODE](https://github.com/jessecaps/jCODE): high-performance multiphase/multi-physics flow solver from the Jesse Capecelatro research group. The code is capable of solving the multi-component compressible Navier-Stokes equations on structured curvilinear meshes using a class of high-order energy-stable finite difference operators. 

[KatzPlotkin](https://github.com/cibinjoseph/KatzPlotkin): Fortran programs provided by Joseph Katz and Allen Plotkin in their book [Low-Speed Aerodynamics](https://www.amazon.com/Low-Speed-Aerodynamics-Second-Cambridge-Aerospace/dp/0521665523)

[LBcuda](https://github.com/copmat/LBcuda): CUDA Fortran code to solve Lattice Boltzmann equations of a multi-component flow interacting with rigid spherical particles, by Fabio Bonaccorso et al.

[lbm2d_opencl](https://github.com/LKedward/lbm2d_opencl): D2Q9 BGK Lattice Boltzmann code written in OpenCL and Modern Fortran, by Laurence Kedward

[lesgo](https://github.com/lesgo-jhu/lesgo): solves the filtered Navier-Stokes equations in the high-Reynolds number limit on a Cartesian mesh, from the Turbulence Research Group at Johns Hopkins University. Originally designed to simulate flow in the atmospheric boundary layer, LESGO has been extended and used to simulate flow over tree canopies, wall-mounted cubes, and wind turbine arrays, among other things.

[LNS3D compressible Navier-Stokes Solver](https://github.com/sscollis/lns3d): part of the [Flow Physics & Simulation](https://flow-physics-simulation.github.io/flow-physics-simulation/) code suite of fluid mechanics analysis codes to explore linear and nonlinear phenomena, primarily for compressible flows, by S. Scott Collis

[LPPM](https://github.com/pbosler/LPPM): Lagrangian Particle-Panel Method for solving the barotropic vorticity equation and the advection equation on the sphere and in the plane. Associated paper: P. Bosler, L. Wang, R. Krasny, and C. Jablonowski, 2014, [A Lagrangian particle/panel method for the barotropic vorticity equation on a rotating sphere](https://iopscience.iop.org/article/10.1088/0169-5983/46/3/031406), Fluid Dynamics Research, 46 : 031406.

[LSA_Rayleigh_Fortran](https://github.com/abelokoj/LSA_Rayleigh_Fortran): analysis code and data behind the dissertation "Global Linear Stability Analysis of Capillary-Driven Interfacial Instability: A Jacobian-Free Approach", by Abel Okojunu

[Lubrication-Dynamics-Biviscous](https://github.com/BCAM-CFD/Lubrication-Dynamics-Biviscous): code for suspensions in Newtonian and biviscous matrices with a lubrication dynamics model, associated with paper [Numerical investigation of the rheological behavior of a dense particle suspension in a biviscous matrix using a lubrication dynamics method](https://www.sciencedirect.com/science/article/abs/pii/S037702572030080X), by S.S. Prasanna Kumar et al., Journal of Non-Newtonian Fluid Mechanics (2020).

[MagIC](https://github.com/magic-sph/magic): simulates fluid dynamics in a spherical shell. MagIC solves for the Navier-Stokes equation including Coriolis force, optionally coupled with an induction equation for Magneto-Hydro Dynamics (MHD), a temperature (or entropy) equation and an equation for chemical composition under both the anelastic and the Boussinesq approximations.

[Mapped Legendre Spectral Method Code (MLegS)](https://github.com/UCBCFD/MLegS): code package based on a modernized and parallelized spectral method for vortical (swirling) flow simulations in an unbounded domain. An associated paper is [Linear stability analysis of wake vortices by a spectral method using mapped Legendre functions](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/linear-stability-analysis-of-wake-vortices-by-a-spectral-method-using-mapped-legendre-functions/F0742ACF5E8A1E776381BDF7DAEB27C3), by Sangjoon Lee and Philip S. Marcus, Journal of Fluid Mechanics (2023).

[MF-LBM](https://github.com/lanl/MF-LBM): Portable, Scalable and High-performance Lattice Boltzmann Code for DNS of Flow in Porous Media, from LANL

[MGLC](https://github.com/cheryli/MGLC): multi-GPU parallel implementation of LBM(Lattice Boltzmann Method), using OpenACC to accelerate codes on single GPU and MPI for inter-GPU communication

[MHIT36](https://github.com/MultiphaseFlowLab/MHIT36): code for direct numerical simulation of Navier-Stokes equation coupled with a phase-field method, Allen-Cahn Diffuse Interface (ACDI), for interface description, by Alessio Roccon et al. There is a multi-GPU version of MHIT36 using cuDecomp (Nvidia only).

[MovingEB_CNSAMReX](https://github.com/nataraj2/MovingEB_CNSAMReX): implementation of a moving embedded boundary algorithm for compressible flows within the compressible Navier-Stokes (CNS) framework in AMReX, by Mahesh Natarajan. Also [AxisymmetricJet](https://github.com/nataraj2/AxisymmetricJet), a flow solver for compressible, axisymmetric, cylindrical, nozzle jets.

[Multi-component Flow Code (MFC)](https://github.com/MFlowCode/MFC): parallel simulation software for multi-component, multi-phase, and bubbly flows, by Spencer Bryngelson et al. [MicroFC](https://github.com/MFlowCode/MicroFC) is a mini-app for Baer-Nunziato-like models, interface capturing schemes, finite-volume WENO reconstruction, HLLC Riemann solvers, and large-scale OpenACC offloading of (multi-component) compressible fluid dynamics

[Multi Grid Large Eddy Turbulence (mglet-base)](https://github.com/kmturbulenz/mglet-base): incompressible Navier-Stokes flow solver, a subset of the commercial product MGLET from [KM Turbulenz GmbH](https://km-turbulenz.de/)

[multimat_1drdg](https://github.com/lanl/multimat_1drdg): 1D discontinuous Galerkin solver for multi-material flows, associated with the paper [Multi-material hydrodynamics with algebraic sharp interface capturing](https://www.sciencedirect.com/science/article/abs/pii/S0045793020303741), by Aditya K. Pandare et al., <i>Computers & Fluids</i> (2021)

[Multi-order Approach to Calculating High-speed Linear aerodynamics (MachLine)](https://github.com/usuaero/MachLine): modern, unstructured, subsonic/supersonic flow solver currently being developed by the AeroLab. It is a linear panel method based on the Prandtl-Glauert equation. Also [MachUp](https://github.com/usuaero/MachUp), a Numerical Lifting-Line Algorithm

[MUltiScale Simulation Tribology (MUSST)](https://github.com/TRIBO-Pprime/MUSST): implements the finite element method on Reynolds' equation, by Noël Brunetière and Arthur Francisco. It can solve a large variety of problems with standard geometries like sliders, bearings and pockets.

[NavierStokes-2D-ChannelFlow](https://github.com/MRLintern/NavierStokes-2D-ChannelFlow): 2D Navier-Stokes equation solver, discretized using Finite Differences and solved via the successive over-Relaxation (SOR) method, by Matthew Lintern-Monro

[Navier_Stokes_Spectral_Method](https://github.com/Minard-Jules/Navier_Stokes_Spectral_Method): Navier Stokes simulation using the spectral method, visualized with [gtk-fortran](https://github.com/vmagnin/gtk-fortran), by Jules Minard

[NCAR Turbulence with Lagrangian Particles (NTLP)](https://github.com/RichterLab/NTLP): simulates turbulent flows  using Lagrangian particle tracking to model complex fluid element trajectories, from RichterLab

[Nek5000](https://github.com/Nek5000/Nek5000): fast and scalable high-order solver for computational fluid dynamics.  Applications span a wide range of fields, including fluid flow, thermal convection, combustion and magnetohydrodynamics.

[NekIBM](https://github.com/YunchaoYang/NekIBM): implementation of Immersed Boundary Method for for exascale simulation of multiphase flow based on the Spectral Element Method Nek5000/CMTnek code, by Yunchao Yang

[Neko](https://github.com/ExtremeFLOW/neko): portable framework for high-order spectral element flow simulations, by Niclas Jansson et al. It adopts an object-oriented approach, allowing multi-tier abstractions of the solver stack and facilitating various hardware backends ranging from general-purpose processors, CUDA and HIP enabled accelerators to SX-Aurora vector processors.

[nekStab](https://github.com/nekStab/nekStab): toolbox based on Krylov methods for highly parallel global linear stability analysis of incompressible flow problems for Nek5000, with theoretical framework described in [Krylov Methods for Large-Scale Dynamical Systems: Application in Fluid Dynamics](https://asmedigitalcollection.asme.org/appliedmechanicsreviews/article-abstract/75/3/030802/1156502/Krylov-Methods-for-Large-Scale-Dynamical-Systems), by R. A. S. Frantz, J.-Ch. Loiseau, J.-Ch. Robinet, Appl. Mech. Rev. May 2023, 75(3).

[Nemoh](https://github.com/LHEEA/Nemoh): Boundary Element Methods (BEM) code dedicated to the computation of first order wave loads on offshore structures (added mass, radiation damping, diffraction forces). Typical use is estimation of dynamic response of floating structures or performance assessment of wave energy converters.

[NGA2](https://github.com/desjardi/NGA2): high performance computing research library that provides a variety of finite volumes/finite difference solvers for typical fluid-related partial differential equations, by Olivier Desjardins and Austin Han

[Non-HydrostaticWave Model (NHWAVE)](https://github.com/MartinHu1997/NHWAVE): three-dimensional shock-capturing model which solves the incompressible Navier-Stokes equations in terrain and surface-following sigma coordinates. The model predicts instantaneous surface elevation and 3D flow field and is capable of resolving coastal wave processes (shoaling, refraction, diffraction, breaking etc.) as well as tsunami wave generation by landslide.

[NTUSTCFDLAB](https://github.com/HSUAN221/NTUSTCFDLAB): code for 3D flow using projection method with FVM, by HSUAN221. Navier Stokes equations are solved for velocity and pressure fields. 

[nuwtun](https://github.com/cpraveen/nuwtun): adjoint code for 1-D and 2-D Euler equations are developed using automatic differentiation tool [Tapenade](http://tapenade.inria.fr:8080/tapenade/index.jsp), by cpraveen. A piecemeal approach is used in which the subroutines in the flow solver are differentiated individually and used in an adjoint iterative solver.

[OFF](https://github.com/szaghi/OFF): solve, numerically, the Navier-Stokes equations of fluid dynamics by means of Finite Volume technique, by szaghi and giacrossi 

[OpenMHD](https://github.com/zenitani/OpenMHD): one/two-dimensional magnetohydrodynamic (MHD) codes, by zenitani

[osinco3d](https://github.com/jojoledemago/osinco3d): code designed to solve the 3D Navier-Stokes equations for incompressible flow using a high-order finite difference method, using Chorin's projection method. by jojoledemago

[OUxSBLI](https://github.com/htymjun/OUxSBLI): GPU-accelerated CFD code with Python API written in CUDA Fortran, by Jun Hatayama et al. It employs explicit high-order finite-difference schemes on a rectilinear grid (3D and 2D solvers) and a curvilinear grid.

[O2-Project](https://github.com/kgpolitis/O2-Project): framework for CFD oriented scientific code development in Modern Fortran, by kgpolitis

[ParaTC](https://github.com/GongZheng-Justin/ParaTC): high order finite difference solver for simulations of turbidity currents with high parallel efficiency, by Zheng Gong

[pencil-code](https://github.com/pencil-code/pencil-code): high-order finite-difference code for compressible hydrodynamic flows with magnetic fields and particles

[phasta](https://github.com/PHASTA/phasta): Parallel Hierarchic Adaptive Stabilized Transient Analysis of compressible and incompressible Navier Stokes equations

[PixelFlow](https://github.com/nobu-n2002/PixelFlow): deals with incompressible fluids and implements the collocated grid Marker-and-Cell (MAC) method using a regular orthogonal grid. Associated paper: [A novel approach for wall-boundary immersed flow simulation (proposal of modified Navier-Stokes equation)](https://www.jstage.jst.go.jp/article/jfst/18/4/18_2023jfst0034/_article), by Nobuyuki Oshima, Journal of Fluid Science and Technology (2023).

[Polymer_DNS](https://github.com/ryankellybp11/Polymer_DNS): direct numerical simulation code for channel/boundary layer flows with an external force field, and optional passive scalar and polymer additives, by Ryan Kelly

[ppiclF](https://github.com/dpzwick/ppiclF): applications include element-based particle-in-cell simulations, such as Euler-Lagrange mutliphase flow simulation, immersed boundary methods, and even atomistic-scale modeling. An associated paper [ppiclF: A Parallel Particle-In-Cell Library in Fortran](https://joss.theoj.org/papers/10.21105/joss.01400), by David Zwick, <i>Journal of Open Source Software</i> (2019).

[preCICE fortran-module](https://github.com/precice/fortran-module): interface to [preCICE](https://precice.org/), an open-source coupling library for partitioned multi-physics simulations, including, but not restricted to fluid-structure interaction and conjugate heat transfer simulations

[PROFOIL](https://github.com/m-selig/PROFOIL): program for the inverse design of isolated airfoils, by Michael S. Selig

[Propeller Panel Method (PROPAN)](https://github.com/joaomrbaltazar/PROPAN): panel code for the calculation of steady and unsteady potential flow around foils, open and ducted propellers, and wind and marine current turbines. PROPAN was developed by MARETEC (Marine and Environmental Technology Research Centre) at Instituto Superior Técnico (IST), which belongs to Lisbon University.

[ps3d](https://github.com/matt-frey/ps3d): pseudo-spectral code for turbulent flows in 3D, associated with the paper [The stability of inviscid Beltrami flow between parallel free-slip impermeable boundaries](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/stability-of-inviscid-beltrami-flow-between-parallel-freeslip-impermeable-boundaries/B34AC971DD2262386BB10E9E76E7646C), by David Dritschel and Matthias Frey, Journal of Fluid Mechanics (2023)

[pyAVL](https://github.com/joanibal/pyAVL): stripped-down version by Josh Anibal of Mark Drela and Harold Youngren's famous Athena Vortex Lattice (AVL) code wrapped in python with f2py. This allows one to more easily conduct large parameter sweeps in AVL or to include AVL into a larger model.

[pyTSFoil](https://github.com/swayli94/pyTSFoil): Python interface of TSFOIL2, an inviscid transonic small-disturbance (TSD) solver for ﬂow past lifting airfoils, by Runze Li. It solves the transonically-scaled perturbation potential, and similarity variables that lead to the computation of the pressure coeﬃcient distribution, Cp, along the airfoil surface, that can then be integrated to yield lift and drag coeﬃcients.

[ransfoil](https://github.com/sdhzhs/ransfoil): console to simulate airflow around an airfoil based on RANS approach

[Rayleigh - dynamo in spherical geometry](https://github.com/geodynamics/Rayleigh): 3-D convection code designed for the study of dynamo behavior in spherical geometry. It evolves the incompressible and anelastic MHD equations in spherical geometry using a pseudo-spectral approach. 

[rbsolve](https://github.com/jhardenberg/rbsolve): code for Rayleigh-Benard (natural convection) problem simulation with Boussinesq approximation. An associated paper is [Generation of Large-Scale Winds in Horizontally Anisotropic Convection](https://arxiv.org/abs/1501.07308), by J. von Hardenberg et al., Phys. Rev. Lett. (2015).

[rdshellmodel](https://github.com/nicholasmr/rdshellmodel): Rathmann and Ditlevsen (2016) helical shell model of turbulence (http://arxiv.org/abs/1602.02553)

[Rocflupicl](https://github.com/thierrydaoud/Rocflupicl): solves the three-dimensional time-dependent compressible Navier-Stokes equations
on moving and/or deforming unstructured grids, by Thierry Daoud and ATCouture

[SFEMaNS](https://github.com/jean-luc-guermond/SFEMaNS): code to solve the MHD equations in axi-symmetric domains, by Jean-Luc Guermond et al.

[shyfem](https://github.com/SHYFEM-model/shyfem): System of HydrodYnamic Finite Element Modules

[simple-2d-ns](https://github.com/kevzhong/simple-2d-ns): A "Hello World" for incompressible Navier-Stokes, featuring two-dimensional flow, second-order finite difference, staggered grid, fully-Explicit Euler time integration, fractional-step, pressure-Poisson equation solved via FFTs, uniform grid spacing, and OpenMP acceleration, by kevzhong

[Simple-Fortran-DG](https://github.com/L1ssandra/Simple-Fortran-DG): uses the Discontinuous Galerkin method to solve the 2D Euler Equation with the Isentropic Vortex initial value, by L1ssandra. The author has [Freljord-CFD-arsenal](https://github.com/L1ssandra/Freljord-CFD-arsenal) and other CFD projects with Fortran code.

[SIMS_MHT](https://github.com/rafaelgabler/SIMS_MHT): numerical simulation of multibody suspensions of magnetic particles using Langevin and Stokesian Dynamics,  optimized for magnetic hyperthermia simulations. Associated paper: [The influence of hydrodynamic effects on the complex susceptibility response of magnetic fluids undergoing oscillatory fields: New insights for magnetic hyperthermia], by Guimaraes, A. B. ; Cunha, F. R., and Gontijo, R. G., Physics of Fluids, v. 32, p. 012008-012008-17, 2020.

[SmartRedis-MPI](https://github.com/soaringxmc/smartredis-mpi): provides subroutines that facilitate communication between Computational Fluid Dynamics (CFD) solvers and Redis databases, by Maochao Xiao et al. Built on top of the SmartRedis library and Message Passing Interface (MPI), this library simplifies the process of storing and retrieving data from Redis databases in parallel computing environments.

[Smoothed Particle Hydrodynamics（SPH)](https://github.com/zoziha/SPH): uses code from the book [Smooth Particle hydrodynamics - A Meshfree Particle Method](https://www.worldscientific.com/worldscibooks/10.1142/5340) as a starting point, by zoziha

[SNaC](https://github.com/p-costa/SNaC): multi-block solver for massively parallel direct numerical simulations (DNS) of fluid flows, by p-costa and 
nscapin

[Special Periodic Continuation Turbulence Solver (SPECTER)](https://github.com/mfontanaar/SPECTER): performs numerical integration in 3D space for a set of PDEs usually found in fluid dynamics, by Mauro Fontana and Pablo Mininni. A pseudo-spectral method is used to compute spatial derivatives, coupled with an adjustable order Runge-Kutta time stepping.

[SPH_fractional](https://github.com/BCAM-CFD/SPH_fractional): code for simulating fluids using the SPH integral viscoelastic method, associated with the paper [Smoothed Particle Hydrodynamics simulations of integral multi-mode and fractional viscoelastic models](https://www.sciencedirect.com/science/article/abs/pii/S037702572400051X), by Luca Santelli et al., Journal of Non-Newtonian Fluid Mechanics (2024)

[Supersonic TuRbulEnt Accelerated navier stokes Solver (STREAMS)](https://github.com/matteobernardini/STREAmS): performs Direct Numerical Simulations of compressible turbulent flows in Cartesian geometry solving the unsteady, fully compressible Navier-Stokes equations for a perfect gas, by matteobernardini et al. Currently, three canonical wall-bounded flows can be simulated: compressible turbulent channel flow, compressible zero-pressure-gradient turbulent boundary layer, and supersonic oblique shock-wave/turbulent boundary-layer interaction.

[Synthetic Eddy Method (SEM)](https://github.com/blackcata/SEM): code associated with paper [Extended synthetic eddy method to generate inflow data for turbulent thermal boundary layer](https://www.sciencedirect.com/science/article/abs/pii/S0017931018332289), by Geunwoo Oh et al., International Journal of Heat and Mass Transfer, 2019. A related project is [Synthetic-Eddies](https://github.com/Niceno/Synthetic-Eddies) by Bojan Niceno.

[Synthetic-Eddy-Method-KCX2013](https://github.com/AkshayPatil1994/Synthetic-Eddy-Method-KCX2013): serial implementation by Akshay Patil of the Synthetic Eddy Method described in the paper [Divergence-free turbulence inflow conditions for large-eddy simulations with incompressible flow solvers](https://www.sciencedirect.com/science/article/abs/pii/S0045793013002132), by Yusik Kim et al., Computers & Fluids (2013).

[Turbulent Flows (T-Flows)](https://github.com/DelNov/T-Flows): computational fluid dynamics program originally developed at Delft University of Technology, the Netherlands. It features second order accurate, unstructured, cell-centered, finite volume discretization of incompressible Navier-Stokes equations with heat transfer and species transport. It is written in Fortran 90 and uses Message Passing Interface (MPI) for parallel execution.

[tlab](https://github.com/turbulencia/tlab): Tools to simulate and analyze turbulent flows in 2D and 3D configurations, from turbulencia. The numerical schemes are based on compact finite differences with structured meshes, where grid stretching allowed. Time advancement in based on Runge-Kutta schemes.

[TLNS3D](https://github.com/nasa/TLNS3D): solves Reynolds-averaged Navier-Stokes Equations to simulate turbulent, viscous flows over three-dimensional configurations, from NASA. A general multiblock grid approach is used to model complex configurations.

[TM](https://github.com/victowne/TM): full MHD code used for simulating the tearing mode instability in slab geometry, by victowne

[UCNS3D](https://github.com/ucns3d-team/UCNS3D): unstructured compressible CFD code

[unified-bubble-theory](https://github.com/fslab-heu/unified-bubble-theory): code associated with paper [A unified theory for bubble dynamics](https://pubs.aip.org/aip/pof/article/35/3/033323/2882023/A-unified-theory-for-bubble-dynamics), by A-Man Zhang et al., Physics of Fluids (2023)

[uranos-gpu](https://github.com/uranos-gpu/uranos-gpu): code associated with paper [URANOS: A GPU accelerated Navier-Stokes solver for compressible wall-bounded flows](https://www.sciencedirect.com/science/article/pii/S0010465523000620?via%3Dihub), by Francesco De Vanna et al., Computer Physics Communications (2023)

[VortoNeX](https://github.com/CPimentelMx/VortoNeX): code associated with paper [The Full Non-linear Vortex Tube-Vorton Method: the pre-stall condition](https://github.com/CPimentelMx/VortoNeX), by Jesus Carlos Pimentel-Garcia, <i>Advances in Aerodynamics</i>, (2024) 

[Xfoil-for-Mac](https://github.com/nolankucd/Xfoil-for-Mac): tweaks by nolankucd of the [Xfoil](https://web.mit.edu/drela/Public/web/xfoil/) aerodynamics
engine to allow installation on MacOS 11 with gfortran

[Xoptfoil](https://github.com/montagdude/Xoptfoil): airfoil optimization code using the [Xfoil](https://web.mit.edu/drela/Public/web/xfoil/) aerodynamics
engine, by montagdude and Geoff Sokoll

[Xoptfoil2](https://github.com/jxjo/Xoptfoil2): optimizes an airfoil based on its aerodynamic characteristics, by Jochen Guenzel. It follows an approach to airfoil design that could be called 'design by polars' - in contrast to the classic design methods such as 'inverse design' or 'direct design'.

[WABBIT](https://github.com/adaptive-cfd/WABBIT): Wavelet Adaptive Block-Based solver for Interactions with Turbulence, from adaptive-cfd

## Cryptography
[compliancefort](https://github.com/ArturInspector/compliancefort): production-ready Zero-Knowledge proof system built with Fortran for maximum performance, exposed via modern REST API, by ArturInspector

[fldpc](https://github.com/moriglia/fldpc): LDPC (Low-Density Parity-Check) decoder (coset decoding with syndrome), by Marco Origlia

[Fortran77-Enigma](https://github.com/barrettotte/Fortran77-Enigma): Enigma machine emulator in FORTRAN 77, by Barrett Otte

[Frypto](https://github.com/ffadrique/Frypto): cryptographic library by Fran Martinez Fadrique

[itb-fortran](https://github.com/everanium/itb-fortran): bindings to the experimental ITB symmetric encryption library, supporting message and streaming encryption and decryption, by Andrey Kuvshinov. ITB has not undergone independent cryptanalysis.

[Lucifer](https://github.com/interkosmos/lucifer): Arthur Sorkin's variant of the Lucifer block cipher, a direct predecessor of DES, ported from FORTRAN IV to FORTRAN 77

[MessageDigest-Fortran](https://github.com/LaplaceSoda/MessageDigest-Fortran): module for computing message digests like MD5, SHA256 and so on using the [OpenSSL](https://github.com/openssl/openssl) library, by LaplaceSoda

[sodium](https://github.com/freevryheid/sodium): Fortran bindings by Andre Smit for [libsodium](https://github.com/jedisct1/libsodium), a C library for encryption, decryption, signatures, password hashing, etc.

## Databases
[duckdb](https://github.com/freevryheid/duckdb): bindings to DuckDB C API, by Andre Smit and Ludovico Nicotina. DuckDB provides column-based data storage in contrast to other databases (SQLIte, PostgreSQL, etc) that are row-based

[fodbc](https://github.com/rbarrel/fodbc): interface to Open Database Connectivity ([ODBC](https://en.wikipedia.org/wiki/Open_Database_Connectivity)), by RainBarrel

[fortran-duckdb](https://github.com/tkdhss111/fortran-duckdb): collection of wrapper functions by Hisashi Takeda for the [DuckDB Fortran API](https://github.com/freevryheid/duckdb) of Andre Smit and Ludovico Nicotina

[fortran-lmdb](https://github.com/interkosmos/fortran-lmdb): collection of interface bindings by interkosmos by the OpenLDAP [Lightning Memory-Mapped Database](http://www.lmdb.tech/doc/) (LMDB), a B-tree-based database management library modeled loosely on the BerkeleyDB API

[fortran-mongo](https://github.com/dongli/fortran-mongo): MongoDB binding library for Fortran, by dongli

[fortran-sqlcipher](https://github.com/tkdhss111/fortran-sqlcipher): interfaces by Hisashi Takeda for [SQLCipher](https://www.zetetic.net/sqlcipher/), a library that provides transparent, secure 256-bit AES encryption of SQLite database files

[fortran-sqlite3](https://github.com/interkosmos/fortran-sqlite3): Fortran 2018 interface bindings to SQLite 3, by interkosmos

[fortran-tcdb](https://github.com/interkosmos/fortran-tcdb): Fortran 2008 interface bindings to Tokyo Cabinet, by interkosmos

[fpq](https://github.com/freevryheid/fpq): modules with PostgreSQL (libpq) Fortran bindings, by Andre Smit

[libpq-fortran](https://github.com/ShinobuAmasaki/libpq-fortran): interface by ShinobuAmasaki to the PostgreSQL [libpq C Library](https://www.postgresql.org/docs/current/libpq.html)

[Mariadb_connector_fortran](https://github.com/v-h-giang/Mariadb_connector_fortran): wrapper library for MariaDB-connector/C, by Vu Hoang Giang. It can be used to connect to MariaDB, MySQL, and Oracle databases.

[MongrelDB-Fortran](https://github.com/visorcraft/MongrelDB-Fortran): client for MongrelDB - embedded and server database with SQL, vector search, full-text search, and AI-native retrieval, by visorcraft

[Open Database Connectivity (odbc.f)](https://github.com/davidpfister/odbc.f): interface designed to enable seamless interaction between Fortran applications and relational databases through the Open Database Connectivity (ODBC) standard, by David Pfister. It provides modules and procedures that allow developers to connect to ODBC-compliant databases, execute SQL queries, and manage data.

[SQLite for Fortran (sqliteff)](https://github.com/everythingfunctional/sqliteff): thin wrapper around the SQLite library, by Brad Richardson. The sqliteff_* functions are effectively identical to the sqlite3_* functions that would be called from C, but with Fortran intrinsics and types.

[sqr](https://github.com/sgeard/sqr): lightweight, embeddable relational storage engine, by lightweight, embeddable relational storage engine written, by Simon Geard. It stores tables as fixed-record binary files in a directory, with on-disk B+-tree secondary indices, a physical rollback journal for crash-safe transactions, and two interactive front-ends — a state-graph shell and a small SQL-subset REPL.

## Dates and Times
[datetime](https://github.com/patti-favaron/datetime): library for simple, time-zone-independent date and time management, by Patrizia Favaron

[datetime-fortran](https://github.com/milancurcic/datetime-fortran): time and date manipulation facilities, by milancurcic

[fdate](https://github.com/zcobell/fdate): datetime library providing comprehensive date and time manipulation capabilities through an interfaceby Zach Cobell with Howard Hinnant's [date library](https://github.com/HowardHinnant/date). It has millisecond precision datetime objects, TimeDelta objects for duration calculations, comprehensive formatting and parsing with customizable format strings, full operator overloading for natural datetime arithmetic, 
memory-safe design using value types instead of pointers.

[fortran-datetime](https://github.com/tkdhss111/fortran-datetime): functions for dates and times focused on speed, by Hisashi Takeda

[Fortran Date/Time Utilities](https://github.com/artkula/fortran-datetime-utils): comprehensive module for handling date and time operations with robust error handling and formatting capabilities, by artkula. It can display current date, time, and day of week, show timezone information, calculate days left in the current year, detect leap years, and calculate time differences.

[inctime](https://github.com/GAD-DIMNT-CPTEC/inctime): routines to calculate dates in the past or future relative to a date, calculate the Julian day, and calculate the number of years, months, days and hours between any two dates, by João Gerd Zell de Mattos

[m_time](https://github.com/urbanjost/M_time): displays dates in a variety of formats and performs basic date and time computation, by urbanjost

[time-f](https://github.com/0382/time-f): wraps time.h of the C standard library, by 0382

## Earth Science
[1976-standard-atmosphere](https://github.com/jacobwilliams/1976-standard-atmosphere): U.S. Committee on Extension to the Standard Atmosphere (COESA) atmosphere model, translated by Jacob Williams from the Julia code from [COESA.jl](https://github.com/danielmatz/COESA.jl)

[1D3CSEM](https://github.com/elifo/1D3CSEM): one-dimensional (1D) three-component (3C) spectral element modeling (SEM) of seismic wave propagation in nonlinear media with pore-pressure effects, by Elif Oral, extending a code by Elise Delavaud

[2DGeoHF](https://github.com/MRLintern/2DGeoHF): object-oriented multithreaded (via the OpenMP API) solver for 2D heat diffusion through different geological materials (rock types), by Matthew Lintern-Monro

[3D Magnetic Gradient Tensor Modeling at High Susceptibility (3D-MGTM-HS)](https://github.com/Yonfou/3D-MGTM-HS): code associated with the paper [A FORTRAN Program to Model Magnetic Gradient Tensor at High Susceptibility Using Contraction Integral Equation Method](https://www.mdpi.com/2075-163X/11/10/1129), by Longwei Chen and Fang Ouyang, Minerals (2021)

[3dVarBio](https://github.com/inogs/3dVarBio): variational method for data assimilation, associated with the paper [Parallel implementation of a data assimilation scheme for operational oceanography: The case of the MedBFM model system](https://www.sciencedirect.com/science/article/pii/S0098300418302334), by A. Teruzzi et al., <i>Computers & Geosciences</i> (2019)

[Adjoint-state Traveltime Tomography (ATT_training)](https://github.com/MIGG-NTU/ATT_training): adjoint-state traveltime tomography (ATT) in the Cartesian coordinates. The details of the algorithm can be found at Tong, P. (2021). Adjoint-state traveltime tomography: Eikonal equation-based methods and application to the Anza area in southern California. Journal of Geophysical Research: Solid Earth, 126, e2021JB021818. https://doi.org/10.1029/2021JB021818.

[Advanced Lake Biogeochemistry Model (ALBM)](https://github.com/tanzeli1982/ALBM): one-dimensional process-based lake biogeochemistry model that was developed by Zeli Tan to predict the response of lake thermal and carbon dynamics and water quality to environmental changes (Tan et al., 2015, 2017, 2018)

[aerobulk](https://github.com/brodeau/aerobulk): gathers state-of-the-art aerodynamic bulk formulae algorithms used to compute turbulent air-sea fluxes of momentum, heat and freshwater, by brodeau and einola

[AGNI](https://github.com/nichollsh/AGNI): 1D radiative-convective model for the atmospheres of hot terrestrial planets, in Fortran and Julia, by Harrison Nicholls

[AHMS-IRRIG](https://github.com/JiangCong1990/AHMS-IRRIG): Atmospheric and Hydrological Modelling System integrated IRRigation module, associated with the paper [A regional hydrological model for arid and semi-arid river basins with consideration of irrigation](https://www.sciencedirect.com/science/article/abs/pii/S1364815222002316), by Cong Jiang et al., 
Environmental Modelling & Software (2022)

[AmplitudeSourceLocation](https://github.com/mogiso/AmplitudeSourceLocation): package containing the Amplitude Source Location method using depth-dependent 1-D velocity structure and 3-D attenuation structure, relative source location method using seismic amplitudes, and relative source location method using arrival times of seismic waves. Associated paper: Ogiso, M. and K. Yomogida (2021), [Estimation of Relative source locations from seismic amplitude: application to earthquakes and tremors at Meakandake volcano, eastern Hokkaido, Japan](https://earth-planets-space.springeropen.com/articles/10.1186/s40623-021-01366-8), Earth, Planets and Space, 73:29

[A-New-BellHope](https://github.com/A-New-BellHope/bellhop): mirror of the original Fortran BELLHOP/BELLHOP3D underwater acoustics simulators, with numerical properties and robustness improved and bugs fixed. These changes were made in support of the multithreaded C++/CUDA version of BELLHOP/BELLHOP3D: bellhopcxx/bellhopcuda

[AquaCrop](https://github.com/KUL-RSDA/AquaCrop): crop growth model developed by FAO’s Land and Water Division to address food security and assess the effect of the environment and management on crop production. AquaCrop simulates the yield response of herbaceous crops to water and is particularly well suited to conditions in which water is a key limiting factor in crop production.

[Atmospheric Lagrangian dispersion (ATLASFlor)](https://github.com/ATLASFlor/ATLAS-1.0): atmospheric dispersion model tailored to volcanic tephra/ash particles, by Reckziegel Florencia et al.

[Automatic Numerical Tsunami Initial conditions: on-the-Fly rupture Areas and earthquake Scenarios (ANTI-FASc)](https://github.com/antonioscalaunina/ANTI-FASc): software enabling the fast computation of large ensembles of slip distributions on complex non-planar fault interfaces such as the subducting plates. An associated paper is [Probabilistic tsunami forecasting for early warning](https://www.nature.com/articles/s41467-021-25815-w), by J. Selva et al., Nature Communications (2021).

[Anura3D_OpenSource](https://github.com/Anura3D/Anura3D_OpenSource): numerical modelling of large deformations and soil–water–structure interaction using the material point method (MPM)

[Aquatic EcoDynamics (AED) Suite](https://github.com/AquaticEcoDynamics/libaed-water): collection of community-driven libraries of modules and algorithms for simulation of "aquatic ecodynamics" - water quality, aquatic biogeochemsitry, biotic habitat and aquatic ecosystem dynamics. Liaed-water is the core library of water biochemistry modules, libaed-bentic is a collection of benthic layer modules, and libaed-demo is a set of examples for developing modules.

[Aquatic Optics Monte Carlo Model (AOMC)](https://github.com/mgimond/aomc): simulates the propagation of light in an optically shallow, vertically heterogeneous aquatic medium, by Manny Gimond

[AtChem2](https://github.com/AtChem/AtChem2): modelling tool for atmospheric chemistry. It is primarily designed to use the Master Chemical Mechanism (MCM), but it can be used with any general set of chemical reactions.

[atmos](https://github.com/VirtualPlanetaryLaboratory/atmos): package containing two atmospheric models, along with scripts to couple them together, from VirtualPlanetaryLaboratory

[AxiSEM](https://github.com/geodynamics/axisem): parallel spectral-element method to solve 3D wave propagation in a sphere with axisymmetric or spherically symmetric visco-elastic, acoustic, anisotropic structures, by Martin van Driel et al.

[axitra](https://github.com/coutanto/axitra): numerical modelling of seismic wave propagation in 3D with flat layer models, associated with the following [paper](https://academic.oup.com/gji/article/128/3/676/675790): F. Cotton and Coutant O., 1997, Dynamic stress variations due to shear faults in a plane-layered medium, GEOPHYSICAL JOURNAL INTERNATIONAL,Vol 128, 676-688

[beamforming](https://github.com/jdassink/beamforming): seismo-acoustic array processing routines, by Jelle Assink. An associated paper is [Fast Frequency‐Wavenumber Analysis and Fisher Signal Detection in Real‐Time Infrasonic Array Data Processing](https://academic.oup.com/gji/article/26/1-4/279/587029) (1971), by Smart, E. and Flinn, E. A., Geophysical Journal of the Royal Astronomical Society, 26: 279-284.

[Bergen Layered Ocean Model (BLOM)](https://github.com/NorESMhub/BLOM): ocean component of the Norwegian Earth System Model. Includes the ocean biogeochemistry model iHAMOCC.

[BIOME4](https://github.com/jedokaplan/BIOME4): equilibrium global vegetation model associated with paper [Climate change and Arctic ecosystems: 2. Modeling, paleodata-model comparisons, and future projections](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2002JD002559), by Jed O. Kaplan et al., <i>Journal of Geophysical Research-Atmospheres</i> (2003)

[Biome Ecological strategy simulator (BiomeESS)](https://github.com/wengensheng/BiomeESS): model in which vegetation is represented as plant functional types sampled from high dimensional spaces of combined plant traits that can consistently coexist in plant individuals. Reference: Weng, E., Dybzinski, R., Farrior, C. E., and Pacala, S. W.: "Competition alters predicted forest carbon cycle responses to nitrogen availability and elevated CO2: simulations using an explicitly competitive, game-theoretic vegetation demographic model", Biogeosciences, 16, 4577–4599, https://doi.org/10.5194/bg-16-4577-2019, 2019.

[boast3-revived](https://github.com/jaimeambrus/boast3-revived): three-dimensional, three-phase black-oil reservoir simulator written in Fortran 77 for the U.S. Department of Energy, ported to work with gfortran and LLVM flang on Linux and Windows, by Jaime Ambrus

[buoyant-tracers](https://github.com/jmeach97/buoyant-tracers): code for buoyant tracer simulations, by jmeach97

[Calypso](https://github.com/geodynamics/calypso): performs magnetohydrodynamics (MHD) simulation in a rotating spherical shell, modeled as Boussinesq fluid driven by thermal or compositional buoyancy, by Hiro Matsui

[caneill-et-al-JPO-nemo-transition-zone](https://github.com/rcaneill/caneill-et-al-JPO-nemo-transition-zone): code associated with paper Caneill, R., Roquet, F., Madec, G., and Nycander, J. (2022). [The polar transition from alpha to beta regions set by a surface buoyancy flux inversion.](https://journals.ametsoc.org/configurable/content/journals$002fphoc$002f52$002f8$002fJPO-D-21-0295.1.xml?t:ac=journals%24002fphoc%24002f52%24002f8%24002fJPO-D-21-0295.1.xml), Journal of Physical Oceanography.

[Catchment-based Macro-scale Floodplain (CaMa-Flood)](https://github.com/global-hydrodynamics/CaMa-Flood_v4): simulates the hydrodynamics in continental-scale rivers, from global-hydrodynamic. The entire river networks of the world are discretized to the hydrological units named unit-catchments for achieving efficient flow computation at the global scale.

[CDFTOOLS](https://github.com/meom-group/CDFTOOLS): analysis and diagnostics on NEMO ocean model output, from meom-group

[cdss-app-statemod-fortran](https://github.com/OpenCDSS/cdss-app-statemod-fortran): StateMod water allocation model, which is part of Colorado's Decision Support Systems (CDSS)

[celltrack](https://github.com/lochbika/celltrack): finds continuous cells in 2D fields and tracks them in time. The primary use case is rain cell tracking. Related paper: Lochbihler, K., Lenderink, G., and Siebesma, A. P. (2017), The spatial extent of rainfall events and its relation to precipitation scaling, Geophys. Res. Lett., 44, 8629– 8636, doi:10.1002/2017GL074857.

[CE-QUAL-W2](https://github.com/EnvironmentalSystems/CE-QUAL-W2): two‐dimensional (2D), longitudinal/vertical, hydrodynamic water quality (WQ) model, by TSteissberg and hsteissberg. Because the model assumes lateral homogeneity, it is especially suited for relatively long and narrow waterbodies exhibiting longitudinal and vertical water quality gradients.

[CFMIP (Cloud Feedbacks Model Intercomparison Project) Observation Simulator Package (COSP)](https://github.com/CFMIP/COSPv2.0): takes the models representation of the atmosphere and simulates the retrievals for several passive (ISCCP, MISR and MODIS) and active (CloudSat (radar) and CALIPSO (lidar)) sensors

[cgfd-lab](https://github.com/dongli/cgfd-lab): demonstrations for teaching computational geophysical fluid dynamics, by dongli. Has code for classic or practical advection schemes: FTCS, Upwind, Beam-Warming, Lax-Wendroff, Fromm, Leap-frog, Crank-Nicolson, TSPAS, MPDATA, WENO, FFSL, Semi-Lagrangian.

[Chemistry Across Multiple Phases: CAMP](https://github.com/open-atmos/camp): multi-phase chemistry treatment for atmospheric models. Reference: M. Dawson, C. Guzman, J. H. Curtis, M. Acosta, S. Zhu, D. Dabdub, A. Conley, M. West, N. Riemer, and O. Jorba (2021), Chemistry Across Multiple Phases (CAMP) version 1.0: An Integrated multi-phase chemistry model, in preparation

[CICE Consortium sea-ice model](https://github.com/CICE-Consortium/CICE): computationally efficient model for simulating the growth, melting, and movement of polar sea ice

[climber-x](https://github.com/cxesmc/climber-x): comprehensive fast Earth System Model, designed to simulate the evolution of the Earth system on time scales ranging from decades to glacial-interglacial cycles.
An associated paper is [Glacial inception through rapid ice area increase driven by albedo and vegetation feedbacks](https://cp.copernicus.org/articles/20/597/2024/), by Matteo Willeit et al., Climate of the Past (2024).

[CLM-Microbe](https://github.com/email-clm/CLM-Microbe): modeling work within the Ecological Modeling and Integration Laboratory at SDSU. One publication is [Substrate and environmental controls on microbial assimilation of soil organic carbon: a framework for Earth system models](https://onlinelibrary.wiley.com/doi/10.1111/ele.12254).

[ClusterIn](https://github.com/tolenius/ClusterIn): add-on for aerosol microphysics models for explicitly simulating the dynamics of particle formation from vapors. Associated paper: [Role of gas–molecular cluster–aerosol dynamics in atmospheric new-particle formation](https://www.nature.com/articles/s41598-022-14525-y), by Tinja Olenius & Pontus Roldin, Scientific Reports volume 12, Article number: 10135 (2022).

[cms2d](https://github.com/erdc/cms2d): coastal modeling system that couples a wave, circulation, and morphology model together to get better predictions in the near-shore, by Mitchell Brown et al.

[CoastalApp](https://github.com/noaa-ocs-modeling/CoastalApp): modeling framework for coastal applications and regional forecasts, from NOAA's Office of Coast Survey. It consists of coupled modeling components that link the atmospheric, ocean and terrestrial realms under one common framework.

[Coastal Generalized Ecosystem Model (CGEM)](https://github.com/USEPA/CGEM): biogeochemical model designed to address eutrophication, dissolved oxygen, and acidification dynamics in coastal and freshwater ecosystems, by Cody Simmons and Wilson Melendez. It simulates biogeochemical processes regulating carbon, oxygen, nutrients, phytoplankton, and zooplankton, and includes numerous model formulations and variable phytoplankton functional types that can be modified based on site specific model requirements.

[Community Atmosphere Biosphere Land Exchange model (CABLE)](https://github.com/CABLE-LSM/CABLE): land surface model, used to calculate the fluxes of momentum, energy, water and carbon between the land surface and the atmosphere and to model the major biogeochemical cycles of the land ecosystem, by Claire Carouge et al.

[Community Data Models for Earth Prediction Systems (CDEPS)](https://github.com/ESCOMP/CDEPS): NUOPC-compliant data components along with ESMF-based share code that enables new capabilities in selectively removing feedbacks in coupled model systems

[Community Fire Behavior Model (fire_behavior)](https://github.com/NCAR/fire_behavior): simulates the evolution of wildland fires, by Pedro Jimenez Munoz et al.

[Community Ice Sheet Model (CISM)](https://github.com/ESCOMP/CISM): land ice model designed to be used as part of an Earth-system model or as a stand-alone model

[Community Multiscale Air Quality Model (CMAQ) of US EPA](https://github.com/USEPA/CMAQ): combines current knowledge in atmospheric science and air quality modeling with multi-processor computing techniques in an open-source framework to deliver fast, technically sound estimates of ozone, particulates, toxics, and acid deposition.

[ComPASS](https://github.com/BRGM/ComPASS): open, evolutive platform for hydrothermal modeling, by Simon-Lopez et al. It implements state of the art numerical scheme to discretize multiphase Darcean flows on generic unstructured meshes.

[compute_fsle_ftlv](https://github.com/dcortales/compute_fsle_ftlv): module for computation of Lagrangian trajectories, Finite-Time Lagrangian Vorticity (FTLV) and Finite-Size Lyapunov Exponents (FSLE), by Diego Cortes Morales and Ismael Hernandez Carrasco

[ConductivitySolver](https://github.com/Mirko-okriM/ConductivitySolver): code associated with paper [Validation suite for numerical solvers calculating effective thermal conductivity in porous media](https://www.sciencedirect.com/science/article/abs/pii/S0926985121000707), by Mirko Siegert et al., Journal of Applied Geophysics (2021)

[ConMan](https://github.com/geodynamics/conman): finite element program for the solution of the equations of incompressible, infinite-Prandtl number convection in two dimensions, by Scott King et al.

[Continuous Runoff and Erosion Hillslope model with DYnamic Surface properties (CREHDYS)](https://github.com/timoclement/CREHDYS): an associated thesis is [Effectiveness of conservation cropping practices in mitigating runoff, soil erosion, and pesticide surface losses in Northwestern Europe](https://dial.uclouvain.be/pr/boreal/object/boreal:299341), by Timothée Clement

[coordinates](https://github.com/alex-robinson/coordinates): manage grids and arbitrary sets of points, including interpolation and mapping between different coordinate systems, by alex-robinson. It also contains several helper modules that are useful generally for the manipulation of sets of points and grids.

[CoulombAnalysis](https://github.com/jjwangw/CoulombAnalysis): computes Coulomb stress changes induced by earthquakes, by jjwangw

[Coupled-Ocean-Atmosphere-Wave-Sediment Transport (COAWST) Modeling System](https://github.com/jcwarner-usgs/COAWST): combines many sophisticated systems that each provide relative earth-system components necessary to investigate the dynamics of coastal storm impacts. Specifically, the COAWST Modeling System includes an ocean component—Regional Ocean Modeling System (ROMS); atmosphere component—Weather Research and Forecast Model (WRF), hydrology component- WRF_Hydro; wave components—Simulating Waves Nearshore (SWAN), WAVEWATCHIII, and InWave; a sediment component—the USGS Community Sediment Models; and a sea ice model.

[Coupled Water Balance and Vegetation Optimality Model (VOM)](https://github.com/schymans/VOM): predicts vegetation water use based on meteorological information, soils and topography only, without the need for prescribing site-specific vegetation properties or calibration against observed fluxes, by Stan Schymanski et al.

[cshore](https://github.com/erdc/cshore): predicts beach evolution over the nearshore region, from US Army Engineer Research and Development Center. The combined wave and current model operates under the assumption of longshore uniformity and includes the effects of a wave roller and quadratic bottom shear stress.

[CVMix-src](https://github.com/CVMix/CVMix-src): robust and flexible library for parameterizing ocean vertical mixing processes, by Michael Levy et al.

[DALEC-Grass](https://github.com/GCEL/DALEC-Grass): development of the Data Assimilation Linked Ecosystem Carbon (DALEC) model that simulates carbon (C) dynamics in managed grassland ecosystems, from the Global Change Ecology Lab

[Data Interpolating Empirical Orthogonal Functions (DINEOF)](https://github.com/aida-alvera/DINEOF): EOF-based method to fill in missing data from geophysical fields, such as clouds in sea surface temperature. For more information on how DINEOF works, please refer to Alvera-Azcarate et al (2005) and Beckers and Rixen (2003).

[Data-Interpolating Variational Analysis (DIVA)](https://github.com/gher-uliege/DIVA): spatial interpolation of data (analysis) in an optimal way, comparable to optimal interpolation (OI), by Sylvain Watelet et al. In comparison to OI, it takes into account coastlines, sub-basins and advection.

[DC](https://github.com/ejimeneztejero/DC): code associated with paper [Downward continuation of marine seismic reflection data: an undervalued tool to improve velocity models](https://academic.oup.com/gji/article/230/2/831/6539333), by Clara Estela Jimenez-Tejero et al., Geophysical Journal International (2022)

[DC3D.f90](https://github.com/hydrocoast/DC3D.f90): calculates displacement and its space derivative at an arbitrary point on the surface or inside of the semi-infinite medium due to a point source (DC3D0) or a finite rectangular fault (DC3D) based on the formulation by Okada (1992) [Bull. Seism. Soc. Am., 82, 1018-1040]. Translated to free source form by Takuya Miyashita.

[D-Claw](https://github.com/geoflows/D-Claw): numerical software for modeling granular-fluid flows. It is built on top of Clawpack (clawpack.org), and is an extension and generalization of the shallow-water code GeoClaw (geoclaw.org), which includes algorithms for general shallow earth-surface flows.

[defmod-swpc](https://github.com/Chunfang/defmod-swpc): fault rupture (defmod) and wave propagation (swpc), by Chunfang

[dep](https://github.com/dailyerosion/dep): Iowa State University Daily (Soil) Erosion Project

[Decision Support System for Agrotechnology Transfer Cropping System Model (dssat-csm-os)](https://github.com/DSSAT/dssat-csm-os): crop simulation models for over 42 crops. The crop simulation models simulate growth, development and yield as a function of the soil-plant-atmosphere dynamics.

[dgswem](https://github.com/foci/dgswem): Discontinuous Galerkin Shallow Water Equation Model, by Dylan Wood et al.

[Diagenetic_model_LHeureux_2018](https://github.com/astro-turing/Diagenetic_model_LHeureux_2018): code by Johannes Hidding et al. for the model of the paper [Diagenetic Self-Organization and Stochastic Resonance in a Model of Limestone-Marl Sequences](https://onlinelibrary.wiley.com/doi/10.1155/2018/4968315), by Ivan L'Heureux, Geofluids (2018)

[DiallelX](https://github.com/ShiroHirano/DiallelX): approximates Network Cross-Correlation coefficients (NCCs) among multiple continuous records and template waveforms observed at multiple seismic stations, by Shiro Hirano. The results, relatively less accurate but sufficient to find new seismic events, are obtained several-fold faster than a conventional scheme.

[domain-tools](https://github.com/COSIMA/domain-tools): code and tools to edit and manipulate ocean model grids and topographies, from COSIMA

[DSM Kernel Suite](https://github.com/IPGP/DSM-Kernel): calculates 3D finite frequency Fréchet sensitivity kernels (or 3D waveform partial derivatives) for 1D reference Earth models using Direct Solution Method, by Nobuaki Fuji et al. It consists of forward and back propagated strain Green's function calculation in a 2D plane, cross correlations of forward and back propagated wavefields to obtain sensitivity kernels.

[DSMsynTI-mpi](https://github.com/UT-GlobalSeismology/DSMsynTI-mpi): software for computing synthetic seismograms in spherically symmetric, transversely isotropic (TI) media using the Direct Solution Method (DSM), from the [Global Seismology Group of the University of Tokyo](https://utglobalseismology.org/en/member/). An associated paper is [Complete synthetic seismograms up to 2 Hz for transversely isotropic spherically symmetric media](https://academic.oup.com/gji/article/164/2/411/776381), by Kenji Kawai et al., Geophysical Journal International (2006).

[Dynamically Simple Model of Atmospheric Chemical Complexity (DSMACC)](https://github.com/barronh/DSMACC): tropospheric chemistry box model designed to help understand the composition of the troposphere in a flexible and friendly manner. It is written to address a range of problems ranging from calculating the expected concentrations of atmospheric radicals to comparing chemistry schemes.

[Earth_ABL_model](https://github.com/RichardDavy84/Earth_ABL_model): E-epsilon-tau turbulence closure model for the atmospheric boundary layer of Earth, by Einar Orn Olason et al.

[EarthMesh](https://github.com/zhongwangwei/EarthMesh): unstructured mesh generation tool for land surface, ocean, and atmospheric models, such as CoLM2024, by Zhongwang Wei

[Earth System Modeling Framework (ESMF)](https://github.com/esmf-org/esmf): suite of software tools for developing high-performance, multi-component Earth science modeling applications, by Gerhard Theurich et al.

[ECCOv4-Configurations](https://github.com/ECCO-GROUP/ECCO-v4-Configurations): documentation and model configuration files for official releases of the ECCO version 4 ocean and sea-ice state estimates, by Ou Wang et al. Model configuration files allow users to reproduce the state estimate or conduct new simulation experiments.

[EcoSLIM](https://github.com/reedmaxwell/EcoSLIM): Lagrangian, particle-tracking code that simulates advective and diffusive movement of water parcels, by Reed Maxwell et al. This code can be used to simulate age, diagnose travel times, source water composition and flowpaths.

[Ecosystem Demography Biosphere Model (ED2)](https://github.com/EDmodel/ED2): integrated terrestrial biosphere model incorporating hydrology, land-surface biophysics, vegetation dynamics, and soil carbon and nitrogen biogeochemistry

[EddyPro](https://github.com/LI-COR/eddypro-engine): processes eddy covariance data, by LI‑COR Biosciences. It computes fluxes of water vapor (evapotranspiration), carbon dioxide, methane, other trace gases, and energy with the Eddy Covariance method.

[elfe3D](https://github.com/emsig/elfe3D): 3D forward modelling code that can simulate electric and magnetic field responses from frequency-domain controlled-source electromagnetic setups, associated with the paper [Efficient goal-oriented mesh refinement in 3-D finite-element modelling adapted for controlled source electromagnetic surveys](https://academic.oup.com/gji/article/227/3/1624/6317613), by Paula Rulff et al., Geophysical Journal International (2021)

[ENCflow](https://github.com/ENCflow/ENCflow): program to solve surface-water phenomena seamlessly on a single grid — from river flooding, storm surge, and tsunami run-up to rainfall–runoff, groundwater, sediment, water quality, snow, glaciers, and landscape evolution, associated with paper [An eight-neighborhood connected collocated grid scheme for overland flow simulation](https://www.jstage.jst.go.jp/article/hrl/20/2/20_113/_article), by Tsuyoshi Tada, Hydrological Research Letters (2026)

[Environmental Fluid Dynamics Code (EFDC+)](https://github.com/dsi-llc/EFDCPlus8.5): multifunctional surface water modeling engine that includes hydrodynamic, sediment-contaminant, and eutrophication components designed to simulate aquatic systems in one, two, and three dimensions

[Eulerian Level set Model of FIRE Spread (ELMFIRE)](https://github.com/lautenberger/elmfire): operational wildland fire spread model, by Chris Lautenberger et al. Some of its common applications include forecasting spread of fires in real time, reconstructing spread of historical fires, quantifying landscape-scale potential fire behavior potential, and estimating annual burn probability and fire severity

[EWSMod-2D](https://github.com/lanl/ews): code for modeling 2D elastic-wave sensitivity propagation and computing the spatial distribution of elastic-wave sensitivity energies in a heterogeneous model, which can be used for optimal design of time-lapse seismic monitoring surveys. A related book chapter is [Elastic-Wave Sensitivity Propagation for Optimal Time-Lapse Seismic Survey Design](https://agupubs.onlinelibrary.wiley.com/doi/10.1002/9781119156871.ch7), by Kai Gao et al., from the book [Geophysical Monitoring for Geologic Carbon Storage](https://agupubs.onlinelibrary.wiley.com/doi/book/10.1002/9781119156871) (2022).

[exascale Subsurface Transport Over Multiple Phases (eSTOMP-WR)](https://github.com/pnnl/eSTOMP-WR): highly scalable (parallel), general-purpose tool for simulating subsurface flow and reactive transport in variably saturated geologic media, from Pacific Northwest National Laboratory (PNNL)

[EXSIM](https://github.com/GFZ-Centre-for-Early-Warning/exsim): stochastic finite-fault program, as modified by Karen Assatourians and Gail Atkinson. Associated paper: [Stochastic Finite-Fault Modeling Based on a Dynamic Corner Frequency (2005)](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/95/3/995/103115/Stochastic-Finite-Fault-Modeling-Based-on-a),  Bulletin of the Seismological Society of America

[External Drift Kriging (EDK)](https://github.com/mhm-ufz/EDK): program from the Helmholtz Centre for Environmental Research. An associated paper is Zink, M., R. Kumar, M. Cuntz, and L. Samaniego (2017), [A high-resolution dataset of water fluxes and states for Germany accounting for parametric uncertainty](https://github.com/mhm-ufz/EDK), Hydrol. Earth Syst. Sci., 21(3), 1769–1790, doi:10.5194/hess-21-1769-2017.

[EQdyna](https://github.com/dunyuliu/EQdyna): parallel finite element software to simulate earthquake spontaneous dynamic rupture, seismic wave propagation and high frequency deterministic ground motions, by Dunyu Liu. It focuses on simulating earthquakes on geometrically complex fault systems with other heterogeneities in mind.

[European Regional Seas Ecosystem Model (ERSEM)](https://github.com/pmlmodelling/ersem): marine ecosystem model that describes the biogeochemical cycling of carbon, nitrogen, phosphorus, silicon, oxygen and iron through pelagic and benthic ecosystems.

[FastIsostasy](https://github.com/palma-ice/FastIsostasy): model that regionally computes the glacial isostatic adjustment (GIA), as described in [Swierczek-Jereczek et al.](https://egusphere.copernicus.org/preprints/2023/egusphere-2023-2869/) (2024). It approximates the gravitational response, accounts for the resulting heterogeneity of the sea-surface height and computes the evolution of masks (continent, ocean, floating ice, grounded ice), as well as the load anomalies applied upon the solid Earth.

[Fast Shallow Landslide Assessment Model (fslam)](https://github.com/EnGeoModels/fslam): applies the infinite slope theory at regional scale to identify potentially unstable areas, by Marcel Hürlimann and Vicente Medina, part of the SMuCPhy (Slope mass-wasting under climate change) project

[fastscapelib-fortran](https://github.com/fastscape-lem/fastscapelib-fortran): Fortran (+ Python bindings) library of efficient algorithms for landscape evolution modeling, by Benoit Bovy et al.

[fd3d_tsn_pt](https://github.com/fgallovic/fd3d_tsn_pt): earthquake dynamic source inversion by parallel tempering, by fgallovic and valelu

[FDFK2D](https://github.com/YoushanLiu/FDFK2D): efficient two-dimensional teleseismic wavefield hybrid simulation method for receiver function analysis, by Youshan Liu. An associated paper is [Underthrusting of Tarim Lower Crust Beneath the Tibetan Plateau Revealed by Receiver Function Imaging](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2024GL108220), by Chenglong Wu et al., Geophysical Research Letters (2024).

[FEOTS](https://github.com/lanl/FEOTS): Fast Equilibration of Ocean Tracers, by Joe Schoonover et al.

[FE-Project](https://github.com/ywkawai/FE-Project): library for dynamical cores of atmosphere and ocean models with discontinuous Galerkin finite element method, by ywkawai

[Finite Element Heat and Mass Transfer Code: FEHM](https://github.com/lanl/FEHM): simulates groundwater and contaminant flow and transport in deep and shallow, fractured and un-fractured porous media throughout the US DOE complex. FEHM has been used in projects of national interest including Environmental Remediation of the Nevada Test Site, the LANL Groundwater Protection Program, geologic CO2 sequestration, Enhanced Geothermal Energy (EGS) programs, Oil and Gas production, Nuclear Waste Isolation, and Arctic Permafrost.

[Finite Volume Community Ocean Model (FVCOM)](https://github.com/FVCOM-GitHub/FVCOM): designed to explore and simulate the physical, biological, geological, and chemical interaction processes over estuarine to global scales, particularly for regions characterized by irregular complex coastlines, islands, inlets, creeks, inter-tidal zones, and steep bottom topography, from the Marine Ecosystem Dynamics Modeling Laboratory.

[Flexible Snow Model (FSM2)](https://github.com/RichardEssery/FSM2): multi-physics energy balance model of snow accumulation and melt, extending the Factorial Snow Model with additional physics, driving and output options. An associated preprint is [A Flexible Snow Model (FSM 2.1.0) including a forest canopy](https://egusphere.copernicus.org/preprints/2024/egusphere-2024-2546/), by Richard Essery et al., <i>EGUsphere</i> (2024).

[flexwin](https://github.com/geodynamics/flexwin): automates the time-window selection problem for seismologists, by Alessia Maggi. It operates on pairs of observed and synthetic single component seismograms, defining windows that cover as much of a given seismogram as possible, while avoiding portions of the waveform that are dominated by noise.

[FlowSieve_Fortran](https://github.com/raickhr/FlowSieve_Fortran): code for performing coarse-graining operations on a spherical surface. The approach is based on the methodology presented in the paper [Convolutions on the Sphere: Commutation with Differential Operators](https://link.springer.com/article/10.1007/s13137-019-0123-9), by Hussein Aluie, GEM - International Journal on Geomathematics, 10(1), 2019.

[FMTT_Parallel](https://github.com/nqdu/FMTT_Parallel): parallel version of [FMTT](http://www.iearth.org.au/codes/FMTT): Fast Marching Teleseismic Tomography, from nqdu

[Foam-emissivity-model](https://github.com/1998XIEY/Foam-emissivity-model): estimates the emissivity of sea foam at the microwave frequencies using a two-stream approximation radiative transfer model, associated with the paper [Physically Based Simulations of Foam-Covered Ocean Emission at Microwave Frequencies](https://ieeexplore.ieee.org/abstract/document/10770237), by Yuchen Xie et al., IEEE Transactions on Geoscience and Remote Sensing (2024)

[ForAdjoint](https://github.com/xumi1993/ForAdjoint): high-performance library for calculating adjoint sources in seismic waveform inversion, providing efficient implementations of various misfit functions and their corresponding adjoint sources, by Mijian Xu

[ForestVegetationSimulator (FVS)](https://github.com/USDAForestService/ForestVegetationSimulator): family of individual-tree, distance-independent, forest growth simulation models, from the [USDA Forest Service](https://www.fs.usda.gov/). It can simulate a wide range of silvicultural treatments for most major forest tree species, forest types, and stand conditions.

[ForRF](https://github.com/xumi1993/ForRF): time iterative deconvolution of receiver functions, by Mijian Xu, obtaining results close to [Seispy](https://github.com/xumi1993/seispy)

[fortrangis](https://github.com/ARPA-SIMC/fortrangis): collection of Fortran interfaces to some common Open Source GIS (Geographic Information System) software libraries, plus some more Fortran-specific tools, from ARPA-SIMC. The libraries interfaced at the moment are Shapelib, GDAL, Proj and ReadOSM.

[Fortran FROzen Ground model (FROG)](https://github.com/dmr-dj/FROG): re-implementation of the initial VAMPER Ground Temperature Model that been expanded to include cryoturbation of carbon in the soil, by Didier M. Roche et al.

[Fortran Tools For Soil Science Modeling](https://github.com/SIADSiM/FortranToolsForSoilScienceModeling): collection of scientific routines for soil science modeling, by Si Mokrane Siad. The modules focus on key processes such as soil moisture balance, infiltration, temperature dynamics, nutrient cycling, and soil respiration.

[Framework for Aquatic Biogeochemical Models (FABM)](https://github.com/fabm-model/fabm): Fortran 2003 programming framework for biogeochemical models of marine and freshwater systems

[Functionally Assembled Terrestrial Ecosystem Simulator (FATES)](https://github.com/NGEET/fates): numerical terrestrial ecosystem model from NGEET

[FUNWAVE-TVD](https://github.com/fengyanshi/FUNWAVE-TVD): Total Variation Diminishing (TVD) version of the fully nonlinear Boussinesq wave model (FUNWAVE) developed by Shi et al. (2012), by fengyanshi

[fwin](https://github.com/tktmyd/fwin): module for reading seismic waveform data in [WIN](https://wwweic.eri.u-tokyo.ac.jp/WIN/) and WIN32 formats, by Takuto Maeda

[GCHP](https://github.com/geoschem/GCHP): global 3-D model of atmospheric chemistry driven by meteorological input from the Goddard Earth Observing System (GEOS) of the NASA Global Modeling and Assimilation Office, from geoschem

[gemini3d](https://github.com/gemini3d/gemini3d): ionospheric fluid electrodynamic model

[Genetic-Algorithm-for-Causeway-Modification](https://github.com/stevenmeyersusf/Genetic-Algorithm-for-Causeway-Modification): prototypes a genetic algorithm (GA) coupled to a numerical estuarine circulation model of Old Tampa Bay, FL (OTB), by Steven D. Meyers and Mark E. Luther. The GA is designed to generate modifications (cut-throughs) of causeways in OTB and rank them based on their impact on modeled hydrodynamic flushing.

[General Ocean Turbulence Model](https://github.com/gotm-model/code): one-dimensional water column model for marine and limnological applications. It is coupled to a choice of traditional as well as state-of-the-art parameterisations for vertical turbulent mixing.

[geoclaw](https://github.com/clawpack/geoclaw): specialized version of some Clawpack and AMRClaw routines that have been modified to work well for certain geophysical flow problems. Currently the focus is on 2d depth-averaged shallow water equations for flow over varying topography.

[geoflac](https://github.com/tan2/geoflac): code for lithospheric scale geodynamics, by Eh Tan et al.

[geotiff-fortran](https://github.com/ramespada/geotiff-fortran): GeoTIFF reader module by Ramiro A. Espada. GeoTIFF is based on the TIFF format and is used as an interchange format for georeferenced raster imagery.

[GFDS2026](https://github.com/mxd45za/GFDS2026): CUDA Fortran branch of the [Fire Dynamics Simulator (FDS)](https://github.com/firemodels/fds) for NVIDIA GPUs, by Xiao Xinming. It calculates three-dimensional low-Mach-number flow, multi-species transport, combustion, thermal radiation, and wall heat transfer.

[geodesic-fortran](https://github.com/jacobwilliams/geodesic-fortran): library to solve geodesic problems on a planetary body (e.g., the Earth), by Jacob Williams

[geographiclib-fortran](https://github.com/geographiclib/geographiclib-fortran): library to solve geodesic problems on an ellipsoid model of the earth, documented in [Algorithms for geodesics](https://link.springer.com/article/10.1007/s00190-012-0578-z), by C. F. F. Karney, J. Geodesy 87(1), 43–55 (2013)

[gflow1](https://github.com/USEPA/gflow1): analytic element groundwater solver by Henk M. Haitjema. It solves steady state groundwater flow in a single aquifer, with support for conjunctive groundwater/surface water solutions, and interface seawater intrusion solutions. 

[GIMPM-SSA-Damage](https://github.com/alex-huth/GIMPM_SSA_Damage): Generalized Interpolation Material Point Method for the Shallow Shelf Approximation of ice flow with Damage, by Alex Huth.

[ginette](https://github.com/agnes-riviere/ginette): model for saturated-unsaturated, variable-density ground-water flow with solute or energy transport, by agnes-riviere et al. It is a 2-D variably saturated groundwater flow model with integrated 1-D surface flow for the stream.

[Global Carbon Assimilation System (GCASv2)](https://github.com/GuoyuanLv/GCASv2): atmospheric inversion system described in the paper [Regional CO₂ fluxes from 2010 to 2015 inferred from GOSAT XCO₂ retrievals using a new version of the Global Carbon Assimilation System](https://acp.copernicus.org/articles/21/1963/2021/), by Fei Jiang et al., <i>Atmospheric Chemistry and Physics</i> (2021)

[Global Ionosphere Thermosphere Model (GITM)](https://github.com/aaronjridley/GITM): 3D model of the upper atmosphere, by Aaron Ridley et al. GITM solves for the coupled continuity, momentum and energy equations of the neutrals and ions.

[GOCART](https://github.com/GEOS-ESM/GOCART): aerosol model including process library and framework interfaces (MAPL, NUOPC, and CCPP), from Goddard Earth Observing System - Earth System Modeling

[graded](https://github.com/klkuhlm/graded): Python and Fortran programs for evaluating the flow solution to a borehole in a gradent material, associated with the paper [Generalized Solution for Double-Porosity Flow Through a Graded Excavation Damaged Zone](https://link.springer.com/article/10.1007/s11004-024-10143-8), by Kristopher L. Kuhlman, Mathematical Geosciences (2024)

[gravity-modelling-with-polynomial-density](https://github.com/Yonfou/gravity-modelling-with-polynomial-density): 3D Large-scale Gravitational Modelling Based on Tesseroids with a Polynomial Density of Arbitrary Degree in depth, by Fang Ouyang and Longwei Chen

[gravmod3d](https://github.com/ofmla/gravmod3d): 3D forward modeling of bodies discretized by rectangular prisms with parabolic density contrast, an implementation by Oscar Mojica of the three-dimensional gravity modeling with parabolic density contrast presented in the paper [3-D forward gravity modeling of basement interfaces above which the density contrast varies continuously with depth](https://www.sciencedirect.com/science/article/abs/pii/S0098300401000802) by V. Chakravarthi et al., Computers & Geosciences (2002)

[Grid-point Multiple-Conservation dynamical cORE (GMCORE)](https://github.com/LASG-GAMIL/GMCORE): dynamical core for solving geophysical fluid equations on the sphere with conservative finite difference methods, by Li Dong and Jianghao Li 

[GR4-StateSpace](https://github.com/hydroGR/GR4-StateSpace): state-space version of a lumped rainfall-runoff model. Associated paper: Santos, L., Thirel, G., and Perrin, C., (2018), [Continuous state-space representation of a bucket-type rainfall-runoff model: a case study with the GR4 model using state-space GR4 (version 1.0)](https://gmd.copernicus.org/articles/11/1591/2018/), Geosci. Model Dev., 11, 1591-1605

[GrowClust](https://github.com/dttrugman/GrowClust): program for the relative relocation of earthquake hypocenters based on waveform cross-correlation data, by dttrugman and sean0921

[GROWTH-23](https://github.com/josefern/GROWTH-23): integrated code for inversion of complete Bouguer gravity anomaly or temporal gravity changes, by Jose Fernandez

[GROWTH_3.0](https://github.com/josefern/GROWTH_3.0_software): 3-D gravity inversion tool based on exploration of model possibilities. Associated paper: Camacho, A.G. and Fernandez, J. (2019). [Modeling 3D free-geometry volumetric sources associated to geological and anthropogenic hazards from space and terrestrial geodetic data](https://www.mdpi.com/2072-4292/11/17/2042). Remote Sens., 11(17), 2042    
[GSFLOW](https://github.com/rniswon/gsflow_v2): coupled Groundwater and Surface-water FLOW model based on the integration of the USGS Precipitation-Runoff Modeling System (PRMS-V) and the USGS Modular Groundwater Flow Model (MODFLOW-2005 and MODFLOW-NWT), by Steve Regan et al.

[GSW-Fortran](https://github.com/TEOS-10/GSW-Fortran): Gibbs-SeaWater Oceanographic Toolbox in Fortran, by Glenn Hyland et al.

[gufm1-webservice](https://github.com/martinrehfeld/gufm1-webservice): four centuries of geomagnetic secular variation from historical records. This Fortran-backed webservice by Martin Rehfeld provides an interface to the [gufm1](https://royalsocietypublishing.org/doi/10.1098/rsta.2000.0569) model as published by Andrew Jackson, Art R. T. Jonkers and Matthew R. Walker.

[Halfspace deformation (hdef)](https://github.com/mherman09/Hdef): forward calculation of displacements, strains, and stresses in an elastic half-space. The sources are fault slip models, using the solutions derived in Okada (1992) and in Meade (2007).

[HarmonicanalysisTideLoad](https://github.com/zcyphygeodesy/HarmonicanalysisTideLoad): codes for spherical harmonic analysis on tidal constants and modelling, by Chuanyin Zhang. The author has many other codes for geodesy.

[Harmonized Emissions Component (HEMCO)](https://github.com/geoschem/HEMCO): computing (atmospheric) emissions from different sources, regions, and species on a user-defined grid, from geoschem. It can combine, overlay, and update a set of data inventories ('base emissions') and scale factors, as specified by the user through the HEMCO configuration file.

[hashwrap](https://github.com/mikehagerty/hashwrap): Python wrapper by Mike Hagerty of [HASHv1.2 Fortran library](https://www.usgs.gov/node/279393). An associated paper is Hardebeck, Jeanne L. and Peter M. Shearer, [Using S/P Amplitude Ratios to Constrain the Focal Mechanisms of Small Earthquakes](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/93/6/2434/120968/Using-S-P-Amplitude-Ratios-to-Constrain-the-Focal), Bulletin of the Seismological Society of America, 93, 2434-2444, (2003).

[HAZ](https://github.com/abrahamson/HAZ): Probabilistic Seismic Hazard Analysis, by Norm Abrahamson

[hbi](https://github.com/sozawa94/hbi): multi-dimensional earthquake cycle simulation code based on Boundary Element Method with H-matrices, associated with the paper by So Ozawa, Akihiro Ida, Tetsuya Hoshino, Ryosuke Ando (2023), [Large-scale earthquake sequence simulations of 3D geometrically complex faults using the boundary element method accelerated by lattice H-matrices](https://academic.oup.com/gji/article-abstract/232/3/1471/6750234), Geophysical Journal International,232 (3), 1471-1481

[Heavy-review](https://github.com/jkennedy-usgs/heavy-review): calculates the change in gravity caused by the change in groundwater storage as predicted by a [MODFLOW](https://github.com/MODFLOW-USGS/modflow6) groundwater-flow model, by Jeff Kennedy. Gravity change is calculated relative to the initial time step at user-specified locations (e.g., measurement locations).

[H08](https://github.com/h08model/H08): global hydrological model that can be applied to elucidate various global water and environmental issues and be used for regional simulations at high spatial resolution, by Chihiro298 et al.

[HOS-ocean](https://github.com/LHEEA/HOS-ocean): High-Order Spectral method for oceanic simulations, by gducrozet and Gjacquenot. Also [HOS-NWT](https://github.com/LHEEA/HOS-NWT), a Numerical Wave Tank based on the High-Order Spectral (HOS) method, dedicated to the generation and propagation of highly non-linear wave fields in wave basins with arbitrary constant depth.

[HYbrid Coordinate Ocean Model (HYCOM)](https://github.com/HYCOM/HYCOM-src): data-assimilative hybrid isopycnal-sigma-pressure (generalized) coordinate ocean model, with objectives of three-dimensional depiction of the ocean state at fine resolution in real time, provision of boundary conditions for coastal and regional models, and provision of oceanic boundary conditions for a global coupled ocean-atmosphere prediction model

[hydroanalyzer_fortran](https://github.com/khaors/hydroanalyzer_fortran): program to analyze hydrological information, focused on frequency analysis of discharge data, calculating the potential evapotranspiration on a monthly scale using different methods, and performing a simple soil water balance using the [Thornwaite method](https://wwwbrr.cr.usgs.gov/projects/SW_MoWS/Thornthwaite.html), by Oscar Garcia-Cabrejo

[HYPO3D](https://github.com/firbas/hypo3d): program to determine the hypocenter and magnitude of local earthquakes, by Milan Werl and Petr Firbas. It solves earthquake location within a 3-dimensional velocity model.

[HypoDD](https://github.com/fwaldhauser/HypoDD): program package associated with paper [A Double-Difference Earthquake Location Algorithm: Method and Application to the Northern Hayward Fault, California](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/90/6/1353/120565/A-Double-Difference-Earthquake-Location-Algorithm), by Felix Waldhauser and William L. Ellsworth, Bulletin of the Seismological Society of America (2000)

[hypoellipse](https://github.com/INGV/hypoellipse): determines hypocenters and magnitudes of near regional earthquakes and the ellipsoids that enclose the 68-percent confidence volumes of the computed hypocenters. HYPOELLIPSE was developed to meet the needs of U.S. Geological Survey (USGS) scientists studying crustal and sub-crustal earthquakes recorded by a sparse regional seismograph network. 

[HypoInverse](https://github.com/BORONG-SEIS/HypoInverse): program that processes files of seismic station data for an earthquake (like p wave arrival times and seismogram amplitudes and durations) into earthquake locations and magnitudes, by Fred W. Klein, updated for use in [QuakeFlow](https://github.com/AI4EPS/QuakeFlow)

[HypoTremorMCMC](https://github.com/akuhara/HypoTremorMCMC): associated preprint: [Locating tectonic tremors with uncertainty estimates: Time- and amplitude-difference optimization, wave propagation-based quality control, and Bayesian inversion](https://eartharxiv.org/repository/view/5256/)(2023) by Takeshi Akuhara et al.

[iasp](https://github.com/ghfbsd/iasp): Buland and Kennett Tau-P routines are a suite of programs that calculate seismic wave travel times through a radial earth model specified as velocity as a function of depth. An associated paper is [The computation of seismic travel times](https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/73/5/1271/118430/The-computation-of-seismic-travel-times), by Ray Buland and C. H. Chapman, <i>Bulletin of the Seismological Society of America</i> (1983).

[IBMlib](https://github.com/IBMlib/IBMlib): individual-based modelling framework able to assess marine habitat connectivity. Eggs/larvae/juvenile/adults may be modelled in order to analyze recruitment impact of marine protected areas.

[ICM_Hydro](https://github.com/CPRA-MP/ICM_Hydro): code corresponding to paper "Ecohydrology component of Louisiana’s 2012 Coastal Master Plan: mass-balance compartment model"

[IF-77 Air-to-Ground Propagation Model (Gierhart-Johnson)](https://github.com/NTIA/if77-gierhart-johnson): propagation model from the Federal Aviation Administration applicable to air/ground, air/air, ground/satellite, and air/satellite paths. It can also be used for ground/ground paths that are line-of-sight or smooth earth.

[iHydroSlide3D](https://github.com/GuodingChen/iHydroSlide3D): parallelized and modular modeling software for regional hydrologic processes and landslides simulation and prediction. An associated paper is [iHydroSlide3D v1. 0: an advanced hydrological–geotechnical model for hydrological simulation and three-dimensional landslide prediction](https://gmd.copernicus.org/articles/16/2915/2023/), by Guoding Chen et al., <i>Geoscientific Model Development</i> (2023).

[illumina](https://github.com/aubema/illumina): Monte Carlo based radiative transfer model aimed to simulate the artificial light at night propagation into the environment, by Alexandre Simoneau et al. The model typically uses satellite data and locally acquired data as inputs.

[IMEX_SfloW2D](https://github.com/demichie/IMEX_SfloW2D): models shallow water granular flows over digital elevation models (DEMs) of natural terrain, with the friction forces described by the Voellmy-Salm rheology, by Mattia de' Michieli Vitturi. The system is described by an hyperbolic system of partial differential equations with relaxation and source terms.

[Implicit Earth system Model of Intermediate Complexity (I-EMIC)](https://github.com/nlesc-smcm/i-emic): parallel Earth system model that allows the use of large-scale dynamical systems techniques, by Erik Mulder et al. The term 'implicit' refers to this model's main design feature: all model equations and constraints are solved simultaneously.

[insol](https://github.com/alex-robinson/insol): calculates paleo and future daily insolation at the top of the atmosphere, by Alexander Robinson

[International Geomagnetic Reference Field (igrf)](https://github.com/space-physics/igrf): standard mathematical description of the Earth's main magnetic field, used widely in studies of the Earth's deep interior, crust, ionosphere, and magnetosphere, callable from Python and Matlab 

[ioapi-3.2](https://github.com/cjcoats/ioapi-3.2): provides Fortran and C APIs for environmental model data access together with related utility routines and tools for analysis and manipulation of data stored by way of that API, by cjcoats

[iron-magma](https://github.com/charlesll/iron-magma): calculates the redox state of iron in magmas, by Roberto Moretti and Charles Le Losq. Also [sulfur-magma](https://github.com/charlesll/sulfur-magma), associated with the paper Moretti, R., & Ottonello, G. (2005). [Solubility and speciation of sulfur in silicate melts: The Conjugated Toop-Samis-Flood-Grjotheim (CTSFG) model](https://www.sciencedirect.com/science/article/abs/pii/S0016703704006933). Geochimica et Cosmochimica Acta and [water-speciation-magma](https://github.com/charlesll/water-speciation-magma) associated with paper Moretti, R., Le Losq, C., and Neuville, D.R. (2014) [The amphoteric behavior of water in silicate melts from the point of view of their ionic-polymeric constitution](https://www.sciencedirect.com/science/article/abs/pii/S0009254113005895). Chemical Geology

[Isca](https://github.com/ExeClim/Isca): framework for the idealized modelling of the global circulation of planetary atmospheres at varying levels of complexity and realism, from the University of Exeter. The framework is an outgrowth of models from GFDL designed for Earth's atmosphere, but it may readily be extended into other planetary regimes.

[isola](https://github.com/esokos/isola): moment tensor retrieval software, a combination of Matlab graphic user interface (by E. Sokos) and Fortran codes (by J. Zahradník), intended for a transparent and detailed manual processing of selected events (earthquakes)

[isostasy](https://github.com/palma-ice/isostasy): stand-alone model of regional glacial isostatic adjustment, by Alex Robinson and Jan Swierczek-Jereczek

[Ice Shelf/Ocean Fluid and Thermodynamics (ISOFT)](https://github.com/cmacmackin/isoft): object-oriented, extensible framework with which to model glacial flow using modern Fortran, by Chris MacMackin. Though developed for ice shelves, it could in principle be modified to simulated grounded ice dynamics as well.

[JAGURS](https://github.com/jagurs-admin/jagurs): tsunami simulation code solving linear/nonlinear long-wave/Boussinesq equations with/without effects of elastic deformation of the Earth due to tsunami load and vertical profile of seawater density stratification. This code was parallelized by using OpenMP and MPI.

[JDSurfg](https://github.com/nqdu/JDSurfG): Joint Inversion of Direct Surface Wave Tomography and Bouguer Gravity, by nqdu

[jimf-cligen532](https://github.com/rogerlew/jimf-cligen532): stochastic weather generator which produces daily estimates of precipitation, temperature, dewpoint, wind, and solar radiation for a single geographic point, using monthly parameters (means, SD's, skewness, etc.) derived from the historic measurements, by Jim Frankenberger and Roger Lew

[k223d](https://github.com/s-murfy/k223d): produces fractal stochastic slip distributions on non-planar faults that are described by triangular mesh, by Shane Murphy. The program will also provide the rupture time for each location on the fault plane for a given nucleation location and rupture velocity. Also [StrikeSlipDef](https://github.com/s-murfy/StrikeSlipDef) to calculate surface displacement due to a slowly propagating earthquake source.

[Kestrel](https://github.com/jakelangham/kestrel): simulates sediment-laden Earth surface flows, such as debris flows, landslides and flash flooding. An associated preprint is [Simulating shallow morphodynamic flows on evolving topographies](https://arxiv.org/abs/2306.16185), by Jake Langham et al., (2023).

[LakeModelDriver](https://github.com/wubulks/LakeModelDriver): lightweight, modular framework for integrating multiple lake models (e.g., FLake, Simstrat) with a unified interface, enabling seamless coupling with the Common Land Model (CoLM) or standalone execution, by Omarjan

[Line-By-Line Radiative Transfer Model (LBLRTM)](https://github.com/AER-RC/LBLRTM): accurate and efficient line-by-line radiative transfer model derived from the Fast Atmospheric Signature Code (FASCODE), from AER-RC. LBLRTM has been, and continues to be, extensively validated against atmospheric radiance spectra from the ultraviolet to the sub-millimeter.

[Linking_SAR_and_ABL_structure](https://github.com/HugoJacq/Linking_SAR_and_ABL_structure): namelists and postprocessing scripts by Hugo Jacquet for the [Meso-NH model](https://gmd.copernicus.org/articles/11/1929/2018/), an atmospheric non hydrostatic research model that is applied to a broad range of resolutions, from synoptic to turbulent scales, and is designed for studies of physics and chemistry.

[LinSlipInv](https://github.com/fgallovic/LinSlipInv): Linear multi time-window earthquake slip inversion with k^-2 smoothing, by Frantisek Gallovic. Suite of codes for linear slip inversions and resolution analysis.

[LISF](https://github.com/NASA-LIS/LISF): The Land Information System (LIS) from NASA-LIS is a software framework for high performance terrestrial hydrology modeling and data assimilation developed with the goal of integrating satellite and ground-based observational data products and advanced modeling techniques to produce optimal fields of land surface states and fluxes.

[loam-chart](https://github.com/ysogg/loam-chart): takes in clay and sand percentage and determines soil type based on the soil texture triangle, by ysogg and abusch26. It is an application of the crossing number raycast algorithm.

[LOFAR Lightning Imaging (LOFLI)](https://github.com/OlafScholten/LOFLI): LOw Frequency ARray (LOFAR) lightning imaging, by Olaf Scholten

[Los Alamos TravelTime package based on Eikonal equation (LATTE)](https://github.com/lanl/latte_traveltime): package for traveltime computation, tomography and source location in 2D/3D isotropic acoustic/elastic media, by Kai Gao and Ting Chen

[LPJ-LMfire Dynamic Global Vegetation Model](https://github.com/ARVE-Research/LPJ-LMfire): code associated with paper [Increased fire activity under high atmospheric oxygen concentrations is compatible with the presence of forests](https://www.nature.com/articles/s41467-022-35081-z), by Rayanne Vitali et al., <i>Nature Communications</i> (2022).

[LTRANS_microplastics](https://github.com/lsuocean/LTRANS_microplastics): code associated with paper J.-H. Liang et al., [Including the Effects of Subsurface Currents on Buoyant Particles in Lagrangian Particle Tracking Models: Model Development and its Application to the Study of Riverborne Plastics over the Louisiana/Texas Shelf](https://www.sciencedirect.com/science/article/abs/pii/S1463500321001323). Ocean Modelling (2021).

[Luco-Apsel-Chen Generalized Reflection/Transmission coefficients Method (LAC-GRTM)](https://github.com/GKIAN/LAC-GRTM): synthetic seismogram calculation for a multi-layered half-space, by Tche Liu. An associated paper is [Implementation of efficient low-storage techniques for 3-D seismic simulation using the curved grid finite-difference method](https://academic.oup.com/gji/article/234/3/2214/7163215), by Wenqiang Wang et al., Geophysical Journal International (2023).

[LongWave Propagation Code (LWPC)](https://github.com/space-physics/LWPC): code to generate geographical maps of signal availability for coverage analysis, from the Space and Naval Warfare Systems Command. [SuperLWPC](https://github.com/lwpc-gui/SuperLWPC) is a graphical user interface of the code for investigating ionospheric D-region parameters, by Ahmed Ammar.

[MAIZSIM](https://github.com/USDA-ARS-ACSL/MAIZSIM): mechanistic model of maize growth, development and yield, written in C++ (crop) and Fortran (soil), from the U.S. Department of Agriculture Adaptive Cropping Systems Laboratory. The model is interfaced with [2DSOIL](https://data.nal.usda.gov/dataset/2dsoil-version-03), a two dimensional simulator of soil water and heat movement, and solute transport. Also [SPUDSIM](https://github.com/USDA-ARS-ACSL/SPUDSIM) for potatoes, [2DGLYCIM](https://github.com/USDA-ARS-ACSL/2DGLYCIM) for soybeans, [WheatSim](https://github.com/USDA-ARS-ACSL/WheatSim) for wheat, [RICESIM-ORYZA](https://github.com/USDA-ARS-ACSL/RICESIM-ORYZA) for rice, [GOSSYM-2DSOIL](https://github.com/USDA-ARS-ACSL/GOSSYM-2DSOIL) for cotton, and [2DLEAF](https://github.com/USDA-ARS-ACSL/2DLEAF) to simulate gas transport and photosynthesis inside a leaf.

[makesoil](https://github.com/ARVE-Research/makesoil): uses [SoilGrids](https://soilgrids.org/) data and pedotransfer functions to create soil properties maps, from ARVE Research. An associated paper is [Modeling soil hydraulic properties for a wide range of soil conditions](https://www.sciencedirect.com/science/article/abs/pii/S0304380008003505), by Vincent Balland et al., <i>Ecological Modelling</i> (2008).

[MANDIFORE_modeling](https://github.com/MortonArb-ForestEcology/MANDIFORE_modeling): Forestry x climate scenarios for NSF-funded MANDIFORE project, by Christy Rollinson and Lucien Fitzpatrick

[Maptran 3D](https://github.com/geospace-code/maptran3d): Modern Fortran 3D coordinate conversions for geospace ecef enu eci, from geospace-code.  Similar to Python PyMap3D and Matlab Matmap3d.

[Map Overlay and Statistical System (MOSS)](https://github.com/OSGeo/MOSS): earliest known open-source Geographic Information System, first developed by Carl Reed in the late 1970's as part of a U.S. Fish and Wildlife Service habitat mitigation project

[Marine Biogeochemistry Library (MARBL)](https://github.com/marbl-ecosys/MARBL): software package to be used by ocean general circulation models

[MCDisp](https://github.com/xin2zhang/MCDisp): surface wave dispersion curve inversion using Monte Carlo sampling. The 1d modal approximation code used to compute dispersion curves is from [Computer Programs in Seismology](http://www.eas.slu.edu/eqc/eqccps.html). This package by xin2zhang provides a Python interface for the original Fortran code. 

[mcm](https://github.com/swami-h2020-eu/mcm): H2020 project with the purpose of developing a model of the whole atmosphere by means of blending the Unified Model (UM) from the MetOffice in the UK for the atmosphere (0 to 120 km) and the Drag Temperature Model (DTM2020) from the Centre National d'Études Spatiales (CNES) in France covering the thermosphere, from 120 to 1500 km

[MCTomo](https://github.com/xin2zhang/MCTomo): 3D Monte Carlo tomography package using reversible jump McMC method and 3D Voronoi tessellation, by Xin Zhang and Andrew Curtis

[MEP-SidersPond](https://github.com/maxEntropyProd/MEP-SidersPond): maximum entropy production (MEP) model to describe microbial biogeochemistry in Siders Pond, MA, associated with paper [Using maximum entropy production to describe microbial biogeochemistry over time and space in a meromictic pond](https://www.frontiersin.org/articles/10.3389/fenvs.2018.00100/full), by Vallino, J.J., and Huber, J.A., Frontiers in Environmental Science (2018). Also [Maximum Entropy Production - Advancing Theory in Biology (MEP-ATB)](https://github.com/maxEntropyProd/MEP-ATB).

[Meso-NH](https://github.com/QuentinRodier/Meso-NH): non-hydrostatic mesoscale atmospheric model of the French research community

[MN Earth System Model for Ocean Biogeochemistry (MESMO)](https://github.com/gaia3intc/mesmo): Associated paper: Matsumoto, K., Tokos, K. S., Price, A. R., & Cox, S. J. (2008). [First description of the Minnesota Earth System Model for Ocean biogeochemistry (MESMO 1.0)](https://gmd.copernicus.org/articles/1/1/2008/). Geoscientific Model Development, 1(1), 1–15.

[mesoscale Hydrological Model (mHM)](https://github.com/mhm-ufz/mhm): mHM is based on accepted hydrological conceptualizations and is able to reproduce as accurately as possible not only observed discharge hydrographs at any point within a basin but also the distribution of soil moisture among other state variables and fluxes.

[Millennial](https://github.com/email-clm/Millennial): code related to 2018 paper "The millennial model: in search of measurable pools and transformations for modeling soil carbon in the new century", by Abramoff, R. et al., Biogeochemistry, 137(1-2), 51-71. doi:https://doi.org/10.1007/s10533-017-0409-7

[MIM](https://github.com/koseiohara/MIM): modernized version by Kosei Ohara of [MIM](https://wind.gp.tohoku.ac.jp/mim/), (Mass-weighted Isentropic zonal Means) that exactly expresses the finite-amplitude effects and lower boundary conditions for wave-mean flow interactions

[MINEOS](https://github.com/EHopper/MINEOS): surface wave phase velocity and kernel calculations, by Colleen Dalton and Zach Eilon

[mizuRoute](https://github.com/NCAR/mizuRoute): post-processor of runoff output from a hydrologic model or Land surface model to produce streamflow estimates in the river network provided by a user, from NCAR. The tool was developed for the large scale, network based river routing (e.g., river network over contiguous United States), but works for gridded river network as well.

[modaem](https://github.com/kelsonengineering/modaem): single-layer, steady-state analytic element groundwater flow model that has been enhanced for use with [GMS](https://aquaveo.com/software/gms/introduction), by Vic Kelson

[MODFLOW 6: USGS Modular Hydrologic Model](https://github.com/MODFLOW-USGS/modflow6): accurately, reliably, and efficiently simulates groundwater flow. With time, growing interest in surface and groundwater interactions, local refinement with nested and unstructured grids, karst groundwater flow, solute transport, and saltwater intrusion, has led to the development of numerous MODFLOW versions.

[Modified_Cam_Clay_Potts](https://github.com/CriticalSoilModels/Modified_Cam_Clay_Potts): [Modified cam clay](https://doc.comsol.com/5.5/doc/com.comsol.help.sme/sme_ug_theory.06.31.html#3443214) with Mohr-Coulomb surface in the deviatoric plane, from CriticalSoilModels. Also [Strain_Rate_Mohr_Coulomb](https://github.com/CriticalSoilModels/Strain_Rate_Mohr_Coulomb), associated with the paper [Constitutive modelling of non-cohesive soils under high-strain rates: a consistency approach](https://www.icevirtuallibrary.com/doi/10.1680/jgeot.21.00192) by Luis E. Zambrano-Cruzatty et al., <i>Géotechnique</i> (2024).

[modpath-rw](https://github.com/upc-ghs/modpath-rw): Random Walk Particle Tracking code for solute transport in heterogeneous aquifers, extending [MODPATH-v7](https://github.com/MODFLOW-USGS/modpath-v7), by rodrperezi and dfg1973

[MOHID - Water Modelling System](https://github.com/Mohid-Water-Modelling-System/Mohid): modular finite volumes water-modelling system written in Fortran 95 using an Object-oriented programming philosophy, integrating diverse mathematical models and supporting graphical user interfaces that manage all the pre- and post-processing

[MOM6](https://github.com/NOAA-GFDL/MOM6): Modular Ocean Model, from NOAA-GFDL

[multifluids_icferst](https://github.com/ImperialCollegeLondon/multifluids_icferst): reservoir simulator based on DCVFEM, dynamic mesh optimisation and surface-based modelling. An associated paper is [Modelling saline intrusion using dynamic mesh optimization with parallel processing](https://www.sciencedirect.com/science/article/pii/S0309170822000641), by A. Hamzehloo et al., Advances in Water Resources, v164, (2022).

[Multicomponent Aerosol FORmation (mafor)](https://github.com/mafor2/mafor): Lagrangian type sectional aerosol box model which includes gas phase and aqueous phase chemistry in addition to aerosol dynamics. The model simultaneously solves the time evolution of both the particle number and the mass concentrations of aerosol components in each size section.

[Multi-Physics Problem (MPP)](https://github.com/MPP-LSM/MPP): solves biophysics problems relevant to global land surface models (LSMs). Associated paper: Bisht, G., Riley, W. J., Hammond, G. E., and Lorenzetti, D. M., [Development and evaluation of a variably saturated flow model in the global E3SM Land Model (ELM) version 1.0](https://gmd.copernicus.org/articles/11/4085/2018/), Geosci. Model Dev., 11, 4085-4102, 2018

[NanoFASE](https://github.com/NERC-CEH/nanofase): multimedia spatiotemporal model of nanomaterial fate, speciation and bio-uptake, by Sam Harrison and slofts

[National Weather Service River Forecasting System Hydrology Models (nwsrfs-hydro-models)](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models): provides timely information related to flooding, water supply, drought, recreation, navigation, and environmental flows, for the U.S. Northwest, by Geoffrey Walters
and Cameron Bracken

[NEMO-examples](https://github.com/NEMO-ocean/NEMO-examples): simple configurations to study specific oceanic physical processes and be used as a tool for training

[NM-CT](https://github.com/tuhouwang/NM-CT): Fortran and Matlab codes for the paper "A Chebyshev-Tau spectral method for normal modes of underwater sound propagation with a layered marine environment", by H. Tu, Y. Wang, Q. Lan et al.

[NMSplit90](https://github.com/williameaton/NMSplit90): programs to compute splitting functions of normal modes due to Inner Core anisotropy, by Will Eaton, in some cases translating code by Jeroen Tromp

[NRL HWM14 Horizontal Wind Model](https://github.com/gemini3d/hwm14): code from the Naval Research Lab described in the paper Drob, D. P., et al. (2015), "An Update to the Horizontal Wind Model (HWM): The Quiet Time Thermosphere", Earth and Space Science

[nshmp-haz-fortran](https://github.com/usgs/nshmp-haz-fortran): code for the National Seismic Hazard Mapping Project, by Peter Powers et al.

[OAK](https://github.com/gher-uliege/oak): Ocean Assimilation Kit, by Alexander Barth and Luc Vandenblucke

[OBS_Trans_Inv](https://github.com/jhzhang711/OBS_Trans_Inv): seismological transdimensional Bayesian inversion tools for ocean bottom seismometers (OBS) in marine environments, by jhzhang711

[Ocean Assimilation Kit (OAK)](https://github.com/gher-ulg/OAK): module for high level input/output, matrix operations, n-dimensional interpolation of arbitrary curvilinear grid, reduced-rank analysis updates, and assimilation, by Alexander Barth et al.

[Oceanic Regional Circulation and Tide Model (ORCTM)](https://github.com/HuangOCEAN02/ORCTM): code that by including nonhydrostatic dynamics can numerically reproduce Internal Solitary Waves (ISWs) dynamics, by HaoHuang

[Ocean Successive Orders with Atmosphere - Advanced (RadiativeTransferCode-OSOAA)](https://github.com/CNES/RadiativeTransferCode-OSOAA): accurate computation of the radiative transfer into the Ocean-Atmosphere system including polarisation, coupling terms, and the agitated surface, from CNES. Also [Successive Orders of Scattering method coupled with the gaseous ABSorptions (SOS-ABS)](https://github.com/CNES/RadiativeTransferCode-SOS).

[OceanWave3D-Fortran90](https://github.com/apengsigkarup/OceanWave3D-Fortran90): efficient coastal engineering research tool used worldwide for simulation of nonlinear and dispersive free surface waves in varying bathymetries from very deep to shallow water. An associated paper is [Analysis of Efficient Preconditioned Defect Correction Methods for Nonlinear Water Waves](https://onlinelibrary.wiley.com/doi/abs/10.1002/fld.3873), by Allan Peter Engsig-Karup, International Journal of Numerical Methods in Fluids (2013).

[ocotillo](https://github.com/cookhe/ocotillo): spectrally resolved post-processing radiative transfer code, by Wladimir Lyra and Harrison E. Cook

[Oil Spill Evaluation and Response Integrated Tool (OSERIT-drift)](https://github.com/naturalsciences/OSERIT-drift): Lagrangian tracking model to simulate drift at sea, from the Royal Belgian Institute of Natural Sciences. This version is able to simulate it with current, wind and waves.

[okada_wrapper](https://github.com/tbenthompson/okada_wrapper): MATLAB and Python wrappers by Ben Thompson for the Okada DC3D0 point source and the DC3D rectangular dislocation surface Fortran subroutines

[omuse](https://github.com/omuse-geoscience/omuse): Oceanographic MUltipurpose Software Environment is a package to conduct numerical experiments in oceanography and other Earth sciences.

[Open-source geomagneToSphere prOpagation tool (OTSO)](https://github.com/NLarsen15/OTSO): geophysics tool used to compute the trajectories of cosmic rays within the Earth's magnetosphere, by Nicholas Larsen. These computations are used to determine physical values, such as cut-off rigidities and asymptotic cones for locations on the Earth, that are needed by the cosmic ray research community.

[Open-source Seismic Wave Propagation Code (OpenSWPC)](https://github.com/tktmyd/OpenSWPC): simulates seismic wave propagation by solving equations of motion with constitutive equations of elastic/viscoelastic medium by finite difference method (FDM) under message passing interface (MPI) environment in 3D and 2D (P-SV or SH) media, by Takuto Maeda.
This package also provides a set of tools for visualizing/converting simulation output.

[Operational Priority Substances model (OPS)](https://github.com/rivm-syso/OPS): program to simulate the distribution of pollutants in the air and calculate how much of these substances ends up on soil or crops per hectare (deposition), from the National Institute for Public Health and the Environment of the Netherlands

[Optimal Retrieval of Aerosol and Cloud (orac)](https://github.com/ORAC-CC/orac): optimal estimation retrieval scheme for the estimation of aerosol and cloud properties from a wide range of visible-infrared imaging satellites, such as MODIS, AATSR, AVHRR and SEVIRI. It has been used to produce analysis-ready datasets of cloud and aerosol properties as part of the ESA CCI project and is currently supported by NCEO.

[Orchestrator-TSDHN (picv-2025)](https://github.com/totallynotdavid/picv-2025): tool for estimating distant source tsunami parameters using numerical simulations, by David. It combines the TSDHN model in Fortran with an API in Python that processes initial seismic data, such as earthquake location and magnitude, to calculate variables such as: seismic rupture dimensions, seismic moment and crustal displacement.

[P223_Public](https://github.com/dwannetts/P223_Public): extensive body of EM (electromagnetic) modelling and inversion programs used by the minerals, environmental and defence industries for planning and interpreting EM surveys, and for the development of new EM exploration instruments. An associated paper is [Practical 3D EM inversion – the P223F software suite](https://www.tandfonline.com/doi/abs/10.1071/ASEG2007ab114), by Art Raiche et al., <i>Exploration Geophysics</i> (2007).

[PaleoCalAdjust](https://github.com/pjbartlein/PaleoCalAdjust): accompanies this paper: Bartlein, P. J. and Shafer, S. L.: Paleo calendar-effect adjustments in time-slice and transient climate-model simulations (PaleoCalAdjust v1.0): impact and strategies for data analysis, Geosci. Model Dev., https://doi.org/10.5194/gmd-12-3889-2019, 2019.

[Parameterization for Unified Microphysics Across Scales (PUMAS)](https://github.com/ESCOMP/PUMAS): code for most versions of the Morrison-Gettleman (MG) microphysics as well as the version which includes a unified ice closure and is now called PUMAS. Associated publication: Gettelman, A., H. Morrison, K. Thayer‐Calder, and C. M. Zarzycki. 2019. [The Impact of Rimed Ice Hydrometeors on Global and Regional Climate](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2018MS001488). Journal of Advances in Modeling Earth Systems.

[partmc](https://github.com/compdyn/partmc): particle-resolved Monte Carlo code for atmospheric aerosol simulation. An associated paper is [Simulating the evolution of soot mixing state with a particle-resolved aerosol model](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2008JD011073), by Nicole Riemer et al., <i>Journal of Geophysical Research</i> (2009).

[Passive and Active Microwave TRANsfer (PAMTRA)](https://github.com/igmk/pamtra): Python/Fortran 90 package to solve the passive and active microwave radiative transfer in a plan parallel horizontally homogeneous atmosphere with hydrometeors, by Davide Ori et al.

[PCOMCOT2.1](https://github.com/yifanzhu-fluid/PCOMCOT2.1): high-efficiency parallel computer program for simulating nonlinear dispersive tsunami waves that can simulate earthquake tsunamis and general free surface water waves. An associated paper is [High-resolution tsunami hazard assessment for the Guangdong-Hong Kong-Macao Greater Bay Area based on a non-hydrostatic tsunami model](https://link.springer.com/article/10.1007/s11430-023-1300-9), by Yifan Zhu et al., <i>Science China Earth Sciences</i> (2024).

[Pecube_D](https://github.com/willi-kappler/Pecube_D): version of [Pecube](https://esdynamics.geo.uni-tuebingen.de/wiki/index.php/modeling/50-pecube-table-of-contents) 3D thermal model that tracks exhumed sample cooling histories and calculated predicted cooling ages, by Todd Ehlers et al. It also allows for the simulation of topographic evolution and is (optionally) coupled with the CASCADE surface process model.

[Perple_X](https://github.com/jadconnolly/Perple_X): programs for calculating phase diagrams, manipulating thermodynamic data, and modeling equilibrium phase fractionation and reactive transport, by James A. D. Connolly

[phenograss-example](https://github.com/bluegreen-labs/phenograss-example): working example of the PhenoGrass model as described in the paper [Productivity of North American grasslands is increased under future climate scenarios despite rising aridity](https://www.nature.com/articles/nclimate2942), by Koen Hufkens et al., Nature Climate Change (2016)

[Piecewise Potential Vorticity Inversion (PPVI)](https://github.com/1JunGu/PPVI): ingests model forecast and analysis from the GFS, IFS and GFDL SHiELD models, so that the total potential vorticity (PV) field can be calculated from total ϕ, T, and u-,v-wind fields, by Jun Gu

[PICO_Fortran](https://github.com/dmr-dj/PICO_Fortran): implementation by Didier M. Roche of the Potsdam Ice-shelf Cavity mOdel from the paper [Antarctic sub-shelf melt rates via PICO](https://tc.copernicus.org/articles/12/1969/2018/), by Ronja Reese et al., (2018).

[pizza](https://github.com/magic-sph/pizza): high-performance numerical code for quasi-geostrophic and non-rotating convection in a 2-D annulus geometry, by Thomas Gastine et al. pizza solves for the Navier-Stokes equation including Coriolis force coupled with a temperature equation and/or an equation for the chemical composition under the Boussinesq approximation.

[plantFEM](https://github.com/kazulagi/plantFEM): plant/farming simulator based on Finite Element Method, which targets crops in fields, from kazulagi. This software provides multi-physical simulations of agriculture for canopies, plants, and organs for farmers, breeders, and agronomists.

[Plasti](https://github.com/geodynamics/plasti): 2-D ALE (Arbitrary Lagrangian Eulerian) code by Sean Willett and Chris Fuller. [Reference](https://pubs.geoscienceworld.org/gsa/geology/article-abstract/34/2/65/129453/Formation-of-forearc-basins-and-their-influence-on):  Fuller, C.W., Willett, S.D. and Brandon, M.T., 2006. Formation of forearc basins and their influence on subduction zone earthquakes. Geology, 34: 65-68.

[PLUMECALC](https://github.com/lanl/PLUMECALC): determines resident or flux-averaged concentrations in groundwater flow models using the results from a random-walk particle tracking model simulation, by Terry Miller

[PLUME-MoM-TSM](https://github.com/demichie/PLUME-MoM-TSM): solves the equations for a steady-state integral volcanic plume model, describing the rise in the atmosphere of a mixture of gas and volcanic ash during an eruption, by Mattia de' Michieli Vitturi. The model describes the steady-state dynamics of a plume in a 3-D coordinate system, and the two-size moment (TSM) method is adopted to describe changes in grain-size distribution along the plume associated with particle loss from plume margins and with particle aggregation. 

[POLAN](https://github.com/space-physics/POLAN): calculate real-height profiles from chirp ionosonde data from the ionosphere, by J. E. Titheridge, updated by Michael Hirsch

[polarstereo-latlon-convert-fortran](https://github.com/nsidc/polarstereo-latlon-convert-fortran): program that transforms I,J coordinates of an SSM/I grid cell to latitude and longitude coordinates and also provides the inverse functions, from the National Snow and Ice Data Center (NSIDC)

[Potency Density Tensor Inversion (PDTI)](https://github.com/yujiyagi/pdti_public_version): an associated paper is [Potency density tensor inversion of complex body waveforms with time-adaptive smoothing constraint](https://academic.oup.com/gji/article/231/1/91/6584392), by Shinji Yamashita et al., <i>Geophysical Journal International</i> (2022)

[Precipitation Runoff Modeling System (prms)](https://github.com/nhm-usgs/prms): deterministic, distributed-parameter, physical process based modeling system developed to evaluate the response of various combinations of climate and land use on streamflow and general watershed hydrology, by Steve Markstrom et al.

[PRIDE-PPPAR](https://github.com/PrideLab/PRIDE-PPPAR): GPS PPP ambiguity resolution from PrideLab. Reference: Geng, J., Chen, X., Pan, Y., Mao, S., Li, C., Zhou, J., Zhang, K. (2019b) PRIDE PPP‑AR: an open‑source software for GPS PPP ambiguity resolution. GPS Solutions 23:91 doi:10.1007/s10291-019-0888-1.

[projcoonv](https://github.com/Francesco-Uboldi/projcoonv): interface by Francesco Uboldi to [PROJ](https://proj.org/en/stable/) generic coordinate transformation software in C that transforms geospatial coordinates from one coordinate reference system (CRS) to another

[psi3d](https://github.com/SI3DL/psi3d): semi-implicit 3D hydrodynamic model parallelized for computation across CPU threads using OpenMP, by Sergio Valbuena et al. Technical details regarding governing equations and numerical schemes are in the paper [A Semi-Implicit, Three-Dimensional Model for Estuarine Circulation](https://pubs.usgs.gov/of/2006/1004/pdf/ofr2006-1004.pdf) by Peter E. Smith.

[PSyclone](https://github.com/stfc/PSyclone): domain-specific compiler for Finite Difference/Volume/Element Earth-system models in Fortran, from stfc

[pycathy_wrapper](https://github.com/BenjMy/pycathy_wrapper): Python wrapper for the CATHY (V1, and plant model version) Fortran code allowing mesh creation, forward and inverse modeling, and simple output visualization of CATHY simulations. Associated paper: Camporese, M., Paniconi, C., Putti, M., Orlandini, S., 2010. [Surface-subsurface flow modeling with path-based runoff routing, boundary condition-based coupling, and assimilation of multisource observation data.](https://github.com/BenjMy/pycathy_wrapper).Water Resources Research 46.

[PyGeopack](https://github.com/mattkjames7/PyGeopack): Wrapper for the [geopack-08](https://geo.phys.spbu.ru/~tsyganenko/Geopack-2008.html) Fortran code used for the Tsyganenko magnetic field models

[pygtide](https://github.com/hydrogeoscience/pygtide): Python module that wraps around [ETERNA PREDICT 3.4](http://igets.u-strasbg.fr/soft_and_tool.php) which is compiled from Fortran into an executable using f2py. The original ETERNA PREDICT 3.3 was written by H.-G. Wenzel in a mix of Fortran 77 and 90.

[pyOM2](https://github.com/ceden/pyOM2): ocean circulation model with Fortran and Python front end, by ceden

[PyPestUtils](https://github.com/pypest/pypestutils): suite of Python tools based on [PEST](https://github.com/pypest/pypestutils/blob/develop/docs/pestutilslib/fortran_library_documentation.md) utilities in Fortran to support parameterization with pilot points, drawing stochastic realizations, and MODFLOW post-processing for structured and unstructured grids, by Mike Taves et al.

[PyProSAIL](https://github.com/robintw/PyProSAIL): Python interface by Robin Wilson to the ProSAIL combined leaf optical properties (PROSPECT) and canopy bi-directional reflectance (SAIL) model, in Fortran

[PyRaysum](https://github.com/paudetseis/PyRaysum): generates sets of ray-theoretical seismograms for an incident plane wave (teleseismic approximation) for models consisting of a stack of layers with planar but nonparallel (dipping) interfaces, allowing the possibility of anisotropy in the layers. Incident P and S waves are supported.
PyRaysum is a Python wrapper around the Fortran software Raysum, originally developed by Andrew Frederiksen.

[pySIR](https://github.com/aasensio/pySIR): Python wrapper for the Stokes Inversion based on Response functions Fortran code by Ruiz Cobo & del Toro Iniesta (1992)

[PySolid](https://github.com/insarlab/PySolid): Python wrapper for the Fortran program solid to compute solid Earth tides. Solid Earth tides introduces very long spatial wavelength range components in SAR/InSAR observations, as shown in the Sentinel-1 data with regular acquisitions and large swaths (Fattahi et al., 2020).

[QSSP](https://github.com/nicklinyi/qssp): complete synthetic seismograms for a spherical earth -- an all-in-one code for body waves, surface waves, free oscillations, tsunami for uniform ocean, infrasound waves for a standard atmosphere and static deformation, by Rongjiang Wang, modified by nicklinyi

[QSSPPEGS_2020](https://github.com/RongjiangWang/QSSPPEGS_2020): variant of the code [QSSP](https://github.com/nicklinyi/qssp) for calculating prompt elasto-gravity signals (PEGS) of an earthquake in a spherically symmetric and elastic earth. An associated paper is [Complete synthetic seismograms based on a spherical self-gravitating Earth model with an atmosphere–ocean–mantle–core structure](https://academic.oup.com/gji/article/210/3/1739/3868201), by Rongjiang Wang et al., <i>Geophysical Journal International</i> (2017). The author has several other seismology codes.

[Quasi-DYNamic earthquake simulator: qdyn](https://github.com/ydluo/qdyn): boundary element software to simulate earthquake cycles (seismic and aseismic slip on tectonic faults) under the quasi-dynamic approximation (quasi-static elasticity combined with radiation damping) on faults governed by rate-and-state friction and embedded in elastic media, by Yingdi Luo et al.

[Radar Altimeter Database System (RADS)](https://github.com/remkos/rads): apart from actual altimeter data, provides a suite of applications and subroutines that simplify the reading, editing and handling of data from various radar altimeters. RADS was developed by the Delft Institute for Earth-Oriented Space Research, the NOAA Laboratory for Satellite Altimetry, and EUMETSAT.

[Random Geological Model Generation package (RGM)](https://github.com/lanl/rgm): generates realistic random geological models, including seismic images, faults, relative geological time (seismic horizons), and salt bodies, via a multi-randomization method, by Kai Gao and Ting Chen. The generated models can be used to train machine learning models, e.g., [MTI-MTR](https://github.com/lanl/mtl).

[rBDAT](https://github.com/cran/rBDAT): R package with tree taper Fortran routines, which were developed for the German National Forest Inventory (NFI), to calculate diameters, volume, assortments, double bark thickness and biomass for different tree species based on tree characteristics and sorting information, by Christian Vonderach et al.

[REAL](https://github.com/Dal-mzhang/REAL): Rapid Earthquake Association and Location, by Dal-mzhang

[Regulated Ecosystem Model (REcoM)](https://github.com/RECOM-Regulated-Ecosystem-Model/REcoM): water column biogeochemistry and ecosystem model which incorporates cycles of carbon and nutrients (nitrogen, iron, and silicon) with varying intracellular stoichiometry in phytoplankton, zooplankton and detritus, from the Alfred Wegener Institute

[ReosProject](https://github.com/vcloarec/ReosProject): tools for hydrological and hydraulic analysis

[Ring current Atmosphere interactions Model with Self Consistent magnetic field (B) (RAM-SCB)](https://github.com/lanl/RAM-SCB): combines a kinetic model of ring current plasma with a three dimensional force-balanced model of the terrestrial magnetic field, from lanl. The kinetic portion, RAM, solves the kinetic equation to yield the bounce-averaged distribution function as a function of azimuth, radial distance, energy and pitch angle for three ion species (H+, He+, and O+) and, optionally, electrons.

[relax](https://github.com/geodynamics/relax): implements a semi-analytic Fourier-domain solver and equivalent body forces to compute quasi-static relaxation of stress perturbation, from geodynamics

[RoadSurf](https://github.com/fmidev/RoadSurf): library for predicting road conditions, by Virve Karsisto et al. The included features are road surface temperature and storage term (water, ice, snow, deposit) calculation.

[rotunno83](https://github.com/eshort0401/rotunno83): Python and Fortran scripts by Ewan Short for solving the differential equations in Rotunno's 1983 paper [On the Linear Theory of the Land and Sea Breeze](https://journals.ametsoc.org/view/journals/atsc/40/8/1520-0469_1983_040_1999_otltot_2_0_co_2.xml)

[Routing Application for Parallel computatIon of Discharge (RAPID)](https://github.com/c-h-david/rapid): river network routing model, by Cedric H. David et al. Given surface and groundwater inflow to rivers, this model can compute flow and volume of water everywhere in river networks made out of many thousands of reaches.

[rsl](https://github.com/Guymer/rsl): maps the effects of rising sea levels on Great Britain, by Guymer

[rsofun](https://github.com/geco-bern/rsofun): R Simulating Optimal FUNctioning (RSOFUN) [framework](https://cran.r-project.org/web/packages/rsofun/index.html) with underlying Fortran code for site-scale simulations of ecosystem processes, with modules for the [P-model](https://gmd.copernicus.org/articles/13/1545/2020/), [SPLASH](https://gmd.copernicus.org/articles/10/689/2017/), and [BiomeE](https://bg.copernicus.org/articles/12/2655/2015/), from GECO

[sailing](https://github.com/ntu-as-cooklab/sailing): sailing simulation based on CFSR wind and ocean current data, from ntu-as-cooklab. The goal is to simulate the sailing route of a sailing ship during different seasons based on a simple model, which may be helpful for studies on human migration across the ocean.

[SAMSIM](https://github.com/pgriewank/SAMSIM): thermodynamic 1D sea ice model, by pgriewank

[sbetr](https://github.com/BeTR-biogeochemistry-modeling/sbetr): standalone reactive transport libary designed to be integrated into land surface models such as CLM and ALM. Associated paper: Tang, J., Riley, W. J., and Zhu, Q.: [Supporting hierarchical soil biogeochemical modeling: version 2 of the Biogeochemical Transport and Reaction model (BeTR-v2)](https://gmd.copernicus.org/articles/15/1619/2022/), Geosci. Model Dev., 15, 1619–1632

[SCEPTER](https://github.com/cdr-laboratory/SCEPTER): reaction-transport code for simulating carbon dioxide removal through enhanced rock weathering, from Carbon Dioxide Removal Lab

[SCSM2.5d](https://github.com/mswonscsm/SCSM2.5d): 2.5D seismic wave modeling program that uses a subdomain Chebyshev spectral finite difference method, by mswonscsm. It can handle various modeling scenarios including viscoacoustic, isotropic viscoelastic, anisotropic viscoelastic (VTI, ORT, and TTI), solid and water free surfaces, and water-solid interfaces.

[Seismic and Radar Toolbox (SeidarT)](https://github.com/UMainedynamics/SeidarT): platform for forward modeling mechanical and electromagnetic wave propagation, by Steven P. Bernsen et al. The major objective of the project is to easily and quickly implement isotropic and anisotropic complex geometries and/or velocity structures to develop prior constraints for - not limited too - investigating, estimating, and imaging englacial ice structure, sub-glacial boundary conditions on the sub-regional scale.

[SEIS_FILO](https://github.com/akuhara/SEIS_FILO): SEISmological transdimensional inversion tools for Flat and Isotropic Layered structure in the Ocean, by akuhara

[SEISMIC_CPML](https://github.com/geodynamics/seismic_cpml): set of sixteen Fortran 90 programs to solve the two-dimensional or three-dimensional isotropic or anisotropic elastic, viscoelastic or poroelastic wave equation using a finite-difference method with Convolutional or Auxiliary Perfectly Matched Layer (C-PML or ADE-PML) conditions, developed by Dimitri Komatitsch and Roland Martin

[seismo-fortran](https://github.com/anowacki/seismo-fortran): utility modules for dealing with generally-anisotropic elastic constants and other geophysics problems, by Andy Nowacki

[seismo_tools](https://github.com/avillasenorh/seismo_tools): utilities for working with seismological data formats, seismic catalogs, and other common tasks such as calculating distances, computing arrival times, displaying seismograms, etc., by Antonio Villaseñor

[SealEveL EquatioN solver (SELEN)](https://github.com/geodynamics/selen): numerical solution of the Sea Level Equation (SLE) for a spherical, layered, rotating Earth with viscoelastic rheology, by Eric Heien et al.

[seismicgradiometry](https://github.com/mogiso/seismicgradiometry): code for seismic gradiometry (wave gradiometry), by Masashi Ogiso

[SEM2DPACK](https://github.com/jpampuero/sem2dpack): spectral element method for 2D wave propagation and fracture dynamics, with emphasis on computational seismology and earthquake source dynamics, from jpampuero et al.

[Semi-implicit Cross-scale Hydroscience Integrated System Model (SCHISM)](https://github.com/schism-dev/schism): community-supported modeling system based on unstructured grids and designed for the seamless simulation of 3D baroclinic circulation across creek-lake-river-estuary-shelf-ocean scales.

[sfd_excmg](https://github.com/eqfwrg424535/sfd_excmg): code for large-scale MT (magnetotelluric) forward modeling using extrapolation multigrid method, associated with the paper [An efficient cascadic multigrid method combined with regularization technique for 3-D electromagnetic finite-element anisotropic modeling.](https://library.seg.org/doi/abs/10.1190/geo2023-0702.1), by Kejia Pan et al., Geophysics (2024)

[Shear-wave birefringence analysis (SHEBA)](https://github.com/jwookey/sheba): code associated with Wüstefeld, A.; Al-Harrasi, O.; Verdon, J.; Wookey, J. and Kendall, J-M. (2010) "A strategy for automated analysis of passive microseismic data to image seismic anisotropy and fracture characteristics", Geophysical Prospecting, vol 58, 755–773, DOI:10.1111/j.1365-2478.2010.00891.x

[ShellSet](https://github.com/JonBMay/ShellSet): parallel dynamic neotectonic modelling, by Jon B. May, Peter Bird, and Michele M. C. Carafa

[SHIELDS-PTM](https://github.com/lanl/SHIELDS-PTM): large-scale particle tracing code primarily intended for magnetospheric applications. It provides a fast, parallel computing-friendly, and versatile framework for tracing charged particles in arbitrary electric and magnetic fields. An associated paper is [Data-optimized source modeling with the Backwards Liouville Test–Kinetic method](https://www.sciencedirect.com/science/article/abs/pii/S1364682617303401), by J.R. Woodroffe et al., <i>Journal of Atmospheric and Solar-Terrestrial Physics</i> (2018).

[ShoreTrans-fortran](https://github.com/user689/ShoreTrans-fortran): simulates long-term (10-100 years) coastal change in response to sea level rise and sediment supply, accounting for sediment budgeting, shoreface translation, and multiple real-world coastal constraints, by Mohammad Traboulsi. An associated paper is [A rules-based shoreface translation and sediment budgeting tool for estimating coastal change: ShoreTrans](https://www.sciencedirect.com/science/article/pii/S0025322721000487), by R. Jak McCarroll et al., <i>Marine Geology</i> (2021).

[SIBERIA](https://github.com/csdms-contrib/siberia): simulates the evolution of landscapes under the action of runoff and erosion over long times scales. An associated publication is Hancock, G.R.; Gibson, Abraham; Wells, T.; 2021. [Hillslope erosion in a grassland environment: Calibration and evaluation of the SIBERIA landscape evolution model](https://onlinelibrary.wiley.com/doi/10.1002/esp.5060). Earth Surface Processes and Landforms, 46, 728–743

[Simsphere](https://github.com/tjc181/simsphere): Soil-Vegetation-Atmosphere Transfer (SVAT) model, by Toby Carlson et al. It is a one-dimensional model that allows one to simulate the transfer of heat and moisture between plants, soil and atmosphere over a 24 hour day.

[Simstrat](https://github.com/Eawag-AppliedSystemAnalysis/Simstrat): one-dimensional physical lake model for the simulation of stratification and mixing in deep stratified lakes, from Eawag-AppliedSystemAnalysis. The model was originally developed by Goudsmit et al. (2002) and has been successfully applied to lakes with different physical properties.

[SImulation COde for POLythermal Ice Sheets (SICOPOLIS)](https://github.com/sicopolis/sicopolis): 3D model that simulates the evolution, dynamics and thermodynamics of ice sheets and ice caps. An associated paper is [A continuum-mechanical formulation for shallow polythermal ice sheets](https://royalsocietypublishing.org/doi/10.1098/rsta.1997.0050), by R. Greve, <i>Philosophical Transactions of the Royal Society A</i> (1997).

[slstr-preprocessor](https://github.com/surftemp/slstr-preprocessor): software for aggregating the SLSTR 500 m Vis/NIR channels (S1-6) onto the 1 km IR grid ("i-stripe" as used for S7-9), by Owen Embury and Niall McCarroll. An associated paper is [Improving the combined use of reflectance and thermal channels for ocean and coastal cloud detection for the Sea and Land Surface Temperature Radiometer (SLSTR)](https://www.sciencedirect.com/science/article/pii/S0034425723000822), by Claire E. Bulgin et al., Remote Sensing of Environment (2023).

[SLIM: The Simple Land Interface Model](https://github.com/marysa/SimpleLand): reference: Laguë, M. M., Bonan, G. B., & Swann, A. L. S. (2019). Separating the Impact of Individual Land Surface Properties on the Terrestrial Surface Energy Budget in both the Coupled and Uncoupled Land–Atmosphere System. Journal of Climate, 32(18), 5725–5744. https://doi.org/10.1175/jcli-d-18-0812.1

[smash](https://github.com/DassHydro-dev/smash): Python library that provides a variety of user-friendly routines for hydrological modeling, including data preprocessing, high-dimensional optimization tools, sensitivity and signatures analysis, all interfaced with an efficient Fortran solver

[snesim-standalone](https://github.com/SCRFpublic/snesim-standalone): an associated report is [Sequential simulation drawing structures from training images](https://github.com/SCRFpublic/snesim-standalone/blob/master/snesimtheory.ppt), by Sebastien Strebelle

[soc-rad-conv-fort](https://github.com/hinnes97/soc-rad-conv-fort): radiative-convective equilibrium code using [Met Office SOCRATES radiation code](https://execlim.github.io/Isca/modules/socrates.html), by Hamish Innes.

[Soil and Water Assessment Tool Plus (SWAT+)](https://github.com/joelz575/swatplus): small watershed to river basin-scale model to simulate the quality and quantity of surface and ground water and predict the environmental impact of land use, land management practices, and climate change. SWAT is widely used in assessing soil erosion prevention and control, non-point source pollution control and regional management in watersheds.

[swatpgl](https://github.com/fuchsiger/swatpgl): SWAT+GL improves the applicability of SWAT+ in high-mountaineous & glaciated basins. An associated paper is [SWAT-GL: A New Glacier Routine For the Hydrological Model SWAT](https://onlinelibrary.wiley.com/doi/10.1111/1752-1688.13199), by Timo Schaffhauser et al., <i>Journal of the American Water Resources Association</i> (2024).

[Sparse Matrix Operator Kernel Emissions (SMOKE) Modeling System](https://github.com/CEMPD/SMOKE): emissions processing system designed to create gridded, speciated, hourly emissions for input into a variety of air quality models such as CMAQ, REMSAD, CAMX and UAM. SMOKE supports area, biogenic, mobile (both onroad and nonroad), and point source emissions processing for criteria, particulate, and toxic pollutants.

[sprayHFs](https://github.com/bwbarr/sprayHFs): subroutines to add seastate-dependent sea spray heat flux physics to an existing bulk surface layer scheme in a coupled regional or global Earth system model. An associated paper is [Sea-State-Dependent Sea Spray and Air–Sea Heat Fluxes in Tropical Cyclones: A New Parameterization for Fully Coupled Atmosphere–Wave–Ocean Models](https://journals.ametsoc.org/view/journals/atsc/80/4/JAS-D-22-0126.1.xml), by Benjamin W. Barr et al., Journal of the Atmospheric Sciences (2023).

[Spectral orientation fabric (specfab)](https://github.com/nicholasmr/specfab): spectral fabric model of kinematic lattice (c-axis) rotation (Svendsen and Hutter, 1996), discontinuous dynamic recrystallization (Placidi and others, 2010), and rotation recrystallization (Gödert, 2003)

[Specfem3D](https://github.com/geodynamics/specfem3d): simulates acoustic (fluid), elastic (solid), coupled acoustic/elastic, poroelastic or seismic wave propagation in any type of conforming mesh of hexahedra (structured or not.), from geodynamics

[SPHERA](https://github.com/AndreaAmicarelliRSE/SPHERA): Lagrangian Computational Fluid Dynamics (LCFD) - Smoothed Particle Hydrodynamics (SPH) research code by 
Andrea Amicarelli et al. Applications: subcatchment flash floods and fast landslides for the safety of hydroelectric plants, electrical substations and electricity pylons.

[Structure for Unifying Multiple Modeling Alternatives (SUMMA)](https://github.com/CH-Earth/summa): hydrologic modeling framework that can be used for the systematic analysis of alternative model conceptualizations with respect to flux parameterizations, spatial configurations, and numerical solution techniques, by Martyn P. Clark et al.

[Super-Fast INundation of CoastS (SFINCS)](https://github.com/Deltares/SFINCS): reduced-complexity model designed for super-fast modelling of compound flooding events in a dynamic way, from Deltares

[Surface wave Adjoint Travel-time Tomography (SurfATT-iso)](https://github.com/xumi1993/SurfATT-iso): package for surface wave travel-time tomography, which is designed to invert surface wave travel-time data for 2D/3D isotropic or azimuthal anisotropic velocity structures. An associated paper is [Topography-Incorporated Adjoint-State Surface Wave Traveltime Tomography: Method and a Case Study in Hawaii](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2023JB027454), by Shijie Hao et al., Journal of Geophysical Research: Solid Earth (2024).

[Surface Wave Multipathing (swmp)](https://github.com/JuergHauser/swmp): surface wave multipathing ray tracing code, associated with paper Hauser, J., Sambridge, M. and Rawlinson, N. (2008). [Multiarrival wavefront tracking and its applications](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2008GC002069). Geochem. Geophys. Geosyst., 9(11), Q11001

[SurfTomo](https://github.com/caiweicaiwei/SurfTomo): direct inversion of surface wave dispersion data, by caiweicaiwei

[SUTRASET](https://github.com/SUTRASET/SUTRASET): extended USGS SUTRA 2.2 considering seepage(S), evaporation(E) and tide(T)

[SWAP-SAMUCA](https://github.com/Murilodsv/SWAP-SAMUCA): process-based crop model for simulations of sugarcane growth and water dynamics. Associated paper: [Modelling the trash blanket effect on sugarcane growth and water use](https://www.sciencedirect.com/science/article/abs/pii/S0168169919316217), by Murilo dos Santos Vianna et al., Computers and Electronics in Agriculture (2020).

[swb2](https://github.com/smwesten-usgs/swb2): modified Thornthwaite-Mather soil-water-balance Code for estimating groundwater recharge, using commonly available geographic information system (GIS) data layers in combination with tabular climatological data, by Steve Westenbroek. 

[SWMM5 +](https://github.com/CIMM-ORG/SWMM5plus): prototype Fortran 2008 engine for the EPA Storm Water Management Model (SWMM), by Gerardo Andrés Riaño Briceño et al.

[SW_VAR_DENS_MODEL](https://github.com/demichie/SW_VAR_DENS_MODEL): model shallow gas-particles flows over digital elevation models (DEMs) of natural terrain, by demichie. The model solves for the conservation equations (mass,momentum,energy) of the mixture, and accounts for sedimentation, erosion, friction and entrainment. 

[System for Integrated modeLling of Atmospheric coMposition (silam-model)](https://github.com/fmidev/silam-model): forecasts air quality, wild-land fire smoke, and allergenic pollen, by Mikhail Sofiev and Rostislav Kouznetsov

[Telewavesim](https://github.com/paudetseis/Telewavesim): teleseismic body wave modeling through stacks of (submarine/anisotropic) layers, by Pascal Audet

[(T)emperature, Heat Flow (Q), (Tec)tonics (tqtec)](https://github.com/mherman09/tqtec): calculates the one-dimensional transient thermal field for an area that experiences processes occurring at tectonic plate boundaries, by Matthew Herman et al. The package includes tools for estimating thermochronologic observables corresponding to the temperature history.

[Tenstream](https://github.com/tenstream/tenstream): approximately solves the radiative transfer equation in 3D and computes irradiance and heating rates from optical properties

[Theriak-Domino](https://github.com/Theriak-Domino/theriak-domino): calculate and plot thermodynamic functions, equilibrium assemblages and rock-specific equilibrium assemblage diagrams, by Christian de Capitani

[Tomofast-x v.1.6](https://github.com/TOMOFAST/Tomofast-x): parallel inversion platform to run single domain or joint inversion (gravity and magnetic data), by V. Ogarko, J. Giraud, R. Martin and M. Jessell. It can use local weighting of gradient regularization function, global and local petrophysical constraints (Gaussian mixture model and multiple disjoint bound constraints).

[Topo](https://github.com/NCAR/Topo): NCAR global model topography generation software for unstructured grids

[topotools](https://github.com/ARVE-Research/topotools): tools for calculating slope and other statistics and decimating very large global DEMs (Digital Elevation Models), by Leo Lai and Jed O. Kaplan

[Town Energy Balance (TEB) model](https://github.com/TEB-model/teb): calculates the urban surface energy balance at neighborhood scale assuming a simplified canyon geometry. [Paper](https://joss.theoj.org/papers/10.21105/joss.02008): Meyer, D., Schoetter, R., Masson, V., Grimmond, S., 2020: Enhanced software and platform for the Town Energy Balance (TEB) model. Journal of Open Source Software, 5(50), 2008.

[Tracmass](https://github.com/TRACMASS/Tracmass): Lagrangian trajectory code for ocean and atmospheric general circulation models, by Aitor Aldama and Kristofer Döös. The code makes it possible to estimate water paths, Lagrangian stream functions (barotropic, overturning, etc.), exchange times, etc.

[Trees](https://github.com/lanl/Trees): pre-processing tool used to virtually build the forest fuel arrays used by [FIRETEC](https://www.frames.gov/catalog/57519) and [QUIC-Fire](https://www.frames.gov/catalog/60612), by Alexander Josephson and joliveto1

[Tropospheric ultraviolet-extended (TUV-x)](https://github.com/NCAR/tuv-x): photolysis rate calculator from NCAR. Associated paper: Madronich, Sasha, and Siri Flocke (1999), [The role of solar radiation in atmospheric chemistry](https://link.springer.com/chapter/10.1007/978-3-540-69044-3_1), in Handbook of Environmental Chemistry, edited by P. Boule, pp. 1-26, Springer-Verlag.

[trnfsp3n](https://github.com/Geo-Linux-Calculations/trnfsp3n): Fortran 77 code for transforming GPS orbit files in SP3 format between different realizations of ITRF's, from Geo-Linux-Calculations

[TSMP](https://github.com/HPSCTerrSys/TSMP): Terrestrial System Modeling Platform (TSMP or TerrSysMP, https://www.terrsysmp.org) is a scale-consistent, highly modular, massively parallel regional Earth system model, from HPSCTerrSys

[tsunami](https://github.com/modern-fortran/tsunami): parallel tsunami simulator. Companion running example from book [Modern Fortran: Building Efficient Parallel Applications](https://www.manning.com/books/modern-fortran)

[Unified Gravity Wave Physics (UGWP)](https://github.com/NOAA-GSL/UGWP): gravity wave physics parameterizations developed at NOAA/GSL

[Universal Boltzmann Equation Solver (UBER)](https://github.com/zheng-lh/UBER): solves the general form of Fokker-Planck equation and Boltzmann equation, 
diffusive or non-diffusive, that appear in modeling planetary radiation belts, by Liheng Zheng

[University of Miami Wave Model (UMWM)](https://github.com/umwm/umwm): parallel spectral ocean wave model for CPUs and GPUs that solves the wave energy balance equation on a curvilinear grid. An associated paper is Donelan et al. (2012), [doi:10.1029/2011JC007787](https://doi.org/10.1029/2011JC007787).

[uclales](https://github.com/uclales/uclales): large eddy simulation code for atmospheric flow

[Utrecht FinitE voluMe Ice-Sheet Model (UFEMISM 2.0)](https://github.com/IMAU-paleo/UFEMISM2.0): ice-sheet-shelf model that solves the hybrid SIA/SSA ice-dynamical equations on a dynamic adaptive grid. Reference: The Utrecht Finite Volume Ice-Sheet Model: UFEMISM (version 1.0), by Constantijn J. Berends, Heiko Goelzer, and Roderik S. W. van de Wal1, Geosci. Model Dev., 14, 2443–2470, 2021 https://doi.org/10.5194/gmd-14-2443-2021

[VolcGases](https://github.com/Nicholaswogan/VolcGases): Python wrapper to a Fortran program that calculates the gases produced by a volcano, by Nick Wogan. [Reference](https://iopscience.iop.org/article/10.3847/PSJ/abb99e/meta): "Abundant Atmospheric Methane from Volcanism on Terrestrial Planets Is Unlikely and Strengthens the Case for Methane as a Biosignature", by Nicholas Wogan, Joshua Krissansen-Totton, and David C. Catling, Published 2020 October 29, The Planetary Science Journal, Volume 1, Number 3

[VolumeLibrary](https://github.com/FMSC-Measurements/VolumeLibrary): National Volume Estimator Library ([NVEL](https://www.fs.usda.gov/forestmanagement/products/measurement/volume/nvel/index.php)) is a collection of the standing tree volume estimators used by the U.S. Forest Service

[VVM](https://github.com/chienmingwu/VVM): Vector Vorticity equation cloud-resolving Model

[Waiwera](https://github.com/waiwera/waiwera): parallel geothermal flow simulator that numerical simulates high-temperature subsurface flows, including robust phase changes. Reference: Croucher, A.E., O'Sullivan, M.J., O'Sullivan, J.P, Yeh, A., Burnell, J. and Kissling, W. (2020). "Waiwera: A parallel open-source geothermal flow simulator". Computers and Geosciences 141, https://doi.org/10.1016/j.cageo.2020.104529.

[WAM](https://github.com/mywave/WAM): third generation spectral ocean wave model WAM Cycle 6, written in Fortran 95 and MPI, by Arno Behrens and oguh1

[WASA-SED](https://github.com/TillF/WASA-SED): numerical model for simulation hydrological and sediment fluxes from meso-scale catchments (Mueller et al., 2010), from TillF

[Wetland Water Quality Model (WetQual-GUI)](https://github.com/USEPA/WetQual-GUI): simulates nitrogen (N), phosphorus (P), total suspended sediment (TSS) and carbon (C) cycles and their dynamics in wetlands, by Daniel Lee Young et al. The model partitions a wetland into three basic compartments: (1) (free) water column, (2) wetland soil layer, which is further portioned into aerobic and anaerobic zones, and (3) plant biomass.

[Wildland-urban Interface Simulator (WFDS)](https://github.com/ruddymell/wfds9977): extension of NIST's structural Fire Dynamics Simulator (FDS) to fuels that include vegetation. WFDS uses computational fluid dynamics methods to solve the governing equations for buoyant flow, heat transfer, combustion, and the thermal degradation of vegetative fuels.

[WIN2PhaseNet](https://github.com/rintr-suzuki/WIN2PhaseNet): tool to make data for prediction and training of [PhaseNet: A deep-neural-network-based seismic arrival-time picking method](https://academic.oup.com/gji/article/216/1/261/5129142) (Zhu and Beroza, 2019) from WIN/WIN32 format waveform file and pick list

[WRF-Hydro](https://github.com/NCAR/wrf_hydro_nwm_public): community modeling system and framework for hydrologic modeling and model coupling, from NCAR. In 2016 a configuration of WRF-Hydro was implemented as the National Water Model (NWM) for the continental United States.

[WAVEWATCH III (WW3)](https://github.com/NOAA-EMC/WW3): community wave modeling framework that includes the latest scientific advancements in the field of wind-wave modeling and dynamics, from NOAA-EMC. Solves the random phase spectral action density balance equation for wavenumber-direction spectra.

[yelmo](https://github.com/palma-ice/yelmo): 3D ice-sheet-shelf model solving for the coupled dynamics and thermodynamics of the ice sheet system. Yelmo can be used for idealized simulations, stand-alone ice sheet simulations and fully coupled ice-sheet and climate simulations.

## Economics
[aimad](https://github.com/houtanb/aimad): Automatic Differentiation Applied to the Likelihood Function for Dynamic General Equilibrium Models, by houtanb. Associated with paper Bastani, Houtan and Luca Guerrieri. "On the Application of Automatic Differentiation to the Likelihood Function for Dynamic General Equilibrium Models". Advances in Automatic Differentiation, Eds. Bischof, C.H., et. al. Berlin: Springer-Verlag, 2008. 303-314.

[ce-fortran](https://github.com/fabiankindermann/ce-fortran/): program and compiler Database that accompanies the book "Introduction to Computational Economics using Fortran" (2018), by Fehr and Kindermann

[DeadlyDebtCrises](https://github.com/gabrielgggg/DeadlyDebtCrises): code and data appendix for [Deadly Debt Crises: COVID-19 in Emerging Markets](https://www.minneapolisfed.org/research/staff-reports/deadly-debt-crises-covid-19-in-emerging-markets),
accepted for publication by The Review of Economic Studies, by Cristina Arellano, Yan Bai, and Gabriel Mihalache

[defaultModel](https://github.com/gabrielgggg/defaultModel): Fortran+OpenMP implementation of the canonical sovereign default model with long-term debt, by Gabriel Mihalache. Solved with discrete choice methods. The [MaturityExtension](https://github.com/gabrielgggg/MaturityExtension) repo is associated with the paper [Sovereign default resolution through maturity extension](https://www.sciencedirect.com/science/article/abs/pii/S0022199620300453), Journal of International Economics (2020).

[economic-simulation](https://github.com/ianfr/economic-simulation): agent-based economic simulation framework leveraging CUDA Fortran and multicore processing for GPU and CPU parallelism, by Ian Friedrichs. Models based on analogies with statistical physics such as kinetic exchange, spin flips, magnetization, and more.

[econ-toolchain](https://github.com/renatomatz/econ-toolchain): general tools used for structural macroeconomic modeling, including codes for global optimization, I/O, Markov chains, finding roots, golden-section search, and unit testing, by Renato Zimmermann. 

[firingcosts_petit2021](https://github.com/borjapetit/firingcosts_petit2021): replication package for the working paper [Aggregate effects of firing costs with endogenous firm productivity growth (2021)](https://borjapetit.github.io/files/papers/petit_firing.pdf) by Borja Petit. The codes use OpenMP for parallelization and GNUplot to generate the graphs.

[FortranFinance](https://github.com/richmit/FortranFinance): theoretical finance computations, including a retirement simulator, resampling Monte Carlo for inflation and stock market returns, and time-value-of-money loan problems, by Mitch Richling

[FortranRiskEngine](https://github.com/tembolo1284/FortranRiskEngine): Monte Carlo simulation tool designed for quantitative finance applications, by Paul Nikholas Lopez

[Fortran-Stock-Quotes](https://github.com/Beliavsky/Fortran-Stock-Quotes): wrapper to get daily or intraday historical stock prices from Yahoo Finance using the Python yfinance package and compute return statistics, by Beliavsky

[HANK](https://github.com/ikarib/HANK): replication of the computational algorithm for solving Heterogeneous Agent New Keynesian (HANK) model, by ikarib. The original code was written in Fortran utilizing SparseSuite library and parallelized using MPI on the cluster with 33 CPUs (Intel Xeon CPU E5-2695 v4 @ 2.10GHz) with total runtime of 1.5 hours.

[msearch-1asset](https://github.com/cbusta/msearch-1asset): search-theoretic model of money with one asset and persistent heterogeneity, associated with paper [The long-run redistributive effects of monetary policy](https://www.sciencedirect.com/science/article/abs/pii/S0304393223000892), by Christian Bustamante, Journal of Monetary Economics
(2023)

[National Energy Modeling System (NEMS)](https://github.com/EIAgov/NEMS): long-term energy-economy modeling system of U.S. energy markets, from the Energy Information Administration. The model is used to project production, imports, exports, conversion, consumption, and prices of energy, subject to user-defined assumptions.

[numx](https://github.com/alpgodev/numx): High-Performance Library for Portfolio Optimization and Risk Analysis, by alpgodev

[trendInflation](https://github.com/elmarmertens/trendInflation): code for trend inflation model of Mertens (2016, REStat, http://dx.doi.org/10.1162/REST_a_00549) and Garnier, Mertens and Nelson (2015, IJCB, http://www.ijcb.org/journal/ijcb15q4a2.htm). The model implemented here is the variant with stochastic volatility in all inflation gaps.

## Engineering
[2D-Fortran-code-of-dam-break-using-SPH](https://github.com/jahid-buet/2D-Fortran-code-of-dam-break-using-SPH): by jahid-buet

[Baseline-Lidar-assisted-Controller](https://github.com/MSCA-LIKE/Baseline-Lidar-assisted-Controller): codes of baseline lidar-assisted controllers (LAC) for bottom fixed and floating turbines, with Matlab sample codes to perform OpenFAST simulation with LAC, associated with paper [Evaluation of lidar-assisted wind turbine control under various turbulence characteristics](https://wes.copernicus.org/articles/8/149/2023/), by Feng Guo et al., <i>Wind Energy Science</i> (2023)

[Bonneville Power Administration Interactive Power Flow and Transient Stability Program (bpa-ipf-tsp)](https://github.com/mbheinen/bpa-ipf-tsp): family of programs for doing power flow studies. IPF models the balanced steady-state operation of an electric power network.

[BsaLib](https://github.com/miEsMar/BsaLib): library for the Bispectral Stochastic Analysis of structures under non-Gaussian stationary random actions. An associated paper is [Non-Gaussian buffeting analysis of large structures by means of a Proper Orthogonal Decomposition](https://www.sciencedirect.com/science/article/abs/pii/S0167610523002799), by M. Esposito Marzino and V. Denoël, Journal of Wind Engineering and Industrial Aerodynamics (2023).

[CCFatiguePlatform](https://github.com/EPFL-ENAC/CCFatiguePlatform): web application to facilitate manipulation and harmonized storage of composite materials testing datasets, from EPFL-ENAC

[CONTACT](https://github.com/eve70a/CONTACT): advanced simulation program for the study of three-dimensional frictional contact problems, such as occur between wheel and rail, in roller bearings and in offset printing devices, by Edwin Vollebregt

[cryoH2vehicle](https://github.com/LLNL/cryoH2vehicle): simulates the variations of the thermodynamics state of the hydrogen inside a vessel (pressure, temperature, density, para/ortho) as a function of the vessel design (volume, rated pressure, aspect ratio, heat transfer – including the influence of outside temperature) and the duty cycle the vehicle experiences, by Salvador Aceves and Julio Moreno-Blanco

[Deformation Monitoring Package (DMPACK)](https://github.com/dabamos/dmpack): package for sensor control and automated time series processing in geodesy and geotechnics, consisting of a library libdmpack and additional programs based on it which serve as a reference implementation of solutions to various problems in deformation monitoring, by Philipp Engel

[DigiTWind](https://github.com/UMaine-W2/DigiTWind): advancement of digital-twin for floating offshore wind turbine applications, by Yuksel-Rudy et al. It is related to the [OpenFAST](https://github.com/OpenFAST/openfast) project

[DynamicStiffness](https://github.com/jbcSmc/DynamicStiffness): calculate the harmonic response of plane frame structures, by jbcSmc

[F2A](https://github.com/yang7857854/F2A): aero-hydro-servo-elastic tool developed based on AQWA by Yang Yang, a postdoctoral research associate in Liverpool John Moores University for performing fully coupled analysis of floating offshore wind turbines (FOWT)

[friction](https://github.com/jchristopherson/friction): routines for calculating the frictional response of contacting bodies, using the Coulomb, Lu-Gre, Maxwell, Generalized Maxwell Slip, Stribeck, and Modified Stribeck models, by Jason Christopherson

[GGI_TLM](https://github.com/ggiemr/GGI_TLM): time-domain electromagnetic field simulation using the Transmission Line Modelling (TLM) method, by Chris Smartt and ggiemr, featuring frequency dependent material models, frequency dependent thin layer models, and multi-conductor cable model including shielded cable model with frequency dependent parameters plus frequency dependent lumped impedance models.

[Generator's high-current bus ducts](https://github.com/sarajcev/generator-bus-duct): computation of current distributions, power losses, and magnetic fields of the high-current, shielded generator bus ducts, by Petar Sarajcev

[leparagliding](https://github.com/looooo/leparagliding): paragliding design software, by lorenz

[linkage](https://github.com/jchristopherson/linkage): library for the kinematics and dynamics of rigid-body mechanisms, by Jason Christopherson. After describing the links, where they connect, and what drives them, one can then trace a four-bar coupler path, predict how an arm responds to a motor torque, or calculate the torque and bearing loads needed to follow a prescribed motion.

[minimal-dx](https://github.com/dmey/minimal-dx): library for simulating the performance of single air-cooled cooling and heating direct expansion (DX) coils -- i.e. a model for a very simple air-to-air air conditioner (AC) and heat pump (HP). MinimalDX is based on [EnergyPlus](https://energyplus.net/)'s Single-Speed Electric DX Air Cooling Coil and Single-Speed DX Heating Coil Standard Ratings models.

[MPM3D-F90](https://github.com/xzhang66/MPM3D-F90): simplified Fortran 90 version of MPM3D that serves as the companion open source code for the book X Zhang, Z Chen, Y Liu. [The Material Point Method - A Continuum-Based Particle Method for Extreme Loading Cases](https://www.elsevier.com/books/the-material-point-method/zhang/978-0-12-407716-4). Academic Press, 2016

[N-Area Reliability Program (NARP)](https://github.com/zylpascal/NARP): assesses bulk power system reliability. Associated preprint: [A Free Industry-grade Education Tool for Bulk Power System Reliability Assessment](https://arxiv.org/abs/2301.09579), by Yongli Zhu and Chanan Singh.

[ns3-if77-module](https://github.com/LLNL/ns3-if77-module): calculates propagation loss for ground/air, air/air, ground/satellite, and air/satellite systems for frequencies in the 0.1Mhz to 20Ghz range, originally by G. D. Gierhart and M. E. Johnson

[Numerical_Model](https://github.com/zhouych87/Numerical_Model): code associated with the paper [A numerical model for charge transport and energy conversion of perovskite solar cells](https://pubs.rsc.org/en/content/articlelanding/2016/cp/c5cp05371d), by Yecheng Zhoua and Angus Gray-Weale, Physical Chemistry Chemical Physics (2016)	

[openfast](https://github.com/OpenFAST/openfast): NREL-supported OpenFAST whole-turbine and FAST.Farm wind farm simulation codes

[Reference OpenSource Controller (ROSCO) for wind turbine applications](https://github.com/NREL/ROSCO): modular and fully adaptable baseline wind turbine controller to the scientific community, from NREL. Because of the open character and modular set-up, scientists are able to collaborate and contribute in making continuous improvements to the code.

[Radar_ElectroOptical_Simulation](https://github.com/bgin/Radar_ElectroOptical_Simulation): models and simulates the inner workings of Radar systems, Electro-Optical active and passive sources of IR radiation, and missile guidance systems, by Bernard Gingold

[Rooster-mf](https://github.com/advanced-nuclear-systems/rooster-mf): framework for simulation of Gen-IV Liquid Metal Fast Breeding Reactor system behavior, from the [Advanced Nuclear Systems Group](https://www.psi.ch/en/lsm/ans-group) of Paul Scherrer Institute. Also [FRED](https://github.com/advanced-nuclear-systems/fred), a Fast reactor fuel behaviour code that uses the SUNDIALS library for numerical modelling of base irradiation of a fast reactor fuel pin.

[spice2](https://github.com/yeti01/spice2): general-purpose circuit simulation program for nonlinear dc, nonlinear transient, and linear ac analyses, originally by A. Vladimirescu et al., updated by Ulrich Steinmann

[THOR](https://github.com/NCSU-NCSG/THOR): discrete ordinates radiation transport code using the AHOT-C method on unstructured meshes (can be generated using Gmsh and converted using OpenMeshConverter) and multigroup XS (can be generated using OpenMC and converted using OpenXSConverter), by Nicholas Herring et al.

[Wind Energy with Integrated Servo-control (WEIS)](https://github.com/WISDEM/WEIS): performs multifidelity co-design of wind turbines, from WISDEM. WEIS is a framework that combines multiple NREL-developed tools to enable design optimization of floating offshore wind turbines.

## Error Handling
[assert](https://github.com/BerkeleyLab/assert): simple assertion utility taking advantage of the Fortran 2018 standard's introduction of variable stop codes and error termination inside pure procedures, by Damian Rouson

[assert-fortran](https://github.com/alecksandr26/assert-fortran): simple module which adds an assertion function, by alecksandr26. It works by enabling -cpp the c preprocesor directives in the Fortran compiler.

[erloff](https://github.com/everythingfunctional/erloff): errors and logging for Fortran, by Brad Richardson. The basic usage is that a procedure can have intent(out) message and/or error list arguments, or as a component of its return value.

[errorfx](https://github.com/aradi/errorfx): simple library for demonstrating exception like error handling strategy in Fortran, by Bálint Aradi. It provides an error handling mechanism which is robust, convenient, and PURE.

[errstat](https://github.com/degawa/errstat): error status and message handling library for Modern Fortran, by Tomohiro Degawa. Also [fassert](https://github.com/degawa/fassert), a simple assertion library

[ferror](https://github.com/jchristopherson/ferror): library to assist with error handling in Fortran projects

[FException](https://github.com/csbrady-warwick/FException): provide an easy but flexible mechanism for handling errors in Fortran, from csbrady-warwick. FException does not try to implement C++/Python style exceptions but has its own approach that is a mixture of classical exceptions with propagating error codes

[Fortran Error Handler](https://github.com/samharrison7/fortran-error-handler): universal and comprehensive solution for applications requiring functional and robust error handling, utilising the power of modern object-oriented Fortran, by Sam Harrison and KellerV

[Fortran Error Handling](https://github.com/SINTEF/fortran-error-handling): makes error handling easier by providing a type, error_t, to indicate if a procedure invocation has failed, from SINTEF. Errors can be handled gracefully and context can be added while returning up the call stack. It is also possible to programmatically identify and handle certain types or errors without terminating the application. It generate stacktraces along with any error when combined with the [Fortran Stacktrace](https://github.com/SINTEF/fortran-stacktrace) library, which enables generation of stacktraces for Fortran by wrapping the C++ library [backward-cpp](https://github.com/bombela/backward-cpp).

[Fortran exceptions library](https://github.com/LightDA-assim/fortran_exceptions): provides exception handling for Fortran 2003 and later, based on the methodology of [Poppe et al. 2012](https://dl.acm.org/doi/10.1145/2338786.2338787)

[Fortran Logging Library: Flogging](https://github.com/cmacmackin/flogging): provides an easy-to-use interface for logging events and errors in Fortran applications and libraries, by Chris MacMackin. Its use and functionality is similar to that of [logging](https://docs.python.org/2/library/logging.html) library in Python.

## Expression Parsers
[calc](https://github.com/beliavsky/calc): interpreter that can handle scalars and 1D arrays, with access to intrinsics and statistical functions and plotting with gnuplot, by Beliavsky

[calmat](https://github.com/hassaniriad/calmat): evaluates an expression or a set of expressions involving operations between matrices, vectors or scalars of any type (integer, real, complex, logical or character string), using a language borrowed from Matlab/Scilab (including two control structures: for loop and if-then-elseif constructs), by Riad Hassani

[fortbite](https://github.com/FortranGoingOnForty/fortbite): command-line calculator that handles arbitrary precision arithmetic, complex numbers, and matrices, by Matthew Forrester Wolffe

[fortfront](https://github.com/lazy-fortran/fortfront): transforms lazy Fortran with optional variable declarations to standard Fortran via a command line interface, by Christopher Albert

[fortran-calc](https://github.com/muhammad-fiaz/fortran-calc): command-line mathematical expression evaluator, by Muhammad Fiaz

[Fortran Equation Parser (feqparse)](https://github.com/FluidNumerics/feq-parse): equation parser Fortran class that is used to interpret and evaluate functions provided as strings, by Joe Schoonover

[Fortran-Expression-Evaluator](https://github.com/ivomarb/Fortran-Expression-Evaluator): expression evaluator / interpreter, by Wilton Pereira da Silva et al.

[fortran_function_parser](https://github.com/jacobwilliams/fortran_function_parser): function parser module by Jacob Williams is intended for applications where a set of mathematical fortran-style expressions is specified at runtime and is then evaluated for a large number of variable values. This is done by compiling the set of function strings into byte code, which is interpreted efficiently for the various variable values.

[Fortran Function Parser (ffp)](https://github.com/jacobwilliams/ffp): evaluates a string containing a mathematical expression that can be formed by numbers, brackets, functions, and variables, by Wilton P. Silva and Ivomar B. Soares

[Fortran Parser](https://github.com/jacopo-chevallard/FortranParser): parser of mathematical expressions by hennink and Jacopo Chevallard, based on Roland Schmehl's [fparser](http://fparser.sourceforge.net/)

[fortran_script](https://github.com/sdm900/fortran_script): Fortran-like scripting language, by Stuart Midgley. Also [fortran_parser](https://github.com/sdm900/fortran_parser), a math function parser.

[fparse](https://github.com/jacobwilliams/fparse): function parser and evaluator for expressions involving multiple variables, supporting vectorized operations, user-defined functions, and first derivatives, by Jacob Williams

[hp](https://github.com/sgeard/hp): rpn calclulator with a maximum stack size of 5, by sgeard It has full support for real and complex numbers and will calculate summary statistics for a set of reals of real pairs.

[M_calculator](https://github.com/urbanjost/M_calculator): parse Fortran-like double precision scalar expressions, by urbanjost

[M_matrix](https://github.com/urbanjost/M_matrix): Fortran callable version of old matlab-like interface, by urbanjost

[shunting-yard-fortran](https://github.com/14NGiestas/shunting-yard-fortran): small expression parser using shunting yard algorithm, by Ian Giestas Pauli

[spreadsheet-fortran](https://github.com/lwsinclair/spreadsheet-fortran): counterfactual 1978 spreadsheet for PDP-11 minicomputers, by Lawrence Sinclair

## Fast Fourier Transform
[2DECOMP&FFT](https://github.com/BenMql/2decomp_emptyFourierFourier): scalable library for Fourier transforms, derived from 2decomp&fft, by BenMql. Compatible with in-core Chebyshev transforms.

[2DECOMP&FFT](https://github.com/2decomp-fft/2decomp-fft): software framework to build large-scale parallel applications, designed for applications using three-dimensional structured mesh and spatially implicit numerical algorithms. It features highly scalable and efficient distributed Fast Fourier Transform module, supporting three dimensional FFTs (both complex-to-complex and real-to-complex/complex-to-real), halo-cell support allowing explicit message passing between neighbouring blocks, a parallel I/O module to support the handling of large data sets, and an interface with most popular external FFT libraries.

[DataTyped Fast Fourier Transform (dtFFT)](https://github.com/ShatrovOA/dtFFT): performs FFT on a distributed memory cluster, using MPI to handle communications between processes, by Oleg Shatrov. The main idea of this library is to implement zero-copy algorithms in 2d and 3d cases.

[ffte](https://github.com/certik/ffte): computes Discrete Fourier Transforms of 1-, 2- and 3- dimensional sequences of length (2^p)*(3^q)*(5^r).

[fftlog](https://github.com/emsig/fftlog): Python wrapper (using f2py) by Dieter Werthmüller and Jørgen Kvalsvik for the logarithmic FFT Fortran code FFTLog by Andrew Hamilton

[fftlog-f90](https://github.com/coccoinomane/fftlog-f90): extended Fortran 90 version of the FFTLog code by Andrew Hamilton to convolve a tabulated function with a Bessel functions, by coccoinomane

[fft-overlap](https://github.com/dappelha/fft-overlap): efficient implementations of ffts on multiple GPUs and across multiple nodes, by dappelha. Overlapping data transfer on multiple levels.

[fftpack](https://github.com/fortran-lang/fftpack): double precision version of original fftpack, from fortran-lang

[FFTPack](https://github.com/keurfonluu/FFTPack): easily usable package of functions using wrapping the Fortran 77 FFTPack library, by keurfonluu

[fftw3_wrapper](https://github.com/kuanchihwang/fftw3_wrapper): Fortran wrapper library around the [FFTW](https://www.fftw.org/) C library that tries to mimic the Matlab and NumPy interfaces, by Kuan-Chih Wang

[kissfft-f](https://github.com/zoziha/kissfft-f): wrapper by zozhia for [KISS FFT](https://github.com/mborgerding/kissfft), a mixed-radix Fast Fourier Transform in C

[modern_fftpack](https://github.com/jlokimlin/modern_fftpack): Fortran 2008 library of fast Fourier transforms -- an object-oriented modernization of NCAR's FFTPACK5.1., by jlokimlin

[fstpack](https://github.com/thkrz/fstpack): library of Fast Stockwell transforms, including CUDA support, by Thomas Kreuzer

[nufft](https://github.com/biotrump/nufft): code for the 1D, 2D and 3D non-uniform FFTs, from biotrump

## File I/O
[capnp-fortran](https://github.com/HaoZeke/capnp-fortran): implementation of Cap'n Proto serialization: the wire format runtime, stream framing, the packed codec, canonicalization, and a capnpc-fortran schema compiler backend, by Rohit Goswami. No C library underneath; only iso_fortran_env kinds and, for the optional C API, iso_c_binding.

[cfgio](https://github.com/pkgpl/cfgio): Fortran config file parser, by pkgpl

[ciftbx](https://github.com/yayahjb/ciftbx): tool box of routines for manipulating Crystallographic Information File ([CIF](https://www.iucr.org/resources/cif)) data, by Sydney R. Hall and Herbert J. Bernstein

[Convert Precision](https://github.com/p-costa/convert-precision): converts large binary files in parallel from/to single to/from double precision, using MPI-I/O, Pedro Costa. The code assumes that the each file contains only single- or double-precision floating-point.

[cprnc](https://github.com/ESMCI/cprnc): tool for analyzing a netCDF file or comparing two netCDF files, from Earth System Model Computational Infrastructure

[csv_read_row](https://github.com/ivan-pi/csv_read_row): read numeric CSV data into arrays, one row at a time, calling the C++ [fast_float](https://github.com/fastfloat/fast_float) library, by Ivan Pribec

[dataset1d](https://github.com/perrette/dataset1d): in-memory netCDF Dataset for fortran, for 1-D arrays only (so making it more similar to a pandas DataFrame), by perrette

[easy-netcdf](https://github.com/onepieceze/easy-netcdf): OOP Interface to the [netcdf Fortran library](https://github.com/Unidata/netcdf-fortran), by onepieceze

[EasyNC](https://github.com/Roadelse/EasyNC): encapsulation for Fortran netcdf I/O with different data type, dimension, struct data, etc., by Roadelse

[fcat](https://github.com/soonsimple/fcat): port of `cat` command used to concatenate file(s) to standard output, by soonsimple

[fcore](https://github.com/jchristopherson/fcore): string handling and i/o routines, by jchristopherson

[fed](https://github.com/degawa/fed): functions to make it easier to create Fortran edit descriptors, by Tomohiro Degawa

[FiNeR](https://github.com/szaghi/FiNeR): IO of INI (config) files for modern (2003+) Fortran projects, by szaghi and kostyfisik

[fJSchema](https://github.com/nncarlson/fjschema): modern Fortran library for JSON Schema validation, by Neil Carlson. It implements a subset of JSON Schema Draft 2020-12, compiles a schema once, and checks documents from files or strings, using [fYAJL](https://github.com/nncarlson/fyajl) to parse JSON. Diagnostics identify the offending value and the schema rule it violated.

[flexout](https://github.com/BoldingBruggeman/flexout): Fortran-based flexible output manager with support for NetCDF and text formats, by Jorn Bruggeman et al.

[flibcsv](https://github.com/freevryheid/flibcsv): bindings by Andre Smit to [libcsv](https://github.com/rgamble/libcsv), a fast and flexible CSV library written in pure ANSI C that can read and write CSV data

[fmmap](https://github.com/PierUgit/fmmap): provides some of the features of the C posix or Windows memory mapped files under a simple and unique Fortran interface, by PierUgit. Two uses are allocating arrays that are potentially bigger the RAM+swap size, and which are backed in a temporary file (anonymous mapping), and opening existing files or creating new files, and mapping them to an array.

[fortdb](https://github.com/jpf-x/fortdb): Fortran Database (binary) file definition that allows easy reading and writing of datasets, with Fortran and Python interfaces, by jpf-x

[fortio](https://github.com/lazy-fortran/fortio): library for a defined subset of NetCDF and HDF5, by Christopher Albert. It reads and writes these formats without linking NetCDF, HDF5, zlib, or another compression library.

[FORtran-based Binary-io Interface Toolkit (forbit)](https://github.com/koseiohara/forbit): Python class calling Fortran to read no-header binary files, by Kosei Ohara

[FortranDirectAccess](https://github.com/koseiohara/FortranDirectAccess): module to read or write binary files, with NaN is detected before output and after input, by Kosei Ohara. Functions are available for scalar, 1D, 2D, and 3D variables that are single or double precision.

[FORTRAN-Input-Output-Toolbox](https://github.com/bryand4140/FORTRAN-Input-Output-Toolbox): subroutines for reading and writing matrices to CSV files and printing vectors and matrices, by Bryan Durham

[Fortran IO Netcdf Assembly (FIONA)](https://github.com/dongli/fiona): encapsulates netCDF library for easy use, by Li Dong et al.

[Fortran Data Compression](https://github.com/SokolAK/Fortran-Data-Compression): sample programs demonstrating the ability to compress/decompress data on the fly when writing to or reading from a file in Fortran using named pipes (FIFOs), by SokolAK

[Fortran 90 General I/O Interface (F90GIO)](https://github.com/cd10kfsu/F90GIO): provides I/O interface for NetCDF, HDF4, HDF5 reading and writing, by Cheng Da

[fortran_huffman](https://github.com/Euler-37/fortran_huffman): Huffman code compression, by Euler-37

[fortran-messagepack](https://github.com/Sinfaen/fortran-messagepack): prototype library for [MessagePack](https://msgpack.org/index.html) (an efficient binary serialization format) support in Fortran, by Kelly Schultz

[Fortran-OpenPMD-File-Writers](https://github.com/UCLA-Plasma-Simulation-Group/Fortran-OpenPMD-File-Writers): writes in parallel 2D/3D mesh field data and particle data into HDF5 files using the OpenPMD standard, by Frank S. Tsung et al.

[FortranProcessingLibrary](https://github.com/pimentafm/FortranProcessingLibrary): library designed to facilitate the reading, writing and processing of data in the netCDF format, by Fernando Martins Pimenta. It reads and writes data up to 4 dimensions in a very simpler way using dynamic data structures and dynamic modules.

[fortran-sperr](https://github.com/ofmla/fortran-sperr): interface bindings by Oscar Mojica to [SPERR](https://github.com/NCAR/SPERR), a lossy scientific (floating-point) data compressor in C and C++ that produces one of the best rate-distortion curves

[Fortran-YAML](https://github.com/BoldingBruggeman/fortran-yaml): lightweight YAML parser written in object-oriented Fortran, by jombr et al.

[fortran-yaml-cpp](https://github.com/Nicholaswogan/fortran-yaml-cpp): YAML parser for Fortran matching the YAML 1.2 spec, by Nick Wogan. This package uses the C++ package yaml-cpp to parse yaml documents and then stores the data in Fortran derived types created by fortran-yaml.

[fortran-zstd](https://github.com/interkosmos/fortran-zstd): Fortran 2018 interface bindings to selected [Zstandard](https://facebook.github.io/zstd/) functions, by interkosmos. Zstandard is a fast compression algorithm, providing high compression ratios.

[fortxarray](https://github.com/egiovan/fortxarray): lightweight, modern, object-oriented wrapper for NetCDF designed for seamless interoperability with Python's Xarray, by Edmondo Giovannozzi (ENEA). It abstracts NetCDF's complex C-style API into a simple, crash-safe Fortran type.

[fortzip](https://github.com/lazy-fortran/fortzip): DEFLATE (RFC 1951), zlib (RFC 1950) and gzip (RFC 1952) compression and decompression with CRC-32 and Adler-32, by Christopher Albert

[fyajl](https://github.com/nncarlson/fyajl): streaming JSON parser that implements the YAJL 2.1 parsing features exposed by [YAJL-Fort 1.4](https://github.com/nncarlson/yajl-fort), by Neil Carlson. It delivers SAX-style events through type-bound callbacks, allowing applications to populate their own data structures directly and enforce application-specific constraints during parsing, without constructing an intermediate JSON tree.

[fvtkhdf](https://github.com/nncarlson/fvtkhdf): library providing a high-level, object-oriented interface for generating VTKHDF files, a relatively new HDF5-based VTK file format used by ParaView, by Neil Carlson. It is designed for high-performance computing (HPC) applications, offering robust MPI-parallel output via HDF5, while also supporting serial workflows.

[Fyaml](https://github.com/noaa-oar-arl/Fyaml): simple YAML parser, by Barry Baker. It supports basic YAML features including nested structures, sequences, various data types (strings, integers, floats, booleans, nulls), comments, anchors, and aliases.

[H5_Assist](https://github.com/EcohydrologyTeam/H5_Assist): HDF5 interface libraries for Fortran, Java, and C#, by EcohydrologyTeam

[HDF5 Fortran Wrapper](https://github.com/richardfoltyn/hdf5-fortran-wrapper): small wrapper implementing a simple interface to store and load high-dimensional arrays in Fortran, by Richard Foltyn. It is easier to use than the low-level API provided by the official HDF5 library.

[HDF5_utils](https://github.com/jterwin/HDF5_utils): high level interface to HDF5, by Justin Erwin. The library aims to abstract most of the HDF5 types, read/write datasets of multiple types and ranks, read/write full assumed-shape arrays, remove the need to pass dimensions, read/write attributes to file/group/datasets, provide the ability to create groups, access datasets by either absolute or relative path, check if a dataset/object exists, and get rank and size of a dataset, either to check dimensions or to allocate array before reading.

[Hierarchical Data Format in Fortran (HDFor)](https://github.com/szaghi/HDFor): reader and writer of the HDF5 file format, creating files that h5dump, h5py and ParaView open, by Stefano Zaghi. It is faster than HDF5 library 2.3.0.

[High Performance Parallel Data Interface to HDF5 (h5part)](https://github.com/zoziha/h5part): interface to the structured HDF5 data format that stores multiple time-step data for particle simulation scenarios and can be used for ParaView / VisIt visualization, by zoziha

[IO Fortran Library](https://github.com/acbbullock/IO-Fortran-Library): module providing high level routines for doing internal and external IO, by Austin C. Bullock. In particular, the module provides a handful of generic interfaces for performing string-based and array-based IO that are useful for recording program data, reading data into programs, and for writing formatted logs and output. 

[io_utilities](https://github.com/arjenmarkus/io_utilities): modules to help with input and output, by Arjen Markus: <b>cmdparse</b> parser for minimalistic commands (keyword and zero or more arguments), <b>keyvars</b> read in INI-files and fill in the values of the variables automatically, can also save the data in an INI-file, <b>progressbar</b> presents a progress bar on the screen (supports different styles)

[json-fortran](https://github.com/jonathanschilling/json-fortran): KISS Fortran routines to write (multi-dimensional) data as JSON, by Jonathan Schilling

[json-fortran-benchmarks](https://github.com/jacobwilliams/json-fortran-benchmarks): benchmarks for JSON Fortran parsers, by jacobwilliams. Also comparison to Python. Discussed [here](https://fortran-lang.discourse.group/t/a-new-json-library/2197/11)

[h5fortran-mpi](https://github.com/scivision/h5fortran-mpi): HDF5-MPI parallel Fortran object-oriented interface, from scivision

[hdf5-benchmark](https://github.com/scivision/hdf5-benchmark): benchmarking speed of HDF5 writes from MPI parallel workers, by scivision

[hdf5_wrapper](https://github.com/cbusta/hdf5_wrapper): Fortran wrapper for HDF5 (.h5 files), by Christian Bustamente. It provides a simpler interface that allows easy writing and reading of h5 files for double precision and integer arrays of up to six dimensions. On top of the Fortran wrapper, the package provides a Matlab function that simplifies the process of reading entire h5 files.

[Object-oriented Fortran 2018 HDF5 interface](https://github.com/fccf/hdf5_interface): very simple single-file/module access to HDF5, by fccf. More advanced object-oriented Fortran HDF5 access is also available but not compatible with HDF5 1.10 like this program.

[HDF5 wrapper](https://github.com/mpickem/hdf5_wrapper): minimalistic hdf5 wrapper for Fortran90/95, by Matthias Pickem

[M_display](https://github.com/urbanjost/M_display): standard Fortran 95 module for printing scalars, vectors, and matrices to external files, by urbanjost. The module can display variables of default kind of all intrinsic types (integer, real, complex, logical, and character), and add-on modules are provided for data of the nondefault kind. 

[modernfortran-libs](https://github.com/sakamoti/modernfortran-libs): module that simulates the GNU Octave [dlmread](https://octave.sourceforge.io/octave/function/dlmread.html) and [dlmwrite](https://octave.sourceforge.io/octave/function/dlmwrite.html) functions to read and write text files, and a generic doubly linked list module, by Yuichiro Sakamoto

[movingAverage](https://github.com/koseiohara/movingAverage): compute moving average field for various grid sizes for 1, 2, and 3 dimensional data read from a file, by Kosei Ohara

[mpi-libfdf-parser](https://github.com/neelravi/mpi-libfdf-parser): modern Fortran-based parser for parsing input files, by neelravi. It uses the LibFDF library and works with sequential as well as multinode calculations.

[h5fortran](https://github.com/geospace-code/h5fortran): Simple, robust, thin HDF5 polymorphic Fortran read/write interface, by geospace-code

[Max_diff_nc](https://github.com/lguez/Max_diff_nc): compares two NetCDF files, by Lionel Guez. Only NetCDF variables with type NC_FLOAT or NC_DOUBLE are compared. 

[mkcdf](https://github.com/HiroyukiTomita/mkcdf): makes netCDF file from fortran binary file, by Hiroyuki Tomita

[mo_netcdf](https://github.com/schaefed/mo_netcdf): object-oriented wrapper around the NetCDF Fortran 90 interface, by David Schaefer et al.

[nc4fortran](https://github.com/geospace-code/nc4fortran): object-oriented Fortran NetCDF4 interface, by geospace-code

[nc4f.pack](https://github.com/han190/nc4f.pack): interface to the NetCDF C library, by Han Tang. It provides a small in-memory model for NetCDF dimensions, attributes, variables, and groups.

[ncdf](https://github.com/zerothi/ncdf): library to ease the creation of NetCDF files using a standard interface without the need to keep track of file, variable and attribute ID's, by Nick Papior

[ncdfutil](https://github.com/geoschem/ncdfutil): routines for netCDF I/O, by Bob Yantosca and Melissa Sulprizio

[neasy-f](https://github.com/PlasmaFAIR/neasy-f): simple wrapper for netCDF-Fortran, from PlasmaFAIR. Rather than attempting to be a feature-complete replacement, neasy-f wraps some common functions together and is opinionated about usage.

[NetCDF95](https://github.com/lguez/NetCDF95): interface to the NetCDF library, by Lionel Guez. Compared to the Fortran 90 NetCDF interface, the NetCDF95 interface is meant to be friendlier and more secure, for example freeing the user from the cumbersome task of handling the error status.

[NetCDF Input-Output (NCIO)](https://github.com/alex-robinson/ncio): simple Fortran interface to NetCDF reading and writing, by alex-robinson

[nml](https://github.com/alex-robinson/nml): Fortran namelist I/O module intended to provide a small upgrade to native Fortran namelist functionality, by alex-robinson

[oo_hdf](https://github.com/rjgtorres/oo_hdf): object-oriented Fortran HDF5 module, by Ricardo Torres. This library aims to create a group of classes in Fortran to interact with HDF5.

[parallelIO](https://github.com/larsbuntemeyer/parallelIO): environment to write NetCDF files in parallel and serial mode using NetCDF4 and MPI, by Lars Buntemeyer. The code is used testing different MPI strategies and parallel IP for the regional climate model [REMO](https://www.remo-rcm.de/).

[parquet-fortran](https://github.com/etempel/parquet-fortran): read and write parquet files, with the table's schema and metadata defined in the MAML format and converted to VOTable-style metadata in the parquet header, by Elmo Tempel. Around that sit the utilities a program reading columnar data usually needs — statistics, numerics, astronomy, random numbers and spatial search, program infrastructure — each importable on its own, and most of them free of any Arrow dependency.

[plot3dtool](https://github.com/Adermr/plot3dtool): library providing uniform interfaces helping process files in PLOT3D format, by Zhenling Jia. PLOT3D is a standard file format in computational fluid dynamics used for storing grid and results data.

[protobuf-fortran](https://github.com/jacobwilliams/protobuf-fortran): implementation of Protocol Buffers: a runtime library for the binary wire format, and protoc-gen-fortran, a protoc plugin (written in Fortran) that generates Fortran modules from .proto files, by Jacob Williams. Protobuf is Google’s language-neutral, platform-neutral, extensible mechanism for serializing structured data – XML, but smaller, faster, and simpler.

[qfyaml](https://github.com/yantosca/qfyaml): quick Fortran YAML parser, by Bob Yantosca

[readbyte](https://github.com/obreschkow/readbyte): simple routine to read individual bytes and 4/8-byte reals and integers from any file, by Danail Obreschkow

[Return of JSON for Fortran (rojff)](https://github.com/everythingfunctional/rojff): with an interface inspired by [jsonff](https://gitlab.com/everythingfunctional/jsonff), the data semantics and parser are redesigned to allow for high performance, by Brad Richardson and kmorris

[rsfio](https://github.com/pkgpl/rsfio): [RSF file](https://reproducibility.org/wiki/Guide_to_RSF_file_format) input/output module, by Wansoo Ha, independent from [Madagascar](https://reproducibility.org/wiki/Main_Page). It can be used to read and write integer and single precision real and complex data in up to 9 dimensions, with a separate header text file.

[sci-format-io](https://github.com/aminilia/sci-format-io): scientific I/O converters that read NetCDF-4 datasets and write Zarr v3 (zarr_format: 3) and WMO GRIB2 (Edition 2) files directly from scratch — paired with an automated read/write/storage efficiency benchmark and cross-language verification & validation suite (verified against zarr-python v3 and ECMWF ecCodes), by Amin Ilia

[SDF_FORTRAN](https://github.com/Warwick-Plasma/SDF_FORTRAN): library for accessing files in the SDF (self-describing file) format, by Keith Bennett et al.

[Self-Baked-Fortran-NetCDF-Library](https://github.com/han190/Self-Baked-Fortran-NetCDF-Library): light-weight NetCDF C Library wrapper and an intermediate interface, by Han Tang. The major difference between this library and most of the other implementations (for example nc4fortran) is that this library is built on top of NetCDF C library directly.

[serialbox](https://github.com/GridTools/serialbox): data serialization library and tools for C/C++ and Fortran, from GridTools

[smartpars](https://github.com/grofz/smartpars): class to read / load from file / dump to file a bunch of parameters, by Zdenek Grof

[stl-fortran](https://github.com/jacobwilliams/stl-fortran): Fortran STL (stereolithography) File I/O, by Jacob Williams

[SUIO](https://github.com/pkgpl/SUIO): library for input/output of SU files, by Wansoo Ha, independent from the [Seismic Unix](https://wiki.seismic-unix.org/start) package

[sz3_simple_example](https://github.com/ofmla/sz3_simple_example): bindings by Oscar Mojica for the [SZ3 lossy compression library](https://github.com/szcompressor/SZ3), allowing seamless integration of SZ3 compression capabilities into Fortran projects

[table-for-fortran](https://github.com/aschneeberger/table-for-fortran): table for Fortran working in a similar way as for Astropy or pandas, by aschneeberger. Currently reads and writes csv.

[TinyTOML](https://github.com/archermarx/TinyTOML): small, single-file TOML parser, by Thomas Marks

[toml-f](https://github.com/toml-f/toml-f): TOML parser implementation for data serialization and deserialization in Fortran. [jonquil](https://github.com/toml-f/jonquil) provides a compatibility layer to enable TOML Fortran using libraries to consume JSON as well as allow JSON consuming libraries to try out TOML.

[Unidata NetCDF Fortran Library](https://github.com/Unidata/netcdf-fortran): The Unidata network Common Data Form (netCDF) is an interface for scientific data access and a set of freely-distributed software libraries that provide an implementation of the interface. The netCDF library also defines a machine-independent format for representing scientific data.

[VTKFortran](https://github.com/szaghi/VTKFortran): parse and emit files conforming VTK (XML) standard, by szaghi et al.

[yaFyaml](https://github.com/Goddard-Fortran-Ecosystem/yaFyaml): Fortran-based YAML parser, from Goddard-Fortran-Ecosystem. The rationale for this one is simply to be compatible with the containers in gFTL

[yajl-fort](https://github.com/nncarlson/yajl-fort): object-oriented interface to the YAJL C library, which is an event-driven parser for JSON data streams, by Neil Carlson

[zarr-fortran](https://github.com/jacobwilliams/zarr-fortran): implementation of Zarr, the format for chunked, compressed N-dimensional arrays, by Jacob Williams. Read and write Zarr v2 and v3 arrays and groups.

[zip-fortran](https://github.com/jacobwilliams/zip-fortran): read, write and modify ZIP archives, by Jacob Williams. Implements DEFLATE compression and decompression, ZIP64 support, and CRC checking.

## Finite Elements
[CalculiX](https://github.com/Dhondtguido/CalculiX): 3D structural finite element program by Guido Dhondt and Klaus Wittig

[calliope](https://github.com/mfeproject/calliope): project by N. N. Carlson to create general 1D, 2D, and 3D GWMFE reference codes, implemented in modern object-oriented Fortran, that will replace the original archaic Fortran 77 codes in [legacy-gwmfe](https://github.com/mfeproject/legacy-gwmfe), associated with paper N. N. Carlson and K. Miller, [Design and Application of a Gradient-Weighted Moving Finite Element Code II: in Two Dimensions](https://epubs.siam.org/doi/10.1137/S1064827594269561), SIAM J. Sci. Comput., 19(3), 766-798 (1998)

[CEOS](https://github.com/josemthiesen/CEOS): non linear finite element code by josemthiesen and BrunoKlahr

[easifem-base](https://github.com/easifem/base): framework for developing finite element code in modern Fortran for solving PDEs, by vickysharma0812

[elmerfem](https://github.com/ElmerCSC/elmerfem): finite element software for numerical solution of partial differential equations. Elmer is capable of handling any number of equations and is therefore ideally suited for the simulation of multiphysical problems.

[feappv](https://github.com/sanjayg0/feappv): free personal version of the [FEAP](http://projects.ce.berkeley.edu/feap/) (A Finite Element Analysis Program), associated with the book [The Finite Element Method: Its Basis and Fundamentals, 7th ed.](https://www.elsevier.com/books/the-finite-element-method-its-basis-and-fundamentals/zienkiewicz/978-1-85617-633-0), by O.C. Zienkiewicz, R.L. Taylor and J.Z. Zhu, Elsevier, Oxford, 2013

[FEM](https://github.com/viktorrobin/FEM): finite element modelling in Fortran for structural problems, solid mechanics, geotechnic and artificially structured soil, by Victor Robin

[fem_solver](https://github.com/jchristopherson/fem_solver): library for building and solving finite element models, by Jason Christopherson. It includes formulations for thermal, electrical, electrostatic, and structural problems, backed by shared mesh, assembly, constraint, and solver tools.

[Finite Element Multiphysics PARallel solvers (FEMPAR)](https://github.com/fempar/fempar): scientific software for the simulation of problems governed by partial differential equations (PDEs). It provides a set of state-of-the-art numerical discretizations, including finite element methods, discontinuous Galerkin methods, XFEM, and spline-based functional spaces.

[fortfem](https://github.com/lazy-fortran/fortfem): library for finite-element and boundary-element methods, with structure-preserving (finite-element exterior calculus) discretisations, open-boundary operators and sparse direct solves, by Christopher Albert et al.

[fortran_cubatures](https://github.com/willklausler/fortran_cubatures): numerical integration - primarily Gaussian integration - derived type for finite elements in 1 to 3 dimensions, by Will Klausler. Unit tests verify sum of weights, abscissae means, and polynomial integration.

[fortran_shapefuncs](https://github.com/willklausler/fortran_shapefuncs): interpolation function derived type for standard domains (Lagrange) and infinite domains for finite elements in 1 to 3 dimensions, providing the functions as well as first and second derivatives with respect to the natural coordinates, by Will Klausler.

[FrontISTR](https://github.com/FrontISTR/FrontISTR): Large-Scale Parallel FEM Program for Nonlinear Structural Analysis, by Naoki Morita et al.

[hp3d](https://github.com/Oden-EAG/hp3d): scalable MPI/OpenMP hp-adaptive finite element software library for complex multiphysics applications, by Stefan Henneking et al.

[HypFEM](https://github.com/md861/HypFEM): enriched finite element solution space based numerical solver for initial-boundary value problems in hyperbolic linear PDEs, by md861

[metis-fpm](https://github.com/gnikit/metis-fpm): Fortran API and a source repackaging by gnikit of [METIS](https://github.com/KarypisLab/METIS), a set of serial programs for partitioning graphs, partitioning finite element meshes, and producing fill reducing orderings for sparse matrices, from KarypisLab

[MultiFEBE](https://github.com/mmc-siani-es/MultiFEBE): associated with paper [MultiFEBE: A multi-domain finite element–boundary element solver for linear mixed-dimensional mechanical problems](https://www.sciencedirect.com/science/article/pii/S2352711022001832), by D.R. Bordón, G.M. Álamo, L.A. Padrón, J.J. Aznárez, O. Maeso, SoftwareX 20, 101265, 2022

[MYSTRAN](https://github.com/dr-bill-c/MYSTRAN): general purpose finite element analysis computer program for structures that can be modeled as linear (i.e. displacements, forces and stresses proportional to applied load), by dr-bill-c et al.

[NASTRAN-95](https://github.com/nasa/NASTRAN-95): NASA Structural Analysis System, a finite element analysis program (FEA) completed in the early 1970's

[Nodal Position Finite Element Method (NPFEM)](https://github.com/PeachYao/NPFEM): robust approach for finite element analysis that uses nodal positions rather than displacements to evaluate element strain and strain energy, by Fuzhen Yao

[OpenRadioss](https://github.com/OpenRadioss/OpenRadioss): industry-proven analysis solution that helps users evaluate and optimize product performance for highly nonlinear problems under dynamic loadings. For more than 30 years, organizations have used Altair Radioss to streamline and optimize the digital design process, replace costly physical tests with quick and efficient simulation, and speed up design optimization iterations.

[OpenSTAP](https://github.com/HaoguangYang/OpenSTAP): FEM solver by Haoguang Yang based on [STAP90](https://github.com/xzhang66/STAP90) by Xiong Zhang. Basic elements and some advanced elements and methods are added, as well as an Abaqus interface.

[ParaFEM](https://github.com/ParaFEM/ParaFEM): open source parallel finite element analysis library that is documented by the text book "Programming the Finite Element Method"

[ParallelFEM-Fortran](https://github.com/chennachaos/PFEMFort): Parallel programming for Finite Element Analysis using Fortran and PETSc, by chennachaos. This code includes several parallel implementations for the Lapalace equation and linear elasticity in 2D and 3D.

[ParMETIS for fpm](https://github.com/gnikit/parmetis-fpm): Fortran API and a source repackaging by gnikit of [ParMETIS](https://github.com/KarypisLab/ParMETIS), an MPI-based library for partitioning graphs, serial programs for partitioning graphs, partitioning finite element meshes, and producing fill reducing orderings for sparse matrices, from KarypisLab

[PhiPsi_XFEM_Fortran_Codes_Early_Version](https://github.com/PhiPsi-Software/PhiPsi_XFEM_Fortran_Codes_Early_Version): computational solid mechanics program, which involves the extended finite element method (XFEM), as well as the finite element method (FEM), by Shi Fang. Supported analysis types are 2D and 3D static analysis, 2D and 3D hydraulic fracturing analysis, 2D and 3D dynamic analysis, and 2D field problems analysis.

[rbf](https://github.com/nasa/rbf): mode shape interpolation via radial basis functions, by Steven J. Massey

[sam-lib](https://github.com/SAP/sam-lib): collection of FORTRAN 77 subroutines, originally by Kolbein Bell, for handling different tasks in finite element method solvers, such as the assembly of element matrices into their global counterparts, solving global linear systems of equations, solving eigenvalue problems, and some other lower-level matrix utilities

[simple Discrete Element Method (sDEM)](https://github.com/GongZheng-Justin/sDEM): simple parallel DEM code by Zheng Gong, with the following features: MPI parallelization by means of 2D Domain Decomposition, the ability to handle particles with different diameters, both linear and non-linear contact force models, and NBS-Munjiza (Non Binary Search - Munjiza) contact search algorithm

[tensor-algebra](https://github.com/CfKu/tensor-algebra): some frequently required methods for the implementation of problems in the field of continuum mechanics, e.g. tensor algebra, by CfKu. These methods are usually needed and used to implement user subroutines in finite element software written in Fortran.

## Fortran Books and Tutorials
[coarray-tutorial](https://github.com/tkoenig1/coarray-tutorial): short tutorial using gfortran, ifort, or NAG Fortran, by Thomas Koenig

[Computational_Techniques](https://github.com/jaqg/Computational_Techniques): Computational Techniques and Numerical Calculations course of the Erasmus Mundus [Theoretical Chemistry and Computational Modelling Master's program](https://www.emtccm.org/). Part 1 introduces Fortran, and later parts discuss numerical methods.

[Computing-science-with-Fortran](https://github.com/RUMONMD89/Computing-science-with-Fortran): set of Jupyter notebooks that teach Fortran through a 3D simulation of heat conduction in a box, using [ParaView](https://www.paraview.org/download/) for visualization, by RUMONMD89

[compute-course-public](https://github.com/jonaslindemann/compute-course-public): course material for the [COMPUTE course - Scientific Program in Python and Fortran](https://www.compute.lu.se/courses/upcoming-courses/course/article/scientific-computing-with-python-and-fortran/) by Jonas Lindemann

[easy](https://github.com/urbanjost/easy): steps to setup a GitHub repository with the Fortran Package Manager, and GitHub actions including [FORD](https://github.com/Fortran-FOSS-Programmers/ford) documentation and unit tests, by urbanjost

[ex-f90ish](https://github.com/richmit/ex-f90ish): small programs illustrating some of features of modern Fortran from the perspective of a FORTRAN 77 programmer, by Mitch Richling. His [tutorial](https://www.mitchr.me/SS/exampleCode/Fortran.html) has links to these codes.

[fidbits](https://github.com/sourceryinstitute/fidbits): Fortran tidbits: random code snippets produced in conversations that seem worth preserving for future reference, by Damian Rouson et al. They illustrate features of modern Fortran.

[finding-uninitialised-vars-fortran-skillshare](https://github.com/SeanBryan51/finding-uninitialised-vars-fortran-skillshare): describes how to find uninitalized variables using ifx, ifort, and gfortran compiler options and mentions the DDT debugger, by Sean Bryan

[fortran](https://github.com/alexpacheco/fortran): files (TeX, PDF, Exercise and Example codes) for HPC Training on Fortran, by alexpacheco

[Fortran90_Basics](https://github.com/brito-leonardo/Fortran90_Basics): codes to learn the structure and first useful commands in Fortran 90 language, by brito-leonardo

[fortran2018-examples](https://github.com/scivision/fortran2018-examples): Fortran 2018 standard examples with broad applications, from SciVision

[Fortran4Researchers](https://github.com/WarwickRSE/Fortran4Researchers): code and slides for a 1-day course [Fortran for Researchers](https://warwick.ac.uk/research/rtp/sc/rse/training/fortran4res/), by Heather Ratcliffe and Chris Brady

[fortran-cpp-equivalents](https://github.com/jeffhole/fortran-cpp-equivalents): collection of Modern Fortran and Modern C++ code snippets showing similar structures and processes between them, by Jeff Hole

[FortranCourse](https://github.com/pvthinker/FortranCourse): short course with each concept illustrated by a Fortran program, by Guillaume Roullet

[fortran_examples](https://github.com/ECCC-ASTD-MRD/fortran_examples): examples using advanced features of Fortran, by Philippe Carphin, Samuel Gilbert, and Michel Valin

[fortran-examples](https://github.com/maruthinh/fortran-examples): examples of cross-platform (Windows and Linux) compilation of Fortran codes using CMake, using LAPACK and compiling using Intel MKL via CMake, Fortran-C interoperability, and Fortran-CUDA interoperability, by maruthinh

[fortran_experiments](https://github.com/JorgeG94/fortran_experiments): simple progressive lessons on using CMake to build Fortran projects, by Jorge Luis Gálvez Vallejo

[FORTRAN_INTRO](https://github.com/morten-engsvang/FORTRAN_INTRO): intro exercises for the [multi-scale modelling summerschool](https://www.helsinki.fi/en/researchgroups/multi-scale-modelling/summer-school) 2023 in Lahti, by Morten Engsvang

[Fortran-Mixed](https://github.com/NicoClinco/Fortran-Mixed): examples of the usage of Fortran with the OOP paradigm, by Nico Clinco. There are examples of calling Python and C and using MPI.

[Fortran-MOOC](https://github.com/gjbex/Fortran-MOOC): reading material, source code, and software stack for the PRACE MOOC on [Fortran for scientific programming](https://www.futurelearn.com/courses/fortran-for-scientific-computing), by Geert Jan Bex et al.

[fortrangrammar](https://github.com/drunkmonoid/fortrangrammar): comprehensive, example-driven tutorial of Fortran 2023: every part of the language and the technologies around it, one topic per file, by drunkmonoid

[fortran_oop_as_a_second_language](https://github.com/acenet-arc/fortran_oop_as_a_second_language): Software-Carpentry-style workshop teaching object-oriented features of Fortran, from acenet-arc. Also [Ftn-sample-code](https://github.com/acenet-arc/Ftn-sample-code), example code for a Fortran workshop

[fortran-submodule](https://github.com/scivision/fortran-submodule): Examples of modern Fortran 2008 submodule, using Meson or CMake, from scivision. Fortran submodules allow easy switching in and out of features and extremely fast recompilation of large programs perhaps 100 times or more faster.

[FortranTip](https://github.com/Beliavsky/FortranTip): short instructional Fortran codes associated with Twitter [@FortranTip](https://twitter.com/fortrantip), by Beliavsky et al.

[fortran-tuto](https://github.com/HamzaM3/fortran-tuto): code of the Fortran [video tutorial](https://www.youtube.com/watch?v=__2UgFNYgf8&ab_channel=DerekBanas) by Derek Banas

[githubactions_intro](https://github.com/ofmla/githubactions_intro): introduces Github Actions as a tool for lightweight automation of scientific data workflows, with examples in Python and Fortran using gnuplot, by Oscar Mojica

[Intermediate Modern Fortran](https://github.com/ARCHER2-HPC/archer2-fortran-inter): intermediate course focusing on some of the more recent features which are central to Modern Fortran, by Kevin Stratford. Two main topics are the facilities in Fortran for abstraction and polymorphism provided by classes and interfaces, and the facilities for formal interoperability with ANSI C. Slides with exercises are [here](https://epcced.github.io/2025-05-22-MO-Fortran-inter/).

[Introduction to Fortran](https://github.com/EPCCed/2025-05-19-MO-Fortran-intro): course from the UK Met Office aimed at users and developers who know how to program, but have little or no experience in Fortran, and those who may wish to have a refresher in Fortran, by Julien Sindt and William Lucas.

[Introduction to Fortran Debugging](https://github.com/aperezhortal/fortran_debugging_introduction): reviews the most common types of errors and
present simple ways to locate and correct those errors without the use of any debugging applications, by Andres Perez Hortal. The common errors are illustrated using simple Fortran applications where the simple debugging techniques are applied.

[Introduction to Modern Fortran](https://github.com/ARCHER2-HPC/archer2-fortran-intro): aimed at users and developers who know how to program, but have little or no experience in Fortran, and those who may wish to have a refresher in Fortran, by Kevin Stratford

[j3-papers](https://github.com/j3-fortran/j3-papers): grep-friendly mirror of official INCITS/Fortran (J3) standards committee document repository. It has submitted papers and meeting notes. Also [Fortran Proposals](https://github.com/j3-fortran/fortran_proposals), proposals for the standards committee, [generics](https://github.com/j3-fortran/generics), a project to refine concepts for potential features in Fortran 202Y that supports generic programming, and [fpp-202y](https://github.com/j3-fortran/fpp-202y), work files for proposed Fortran 202y preprocessor standardization.

[listings](https://github.com/modern-fortran/listings): code listings for [Modern Fortran: Building Efficient Parallel Applications](https://www.manning.com/books/modern-fortran), by Milan Curcic

[man-pages-fortran](https://github.com/AstroFloyd/man-pages-fortran): Man pages for the Fortran language. The description of the Fortran language in these man pages has been taken from the GNU Fortran Compiler documentation, version 5.3.0. They contain elements that follow the Fortran standard, and elements that are GNU extentions.

[M_intrinsics](https://github.com/urbanjost/M_intrinsics): man(1) pages for the standard Fortran intrinsics, with a secondary goal of providing a tested working example program for each intrinsic

[Modern-Fortran](https://github.com/WVUHPC/Modern-Fortran): materials for a 4-day [workshop](https://wvuhpc.github.io/Modern-Fortran/) covering Fortran and models of scientific parallel programming: OpenMP, OpenACC, CUDA Fortran and MPI, from WVU Research Computing

[modern-fortran](https://github.com/dvalters/modern-fortran): notes and code from the Fortran Modernisation workshop, by dvalters

[modern_fortran_book](https://github.com/jonaslindemann/modern_fortran_book): files to build the site [Modern Fortran in Science and Technology](https://modern-fortran-in-science-and-technology.readthedocs.io), by jonaslindemann

[Modern-Fortran-By-Example](https://github.com/roh6608/Modern-Fortran-By-Example): code from the YouTube [videos](https://www.youtube.com/user/hexafoil) by hexafoil 

[object_fortran](https://github.com/reinh-bader/object_fortran): examples of object-based and object-oriented techniques, by Reinhold Bader

[old-programming-idioms](https://github.com/arjenmarkus/old-programming-idioms): explains old-style programming idioms used in FORTRAN 77 programs, such as `array(*)` versus `array(:)`, array(10) as a starting point, COMMON blocks and BLOCK DATA, named and blank COMMON, the history of computers, equivalence, constants as actual arguments, intent, temporary arrays - non-contiguous arrays, implicit types, double precision versus kind, and other topics, by Arjen Markus

[OOP-Fortran-Examples](https://github.com/cmacmackin/OOP-Fortran-Examples): examples of using the object-oriented features in Fortran, taken from a presentation by Chris MacMackin at [RSECon 2019](https://rseconuk2019.sched.com/)

[open-catalog](https://github.com/codee-com/open-catalog): collaborative effort to consolidate expert knowledge on code guidelines for the correctness, modernization, security, portability, and optimization of code written in Fortran, C, and C++ programming languages, from Codee. Also [Top 10 Recommendations for Fortran Modernization](https://github.com/codee-com/fortran-modernization).

[RCDS-introduction-to-fortran](https://github.com/ImperialCollegeLondon/RCDS-introduction-to-fortran): introductory course delivered by Chris Cooling at the Imperial College London Graduate School.

[rocket-science](https://github.com/everythingfunctional/rocket-science): case study in modernizing legacy Fortran software, by Damian Rouson et al. This repository contains a modern mini-application for simulating solid rocket motors using an object-oriented, functional programming style in Fortran 2018, a legacy motor simulator demonstrating the solution of the same governing equations using a procedural programming style in Fortran 77/90, and a refurbished motor simulator demonstrating one modernization path for making the legacy solver object-oriented but without the radical redesign that affords the above purely functional programming style.

[Upgrading-to-Fortran90](https://github.com/nickbrady/Upgrading-to-Fortran90): programs from [Upgrading to Fortran 90](https://link.springer.com/book/10.1007/978-1-4612-2562-1) by Cooper Redwine (1995)

## Games and Puzzles
[3Drendering](https://github.com/stewmasterj/3Drendering): 3D engine written to Linux framebuffer, ray-casting, by Ross J. Stewart

[adventure](https://github.com/ghfbsd/adventure): original Fortran version of Adventure by Will Crowther, updated by ghfbsd to work with a modern Fortran compiler

[blocktran](https://github.com/fortran-gaming/blocktran): falling-block object-oriented Fortran 2018 game, with resizable playfield, from fortran-gaming

[Castlequest](https://github.com/Quuxplusone/Castlequest): parser adventure

[decwar](https://github.com/drforbin/decwar): historic [DECWAR](https://en.wikipedia.org/wiki/Decwar) FORTRAN IV code which has been modified to run on simh (standard TOPS-10 system), by Merlyn Cousins

[Empire for the PDP-10](https://github.com/DigitalMars/Empire-for-PDP-10): Empire Written In FORTRAN-10 for the PDP-10 Circa 1978, from DigitalMars

[fbingo](https://github.com/JMeyer1991/fbingo): fast and simple statistical simulations of bingo games, by JMeyer1991

[fcurses](https://github.com/stewmasterj/fcurses): module for Linux terminal control over cursor position, character drawing, raw keyboard input, and simple beep sounds, by Ross J. Stewart. Sufficent to write text based games in Fortran.

[FORage](https://github.com/sebastian-mutz/forage): simple, postapocalyptic, pigeon-themed expedition manager game, by Sebastian Mutz

[fortlife](https://github.com/owainkenwayucl/fortlife): Conway's Game of Life, written in Fortran 77 for the Open Watcom compiler on FreeDOS, but which also compiles on gfortran on Linux, by Owain Kenway

[FortranChess](https://github.com/menezesd/FortranChess): chess program by Dean Menezes

[fortranchessprogram](https://github.com/arbolis/fortranchessprogram): chess program where the user enters moves in notation such as e2-e4 and the board is displayed as text

[Fortran-Engine](https://github.com/hyper2snyper/Fortran-Engine): game engine in Fortran, only using C as a way to call NCurses functions for ease of display, by hyper2snyper. The games created are Snake, Tanks and Dungeon. 

[fortran-fun](https://github.com/interkosmos/fortran-fun): collection of text-based computer games and other small programs, by interkosmos

[Fortran_Meets_SDL](https://github.com/FrederikTobner/Fortran_Meets_SDL): Space Invaders using [SDL3](https://wiki.libsdl.org/SDL3/FrontPage), by Frederik Tobner

[fortran-raylib](https://github.com/interkosmos/fortran-raylib): interface bindings to raylib 4.5, for 2-D and 3-D game programming, by interkosmos

[fortran-snake](https://github.com/grofz/fortran-snake): classic "snake" game with several computer-controlled snakes, using [raylib](https://github.com/raysan5/raylib) for graphics, by grofz

[life](https://github.com/JeffIrwin/life): Conway's game of life, by Jeff Irwin

[mastermind](https://github.com/fortran-gaming/mastermind): classic MasterMind game in modern Fortran 2008, from fortran-gaming

[Rhythm-Game-Fortran](https://github.com/SomeUnusualGames/Rhythm-Game-Fortran): Rhythm Game using [raylib.f90](https://github.com/xeenypl/raylib.f90), by SomeUnusualGames

[rubik](https://github.com/JeffIrwin/rubik): Rubik's cube command line interface game, by Jeff Irwin

[SDL77](https://github.com/interkosmos/sdl77): C library for game programming in FORTRAN 77 that provides some glue code to access the software renderer of SDL 1.2, by interkosmos

[ForSudoku](https://github.com/vmagnin/ForSudoku): sudoku generator and solver, by Vincent Magnin

[TREK7](https://github.com/larsbrinkhoff/trek7): Star Trek simulation game written by Donald M. Ecclestone in the early 70ties for the PDP-10. The game was ported to VAX computers running VMS in 1978 by the author with the help of Dan Gahlinger.

[UCSD_p-Trek](https://github.com/Jim-F/UCSD_p-Trek): port of "Super Star Trek" to the standalone IBM PC version of the UCSD p-System, by Jim Fehlinger

[wumpus](https://github.com/YeonJu/wumpus): [Hunt the Wumpus](https://en.wikipedia.org/wiki/Hunt_the_Wumpus) game in Fortran, LISP, Prolog, and Literate-Java, by Yeon Ju

## General Purpose
[Algorithms](https://github.com/andreypudov/algorithms): The Laboratory of Algorithms, by Andrey Pudov.

[apps](https://github.com/urbanjost/apps): utility programs to evaluate FORTRAN77-like mathematical expressions in line mode, print specified columns of a file, split Fortran source file into individual files, find the pathname of commands and optionally perform commands on them, change case of free-format Fortran file or remove comments, issue Unix-like commands, compute checksums of files, and do other things, by urbanjost

[argparse-f](https://github.com/0382/argparse-f): Modern Fortran command line parser, implemented with OOP, by 0382 and zoziha

[argv-fortran](https://github.com/jacobwilliams/argv-fortran): a better get_command_argument for Fortran that returns the argument in an allocatable character string, by Jacob Williams

[AwesomeFortranLibraries](https://github.com/SourangshuGhosh/AwesomeFortranLibraries): modules for numerics, file I/O, and other topics by Sourangshu Ghosh for use in more complex codes

[Auto-generated time-stamped folder](https://github.com/zaman13/Auto-generated-time-stamped-folder): code for auto generating a time-stamped folder, log file, and data file (csv) to store results of each run of the code, by Mohammad Asif Zaman. The submodules can be easily incorporated in any program. Useful for cases when the same program must be run many times and the corresponding data must be saved in files.

[Batteries Included Fortran Library (BiF-lib)](https://github.com/ScottBoyce/bif): modules for dates, dynamic arrays, error handling, I/O, parsing equations, statistics, prime numbers, random number generation, finding roots, sorting, strings, and data types such as `list` and `dict` that mimic Python, by Scott Boyce

[BeFoR64](https://github.com/szaghi/BeFoR64): Base64 encoding/decoding library for FoRtran poor men, is a pure Fortran (KISS) library for base64 encoding/decoding for modern (2003+) Fortran projects

[cernlib](https://github.com/apc-llc/cernlib): large collection of general purpose libraries and modules maintained and offered in both source and object code form on the CERN central computers. Most of these programs were developed at CERN and are therefore oriented towards the needs of a physics research laboratory that is general mathematics, data analysis, detectors simulation, data-handling etc... applicable to a wide range of problems. [nanoncernlib](https://github.com/sly2j/nanocernlib) is a collection of commonly used cernlib routines packaged with cmake to easily build on modern systems.

[config_fortran](https://github.com/jannisteunissen/config_fortran): configuration file parser, by Jannis Teunissen et al. One creates configuration variables, by providing a default value and a description, reads a text file in which new values are specified for (some of) the variables, and uses the updated values in the program, so that there is no need to recompile.

[coretran](https://github.com/leonfoks/coretran): easy-to-follow library to make Fortran easier in general with wrapped interfaces, sorting routines, kD-Trees, and other algorithms to handle scientific data and concepts.

[cpu_timer](https://github.com/jlokimlin/cpu_timer): Fortran 2008 object-oriented library for computing elapsed CPU time, by Jon Lo Kim Lin

[evaluate.f](https://github.com/davidpfister/evaluate.f): routines for evaluating mathematical expressions contained in strings, a modernization by David Pfister of code by [George Benthien](https://gbenthien.net/strings/index.html)

[f90getopt](https://github.com/haniibrahim/f90getopt): getopt()- and getopt_long()-like functionality (similar to the C-functions) for Fortran 90, by Hani Andreas Ibrahim

[FACE](https://github.com/szaghi/FACE): Ansi Colors and Styles Environment, by szaghi et al.

[facsimile](https://github.com/FortranGoingOnForty/facsimile): terminal text editor with VSCode-style key bindings, by Matthew Forrester Wolffe

[fArgParse](https://github.com/Goddard-Fortran-Ecosystem/fArgParse): command line argument parsing for Fortran, from Goddard-Fortran-Ecosystem

[Fast Task (FTSK)](https://github.com/sebastian-mutz/ftsk): lightweight task manager and library supporting priorities, due dates, recurring tasks, tags, progress tracking, and JSON storage, by Sebastian G. Mutz. [ftsk-gui](https://github.com/sebastian-mutz/ftsk-gui) is a GUI for it and [ftsk-tui](https://github.com/sebastian-mutz/ftsk-tui) is a TUI for it.

[fclap](https://github.com/chselz/fclap): modular command-line argument parser inspired by Python's argparse usage style and partly by Rust's clap regarding features, by Christian Selzer and Lukas Wittmann. It provides typed values, generated help, structured non-terminating errors, groups, validators, parent parsers, and nested subcommands.

[files_f90](https://github.com/jordan4ibanez/files_f90): directory reader by jordan4ibanez

[FLAP](https://github.com/szaghi/FLAP): command Line Arguments Parser for poor people, by szaghi et al. A KISS pure Fortran Library for building powerful, easy-to-use, elegant command line interfaces

[flib](https://github.com/crshapiro/flib): standard library, function library, a tridiagonal matrix solver, and code for a doubly linked list, optimization, and interpolation

[flibs](https://github.com/philip-peterson/flibs): collection of modules that perform particular tasks, such as, providing interfaces to open=source C libraries, manipulating or examining strings in not too trivial ways, and implementing well-known abstract data types or data structures, by Arjen Markus

[flink](https://github.com/huangli712/flink): Flexible Fortran Modules and Subroutines for Scientific Computing

[Fommons](https://github.com/ffadrique/Fommons): collection of common low level components to support XFunit, FTL and Frypto, by Fran Martinez Fadrique

[forbear](https://github.com/szaghi/forbear): progress bar environment by szaghi and jhykes

[ForClust](https://github.com/gha3mi/forclust): manage and control a Linux system, such as adjusting the settings of the CPU and other components, by Seyed Ali Ghasemi

[Fortmacs](https://github.com/vermi-culous/Fortmacs): GNU Emacs 31.1 rewritten in modern Fortran (2018+), for Linux on x86-64 and aarch64, by vermi-culous. There is no Elisp: the configuration is a Fortran module compiled into the binary, and every rebuild is a numbered generation one can roll back to, as in Guix.

[fortran-constraint-checking](https://github.com/SuperInstance/fortran-constraint-checking): high-performance multi-language constraint checking — Fortran core with Python, Rust, and C bindings, optimized for AMD Zen 5 / AVX-512, by Casey Digennaro

[Fortran-corelib](https://github.com/richardfoltyn/fortran-corelib): string type, argument parser, logging, linked list, timedelta type, filesystem handling, and other basic functionality, by Richard Foltyn

[fortran-file](https://github.com/tkdhss111/fortran-file): functions for file manipulation, wrapping operating system commands, by Hisashi Takeda. The functions are `touch`, `cp`, `mv`, `rm`, `mkdir`, `rmdir`, `cldir`, `print` and `find`.

[Fortran General Library (FGL)](https://github.com/mobius-eng/FGL): code for bitstrings, exception handling, hash tables, lists, logging, queues, strings, sorting, JSON parsing, and other topics, from mobius-eng

[Fortran interfaces, classes and header extensions (fortiche)](https://github.com/davidpfister/fortiche): collection of various preprocessor macros designed to extend the current features of the Fortran standard, by davidpfister. 

[fortran-kdtree](https://github.com/dongli/fortran-kdtree): implementation of KD-Tree searching by dongli. KD-Tree is a standard data structure for indexing data, especially in 3D space.

[Fortran IFS and Arpege Toolkit (FIAT)](https://github.com/ecmwf-ifs/fiat): collection of selected Fortran utility libraries, extracted from the IFS/Arpege model, including drhook for tracing, gstats for timing, parkind to choose precision, mpl for MPI communication, mpi_serial for MPI dummy symbols compiled into static library, and other routines

[Fortran Input Parser](https://github.com/nextnano/FortranInputParser): typical application is the reading in of input parameters (input file) and material parameters (database) from two text files for e.g. a scientific code

[fortranlib](https://github.com/astrofrog/fortranlib): Collection of personal scientific routines in Fortran

[Fortran-Library](https://github.com/YifanShenSZ/Fortran-Library): Code for geometry transformations, nonlinear optimization, Fourier transforms, clustering, statistics, mathematics, linear algebra, strings, and chemistry

[fortran_notes](https://github.com/zmiimz/fortran_notes): containers and advanced data structures, hash functions, and design patterns

[FortranPatterns](https://github.com/farhanjk/FortranPatterns): Implementation of popular design patterns in Fortran, by Farhan J. Khan and zmiimz. This is intended to facilitate the community using Fortran for computationally expensive tasks. The main philosophy here is to make these patterns available for improving the reusability and efficiency of the code.

[Fortran pathlib](https://github.com/scivision/fortran-pathlib): Filesystem path manipulation utilities for standard Fortran, from scivision. Inspired by Python pathlib and C++17 filesystem.

[fortran-requests](https://github.com/14NGiestas/fortran-requests): analog to the Python [requests](https://pypi.org/project/requests/) module, by Ian Giestas Pauli -- a work in progress

[fortran-sigwatch](https://github.com/scivision/fortran-sigwatch): library of routines to provide simple signal watching for Fortran programs, originally by Norman Gray, modified by Michael Hirsch. This allows a minimal level of control of a running program from outside it, for example to tell it to checkpoint itself on receipt of a signal.

[fortran-sleep](https://github.com/scivision/fortran-sleep): OS/compiler-independent "sleep" Fortran subroutine that calls c_sleep, from scivision

[fortran-time-measurement](https://github.com/degawa/fortran-time-measurement): provides timing routines using `system_clock`, `cpu_time`, `date_and_time`, and `omp_get_wtime` for the Intel, PGI, GNU Fortran compilers, and `QueryPerformanceCounter` on Windows, by Tomohiro Degawa

[Fortran User Defined Exceptions Handler (ForEx)](https://github.com/victorsndvg/ForEx): Fortran 2003 project taking advantage of the C preprocessor capabilities in order to emulate exception handling, by victorsndvg

[FortranUtilities](https://github.com/ecasglez/FortranUtilities): functions for strings, numbers, precision, statistics and files, by Emilio Castro

[fortran_utilities](https://github.com/lewisfish/fortran_utilities): procedures to add colour to output via ANSI colour codes, create a progress bar, turn variables into strings, and print the time, by Lewis McMillan

[fortran-utils](https://github.com/certik/fortran-utils): Various utilities for Fortran programs, including types, constants, sorting, saving/loading 2D arrays, meshes, cubic splines, saving/loading PPM images, Lapack interface, HDF5 interface, special functions, and optimization, by Ondrej Certik et al.

[fortran-zlib](https://github.com/interkosmos/fortran-zlib): collection of Fortran 2018 ISO_C_BINDING interfaces to selected zlib functions, by interkosmos. Zlib is a lossless data-compression library.

[fortress](https://github.com/FortranGoingOnForty/fortress): command-line file explorer with fzf integration and git binds for fast staging and committing, by Matthew Forrester Wolffe

[ForTime](https://github.com/gha3mi/fortime): provides a timer object for measuring elapsed time, by Seyed Ali Ghasemi. It includes procedures for starting and stopping the timer, as well as calculating and printing the elapsed time in seconds.

[fortsh](https://github.com/FortranGoingOnForty/fortsh): posix shell balanced for parity and friendliness, by Matthew Forrester Wolffe

[ForUtils](https://github.com/cmbant/forutils): Fortran 2008 utility functions and reusable classes, by cmbant

[fparser](https://github.com/TREX-CoE/fparser): modern Fortran-based input file parser, from TREX-CoE. It uses a modified libfdf library.

[frsh](https://github.com/polybones/frsh): shell in Fortran by polybones, with the [GNU Readline Library](https://tiswww.cwru.edu/php/chet/readline/rltop.html) library as a dependency

[fson](https://github.com/josephalevin/fson): Fortran 95 JSON Parser, by josephalevin

[fstdlib](https://github.com/vterzi/fstdlib): a standard library, with array utilities, command line processing, a list type, string operations, and 
unit testing, by Vladimir Terzi

[ftime](https://github.com/wcdawn/ftime): basic timing routines in Fortran 2003, by William C. Dawn

[fTimer](https://github.com/jaharris87/fTimer): lightweight, correctness-first wall-clock timing library, by Austin Harris

[functional-fortran](https://github.com/wavebitscientific/functional-fortran): library for functional programming in modern Fortran

[funx](https://github.com/tranqv/funx): Unix commands from Fortran via calls to C, by tranqv

[fuss](https://github.com/FortranGoingOnForty/fuss): interactive tree utility for quick staging dirty git files, by Matthew Forrester Wolffe. Also [fit](https://github.com/FortranGoingOnForty/fit), a terminal-based merge conflict resolver with a three-pane TUI interface.

[Futilities: unsorted Fortran utility modules](https://github.com/eatdust/futilities): codes for multidimensional spline interpolation and integration, successive over-relaxation solution of partial differential equations, a First In First Out memory buffer, a basic Message Passing Interface (MPI) queue scheduler, shuffle array indices, flatten a multidimensional array into 1D and revert the operation, and other topics, by Chris Ringeval

[Futility](https://github.com/CASL/Futility): utilities for definition of kinds for intrinsic numeric data types, a unit test harness, definitions for some basic extensions to the Fortran language, geometry definitions and intersection routines, file wrapper functions, parallel wrapper functions, math utilities, a lightweight profiling interface, and other miscellaneous routines, from CASL

[futility](https://github.com/cmacmackin/futility): collection of modern Fortran utilities, including some numerical subroutines and a module for simplified input and output of arrays, by Chris MacMackin

[fuuid4](https://github.com/PlasmaFAIR/fuuid4): generates random (version 4) Universally Unique Identifiers (UUIDs). Fuuid4 can either wrap the libuuid generator, or use the bundled Mersenne Twister psuedo-random number generator (PRNG) to generate UUIDs itself.

[fwalk](https://github.com/freevryheid/fwalk): Fortran bindings by Andre Smit for [libcwalk](https://github.com/likle/cwalk), a lightweight C path manipulation library for Unix and Windows

[fx](https://github.com/lazy-fortran/fx): general-purpose infrastructure library with modules for string and path manipulation, hashing, caching, directed acyclic graphs, JSON parsing and generation, command-line parsing, process execution, file monitoring, logging, unit testing, the Language Server Protocol (LSP), and Model Context Protocol (MCP), by Christopher Albert

[general-purpose-fortran](https://github.com/urbanjost/general-purpose-fortran): non-numeric tasks such as command-line parsing, string functions, date-and-time manipulation and display, interfacing to the C POSIX system routines, by urbanjost

[HEDTOOLS](https://github.com/sbudaev/HEDTOOLS): set of modelling utilities and tools (implemented as portable modules, not object-oriented) that have general applicability and are used for data conversion, input/output, random number generation and execution logging, by Sergey Budaev

[hwloc-fortran](https://github.com/scivision/hwloc-fortran): simple Fortran binding for HWLOC to get CPU count, with fallback to alternative methods, from scivision. Provides Fortran module hwloc_ifc with integer(int32) function get_cpu_count().

[JAMS](https://github.com/mcuntz/jams_fortran): collection of general Fortran modules offering miscellaneous functions in the categories Computational, Date and Time, Input / Output, Math / Numerics, Screening, Sensitivity Analysis and Optimising / Fitting, and Miscellaneous. Written by Matthias Cuntz, Juliane Mai and Stephan Thober

[jflib](https://github.com/jabbalaci/jflib): utility library with assertions, constants, type conversions, string methods, a variable-length string type, and simpler command-line arguments, by Laszlo Szathmary

[jlib](https://github.com/jhthorpe/jlib): modules for buffers, file I/O, and memory management, by jhthorpe

[json-fortran](https://github.com/jacobwilliams/json-fortran): user-friendly, thread-safe, and object-oriented API for reading and writing JSON files, written in modern Fortran, by Jacob Williams

[Jumble](https://github.com/lguez/Jumble): library of various utilities in Fortran 2003, by Lionel Guez

[kdtree2](https://github.com/jmhodges/kdtree2): kd-tree implementation in C++ (and Fortran) by Matthew B. Kennel

[library containing Some Useful Fortran Routines (libSUFR)](https://github.com/MarcvdSluys/libSUFR): code for command-line options and arguments, manipulation of dates and times,  fitting functions to data, interpolation, random number generation, sorting, solving equations, statistics, and other topics, by  Marc van der Sluys

[M_args](https://github.com/urbanjost/M_args): module that provides for command line parsing using namelist syntax, by urbanjost

[M_CLI2](https://github.com/urbanjost/M_CLI2): cracks the command line when given a prototype string that looks very much like an invocation of the program, by urbanjost. A call to get_args(3f) or one of its variants is then made for each parameter name to set the variables appropriately in the program.

[M_history](https://github.com/urbanjost/M_history): input line history editor, by urbanjost

[M_kracken95](https://github.com/urbanjost/M_kracken95): Fortran 95 version of the kracken(3f) procedure (and related routines) for command line parsing, by urbanjost

[M_msg](https://github.com/urbanjost/M_msg): convert all common variables to a string in Fortran using unlimited polymorphic variables, by urbanjost. 

[M_path](https://github.com/urbanjost/M_path): creates an OOP (Object Oriented Programming) interface to other modules in the [General Purpose Fortran](https://github.com/urbanjost/general-purpose-fortran) package, by urbanjost. 
It allows the typical components of a pathname on a POSIX system (Such as GNU/Linux, Unix and Cygwin) to be accessed easily, to render the full pathname of the path and to get basic file properties (permissions, size, ownership, ...). 

[M_readline](https://github.com/urbanjost/M_readline): interface to the commonly available C procedure readline(3c). to provide a familiar command history interface for interactive programs, by urbanjost

[M_sets](https://github.com/urbanjost/M_sets): basic set functions reminiscent of those in Matlab: `union`, `unique`, `intersect`, `setdiff`, `ismember`, `setxor`, by urbanjost

[M_stopwatch](https://github.com/urbanjost/M_stopwatch): package for measuring cpu and wall clock execution time by urbanjost, based on [StopWatch](https://math.nist.gov/StopWatch/). It supports the wall clock, CPU clock, and a breakdown of the CPU clock into user and system times.

[NdTreeFortran](https://github.com/noshou/NdTreeFortran): thread-safe N-dimensional tree library, by Nathan Ouedraogo. It provides two concrete tree types, a balanced kd-tree and a balanced ball-tree, both with radius nearest-neighbour search, id-based lookup, physical node removal, and DBSCAN clustering.

[oolong](https://github.com/EdHone/oolong): object-oriented logging system by Ed Hone that aims to provide a simple, flexible logging interface that will enable a wide range of logging functionality for a wide range of model paradigms

[orbs](https://github.com/degawa/orbs): wrapper that allows arithmetic operations for [stdlib_bitsets](https://stdlib.fortran-lang.org/page/specs/stdlib_bitsets.html), by Tomohiro Degawa. It expands the range of information conveyed by bitsets by providing several operators, including logical, shift, and arithmetic operators on the bitset.

[paramcard](https://github.com/tueda/paramcard): command-line parameter input made simple, by Takahiro Ueda

[PENF](https://github.com/szaghi/PENF): Fortran (standard 2003) module useful to achieve portable codes. The module makes available portable kind-parameters and some useful procedures to deal with them

[petaca](https://github.com/nncarlson/petaca): collection of modern Fortran modules that provide broadly useful capabilities -- things that the author has found himself using repeatedly across many projects. A unifying feature of the modules is their object-oriented interfaces and implementation

[pFlogger](https://github.com/Goddard-Fortran-Ecosystem/pFlogger): parallel Fortran logger based on the design of the Python logger, from Goddard-Fortran-Ecosystem

[fortran_arithmetic](https://github.com/PhiPsi-Software/fortran_arithmetic): read keywords from an input file, identifies parameter definitions, and performs arithmetic operations to generate a new input file, by Fang Shi. The program was extracted from the finite element code [PhiPsi](https://github.com/PhiPsi-Software/PhiPsi_XFEM_Fortran_Codes_Early_Version).

[progressbar](https://github.com/giambagiamba/progressbar): simple C library for drawing a progress bar on a memory mapped log file, designed to introduce as little overhead as possible, by G-Lorenz and giambagiamba. It is compatible with C++ and Fortran.

[QDUtilLib](https://github.com/lauvergn/QDUtilLib): modules for numerical parameters, strings, reading and write matrices, and linear algebra, by lauvergn

[Quantities for Fortran (quaff)](https://github.com/everythingfunctional/quaff): makes math with units more convenient, by Brad Richardson et al. This library provides all the functionality necessary to almost treat quantities with units associated with them as though they were just intrinsic real values

[reference-counter](https://github.com/sourceryinstitute/reference-counter): object-oriented, extensible reference-counting utility for Fortran, by Damian Rouson et al.

[Scientific Fortran Tools (SciFT)](https://github.com/nfaguirrec/scift): provides a wide range of mathematical routines such as random number generators, special functions, and high-level classes to manipulate strings, files parsing, matrices, grid-based numerical functions, data structures (lists, vectors, maps, graphs), and molecules, by Nestor F. Aguirre. It uses the Intel Math Kernel Library and has been tested with the Intel Fortran compiler.

[SM3-Fortran](https://github.com/zoziha/SM3-Fortran): library with a Fortran interface SM3 by zoziha of GmSSL and its usage examples. The SM3 password hashing algorithm is a hash algorithm similar to SHA-256, which belongs to the Chinese national standard.

[sniffert](https://github.com/FortranGoingOnForty/sniffert): spacesniffer inspired Unix disk analyzer, by Matthew Forrester Wolffe

[sourcery](https://github.com/sourceryinstitute/sourcery): utilities such as array functions, assertions, emulated intrinsic functions: findloc, emulated collective subroutines: co_sum, co_broadcast, user-defined collective subroutines: co_all, string functions, and classes for parallel data partitioning and gathering and the (Co-)Object pattern abstract parent, by Damian Rouson and Brad Richardson

[stdlib](https://github.com/fortran-lang/stdlib): utilities, algorithms, and mathematics codes for a Fortran Standard Library, from fortran-lang. Has codes for sorting, statistics, strings, hashing, probability distributions, random number generation, numerical integration, and other numerical methods.

[subprocess.f](https://github.com/davidpfister/subprocess.f): library for forking a child process, by David Pfister

[task-dispatch](https://github.com/gronki/task-dispatch): interpreter for numerical calculations, by Dominik Gronkiewicz

[tictoc_fortran](https://github.com/wcota/tictoc_fortran): TicToc (timer) class that calls `cpu_time`, by Wesley Cota

[timer](https://github.com/zoziha/timer): module to get the number of seconds between two timestamps, by zoziha

[TimerClass](https://github.com/DannyVanpoucke/TimerClass): object-oriented Fortran 2003 timer class, by Danny Vanpoucke

[TOOLIB](https://github.com/TRIBO-Pprime/TOOLIB): modules for multidimensional B-Spline interpolation of data on a regular grid, Cholesky decomposition and resolution, calling FFTW3, file operations, calling gnuplot, interpolation and weighting functions, minimization, the Mersenne Twister RNG, PIKAIA a general purpose unconstrained optimization method based on a genetic algorithm, sorting, calling different sparse matrix solvers, handling the Digital Surf binary format (.sur), and fitting a least square polynomial to a surface, by Arthur Francisco

[UniShellect](https://github.com/Lateralus138/UniShellect): parses a JSON config file and loads a highly customizable menu of shells, interpreters, files, commands and possible arguments into any command line interface, by Lateralus138. This is inspired by the "hyper-shellect" plug-in for the "Hyper" terminal.

[Watch](https://github.com/Beliavsky/Watch): compute and display the CPU and wall time elapsed at break points in a program, by Beliavsky

[xslib - Extra-Small Library](https://github.com/JureCerar/xslib):  library consisting of useful utilities and functions as stand-in for Fortran "standard" library, by JureCerar. Has modules for string handling, error handling, memory allocation, regression, timing, sorting, statistics, and other topics

[ZstdFortranLib](https://github.com/zbeekman/ZstdFortranLib): implements missing functionality such as error handling, strings manipulation, system/environment interface & testing utilities, by zbeekman

## Graphics, Plotting, and User Interfaces
[7-Fortran-plots](https://github.com/Shahid718/7-Fortran-plots): demonstrates the usage of 7 [DISLIN](https://www.dislin.de/) routines for data plotting, creating line graphs, color and contour plots, and surface, bar, and pie charts, by Shahid718

[accis](https://github.com/ihutch/accis): plotting and graphics library by Ian Hutchinson. Related project: [PLOTTRACES](https://github.com/ihutch/PLOTTRACES)

[ANSIColorCodes](https://github.com/bmuralid/ANSIColorCodes): comprehensive library for colored terminal output using ANSI escape codes, by bmuralid. This library provides easy-to-use functions for adding colors, styles, and formatting to applications.

[button](https://github.com/nicocardiel/button): library to use graphical buttons with PGPLOT, by Nicolás Cardiel

[cairo-fortran](https://github.com/vmagnin/cairo-fortran): libcairo bindings for Fortran from the gtk-fortran project available as a separate fpm package, by Carlos Une

[CHART_COUPE](https://github.com/meom-group/CHART_COUPE): Fortran plotting package base on NCL libraries, tuned for geophysical numerical model output, from meom-group

[Contour_531](https://github.com/lguez/Contour_531): modern wrapper by Lionel Guez around subroutines of Jack Dongarra for determining sequences of points in the plane which may be used to draw contours through equal values of a surface, in module 531 of TOMS

[Dislin_x_y_plot](https://github.com/andizuend/Dislin_x_y_plot): generates plots from within a Fortran program nearly as easily as with the provided [Dislin](https://www.dislin.de/) "quickplots", by Andi Zuend. However, unlike the quickplots, this module offers a lot more options for controlling the plot page, axis system and various curve properties. It also makes adding multiple x--y data sets (curves) to a single plot easy.

[eggx-procall-2003](https://github.com/interkosmos/eggx-procall-2003): interfaces to the free X11 graphics library EGGX/ProCALL. The EGGX/ProCALL library provides fast and simple drawing routines on Linux, Unix, and Cygwin, directly callable from C or FORTRAN 77.

[f03gl](https://github.com/dcesari/f03gl): project is derived from the pioneering work of Anthony Stone and Aleksandar Donev for creating a complete Fortran interface to the OpenGL library along with GLU and GLUT libraries using the F2003 ISO_C_BINDING intrinsic module, by dcesari

[fdata2pyplot](https://github.com/GasinAn/fdata2pyplot): simple module for passing Fortran output to a Python script to later use Matplotlib to make a figure, by Jiachen An

[fdot](https://github.com/jacobwilliams/fdot): port of Graphviz's dot algorithm, with SVG output, by Jacob Williams. It draws directed graphs of named rounded boxes, from left to right or right to left, with cycles, self-loops, edge labels and concentrated edges.

[ForCAD](https://github.com/gha3mi/forcad): library for geometric modeling, supporting B-Spline, NURBS, Bezier, and Rational Bezier curves, surfaces, and volumes, by Seyed Ali Ghasemi

[ForColormap](https://github.com/vmagnin/forcolormap): small colormap library independent of any graphical toolkit, by Vincent Magnin et al. It just converts a real value to RGB values, that can be used with any toolkit offering bitmap drawing.

[FORtran Easy Svg Interactive Gnuplot-like Html Tool (foresight)](https://github.com/szaghi/foresight): interactive HTML, SVG and text plots from a Fortran library or a gnuplot-style command line, by Stefano Zaghi

[forIGES](https://github.com/rweed/forIGES): utilities for reading and writing a subset of the [IGES](https://en.wikipedia.org/wiki/IGES) CAD file entities described in the IGES 5.3 specification, by rweed. The focus of forIGES is on geometric entities such as NURBS curves and surfaces.

[ForImage](https://github.com/gha3mi/forimage): library for working with image files ([PNM format](https://en.wikipedia.org/wiki/Netpbm)) and managing colors effectively, by Seyed Ali Ghasemi

[FortGL](https://github.com/lewisfish/FortGL): 3D software rendering in pure Fortran, by lewisfish

[fortplot](https://github.com/lazy-fortran/fortplot): native plotting inspired by Python's matplotlib.pyplot and [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran), by Christopher Albert

[fortplotlib](https://github.com/krystophny/fortplotlib): native plotting inspired by [matplotlib.pyplot](https://matplotlib.org/3.5.3/api/_as_gen/matplotlib.pyplot.html) and [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran), by Christopher Albert. It also has a Python interface installable via pip that can be used as a drop-in replacement for matplotlib.pyplot for a limited set of features.

[fortran2018-asymptote](https://github.com/kevinmatthes/fortran2018-asymptote): generate drawings using the [Asymptote Vector Graphics Language](https://asymptote.sourceforge.io/), by Kevin Matthes

[fortran-CLI](https://github.com/tkdhss111/fortran-CLI): simple command line Interface for Fortran, by Hisashi Takeda

[fortran-dialog](https://github.com/interkosmos/fortran-dialog): wrapper module by interkosmos around [dialog](https://invisible-island.net/dialog/) to create text user interfaces in Fortran 2008, similar to [pythondialog](https://pythondialog.sourceforge.io/) for Python

[fortran-gdlib](https://github.com/johandweber/fortran-gdlib): Fortran binding for the [GD graphics library](https://libgd.github.io/), by Johann Andreas Weber

[fortran-graphics](https://github.com/jeyemhex/fortran-graphics): graphics library written in OpenGL, by Edward Higgins

[Fortran Immediate-mode GUI for User interfaces, Rendering and Exploration (figure)](https://github.com/szaghi/figure): interactive windows, widgets and plots for Fortran programs: Dear ImGui and ImPlot on SDL3 and OpenGL 3, on Linux, macOS and Windows, with gfortran, nvfortran and Intel ifx, by Stefano Zaghi. Immediate mode: no widget objects, handles or callbacks; the interface is declared every frame, and its state is the program's own variables.

[Fortran Intuitive Graphics (fig)](https://github.com/AnonMiraj/fig): provide intuitive graphics capabilities, by AnonMiraj. It offers basic 2D primitives such as lines, circles, ellipsis, and rectangles for creating graphical representations.

[fortran-sdl2](https://github.com/interkosmos/fortran-sdl2): collection of ISO C binding interfaces to Simple DirectMedia Layer 2.0 (SDL 2.0), for 2D and 3D game programming in Fortran, by interkosmos

[fortran-grace](https://github.com/interkosmos/fortran-grace): collection of Fortran 2018 interfaces to the scientific plotting tool [Grace](https://plasma-gate.weizmann.ac.il/Grace/)/XmGrace, by interkosmos. This library covers the FORTRAN 77 and the C API of Grace. This library covers the FORTRAN 77 and the C API of Grace.

[fortran-motif](https://github.com/interkosmos/fortran-motif): collection of ISO C binding interfaces to X/Motif, to create graphical user interfaces for Unix in Fortran 2008, by interkosmos. The library includes selected bindings to Xlib, Xt, Xm, and the XmHTML widget to render HTML 3.2 inside a Motif widget (optional).

[fortran-simplify](https://github.com/jaiken17/fortran-simplify): module to reduce the over-sampled resolution of a [polyline](https://en.wikipedia.org/wiki/Polygonal_chain), implementing the nth_point, radial_distance, perpendicular distance, and Reumann-Witkam algorithms, by Joshua Aiken. This process can be useful when working with data that is noisy but usable with a significantly reduced resolution.

[fortran_stb_image](https://github.com/lewisfish/fortran_stb_image): bindings by Lewis McMillan for [stb_image](https://github.com/nothings/stb) and stb_image_write, for reading, loading, and processing images

[Fortran Terminal (fortty)](https://github.com/awvwgk/fortty): create colorful terminal applications in Fortran, by Sebastian Ehlert

[fortran-xlib](https://github.com/interkosmos/fortran-xlib): collection of ISO C binding interfaces to Xlib for Fortran 2003, by interkosmos. Currently, only a subset of Xlib is implemented. In order to work with XPM files, interfaces to libxpm are included.

[fortui](https://github.com/lazy-fortran/fortui): library for creating terminal user interfaces, by Christopher Albert. It is a semantic UI framework with declarative/immediate composition over a retained incremental runtime whose design aims to realize the same application intent through native controls, custom graphics, web DOM, terminals, and headless automation while preserving platform-specific capabilities.

[ForVtk](https://github.com/konokadam/ForVtk): object-oriented bindings for VTK — scientific visualization, mesh processing, and XML data I/O, by konokman

[fplot](https://github.com/jchristopherson/fplot): provides a convenient interface for plotting with Gnuplot, by jchristopherson

[fplot.cli](https://github.com/davidpfister/fplot.cli): saves fplotlib figures as JSON, and draws them from the command line, by David Pfister

[fplotlib](https://github.com/fortran-lang/fplotlib): plotting library with a pylab-style API, writing SVG, PNG, PDF and EPS, by Ondřej Čertík and José Alves

[fplt](https://github.com/sebastian-mutz/fplt): scientific plotting library for producing high-quality ("publication-ready") figures quickly by leveraging the GMT(Generic Mapping Tools) C-API and Fortran's derived types, by Sebastian G. Mutz. FPLT includes procedures for producing geographical maps, xy-plots, heat maps, animated figures, and more.

[fterm](https://github.com/jacobwilliams/fterm): terminal emulator library for Fortran programs, by Jacob Williams. It has
a pseudo-terminal to run a shell or another interactive program, an xterm-compatible emulator that turns the program's output into a screen of character cells, and a Qt widget that shows the screen and sends the user's keys back, built on [qt-fortran](https://github.com/jacobwilliams/qt-fortran).

[ftk](https://github.com/arjenmarkus/ftk): provides a straightforward means to build graphical user-interfaces in Fortran based on Tcl/Tk, by Arjen Markus. In its current state it is proof of concept, not a full-fledged library.

[FVisualizer](https://github.com/Lor1290/FVisualizer): tool made with GTK to visualize math equations, by PoliCoding

[gedatsu](https://github.com/nqomorita/gedatsu): graphs with embedded data subdivision utilities, by takumi308 and Naoki Morita

[glf90w](https://github.com/gadjalin/glf90w): provides complete bindings for [GLFW](https://www.glfw.org/) version 3.4+, a multi-platform C library for OpenGL, OpenGL ES and Vulkan development on the desktop, by Gaétan J.A.M. Jalin. It is made so that users already accustomed to the C library can straightforwardly start writing equivalent Fortran code using the binding, with a few exceptions meant to better fit the Fortran programming style.

[graffer](https://github.com/jtappin/graffer): interactive tool for generating plots of data and/or functions, by James Tappin. The original graffer was an IDL program. This version provides most of the same functionality in a Fortran program using gtk-fortran and plplot for the GUI and plotting respectively. To display functions gdl (gnudatalanguage) or IDL is required.

[gtk-fortran](https://github.com/vmagnin/gtk-fortran): cross-platform library to build Graphical User Interfaces (GUI), by Vincent Magnin et al. Gtk-fortran is a partial GTK / Fortran binding 100% written in Fortran, thanks to the ISO_C_BINDING module for interoperability between C and Fortran. [gtk-fortran-extra](https://github.com/vmagnin/gtk-fortran-extra) has extra examples under an MIT license

[Iterated Function Systems in Fortran (ifsif)](https://github.com/RvanB/ifsif): create and design iterated function systems, featuring additive or subtractive color mixing,
multithreaded rendering, post-processing with OpenCV, several built-in useful functions for generating fractals, and image stacking for noise reduction, by Raiden van Bronkhorst

[KVS.fortran](https://github.com/vizlab-kobe/KVS.fortran): interface by Naohisa Sakamoto and Go Tamura to the [Kyoto Visualization System](https://github.com/naohisas/KVS) (KVS) for scientific simulation data sets

[kwxFortran](https://github.com/KeyWorksRW/kwxFortran): language bindings for wxWidgets via kwxFFI, enabling cross-platform GUI applications that render with native controls on Windows, macOS, and Linux, by Randalphwa. In addition to interface declarations mapping directly to the kwxFFI C function exports, it provides wrappers with automatic string conversion, type safety, and sensible defaults.

[libgnuplot-fortran](https://github.com/JoseAntonioLattice/libgnuplot-fortran): routines for plotting inside Fortran using Gnuplot, by JoseAntonioLattice

[M_attr](https://github.com/urbanjost/M_attr): set terminal text attributes using ANSI escape sequences

[M_boxes](https://github.com/urbanjost/M_boxes): zero-dependency, object-oriented Text User Interface (TUI) widget framework with cross-platform POSIX and Windows 10/11 Virtual Terminal support, by urbanjost. It has polymorphic widgets, declarative ASCII/UTF-8 Form blueprints, full UTF-8 support, viewport and input scrolling, flicker-free diff rendering and ANSI capture, and mouse and resize Support.

[M_calcomp](https://github.com/urbanjost/M_calcomp): old graphics library used in conjunction with M_draw for work with old codes, by urbanjost. The CALCOMP library is a simple set of FORTRAN callable graphic routines that allows users to quickly construct plots.

[M_color](https://github.com/urbanjost/M_color): convert between RGB color values and other common color models, by urbanjost

[M_draw - low level vector graphics library](https://github.com/urbanjost/M_draw): base graphics library intended for use with Fortran although largely written in C. It is based on the public domain VOGLE graphics library. It allows for creating vector-based graphics with a variety of output devices.

[M_fixedform](https://github.com/urbanjost/M_fixedform): simplifies creating a TUI (Terminal User Interface) with Ncurses from Fortran, by urbanjost. It facilitates creating simple forms in terminal windows.

[M_ncurses](https://github.com/urbanjost/M_ncurses): module that allows use of the C Ncurses library for controlling and formatting terminal displays, by urbanjost

[M_pixel](https://github.com/urbanjost/M_pixel): creates pixel images with a vector-oriented graphics library that emulates a subset of the [M_draw](https://github.com/urbanjost/M_draw) vector graphics library, by urbanjost. It is supplemented with additional modules that read and write GIF files, including animated GIFs.

[M_slices](https://github.com/urbanjost/M_slices): basic slice plot module based on M_draw(3f), by urbanjost. A 3-d surface is plotted by plotting slices through the volume which are parallel to the x-y plane.

[OpenGL Mathematics For Fortran (GLMFF)](https://github.com/gadjalin/glmff): adaptation of the [glm](https://github.com/g-truc/glm) C++ mathematics library for graphics software based on the OpenGL Shading Language (GLSL) specifications, by Gaétan J.A.M. Jalin

[ogpf](https://github.com/kookma/ogpf): Object-Based Interface to GnuPlot from Fortran, by kookma

[pgex001](https://github.com/FraLaz1971/pgex001): pgplot examples, by Francesco Lazzarotto

[PGPLOT](https://github.com/astroumd/pgplot): library for making simple scientific graphs. This version has patches by Peter Teuben et al.

[PG2PLplot](https://github.com/AstroFloyd/PG2PLplot): facilitate the transition from Fortran code linked against [PGPlot](https://sites.astro.caltech.edu/~tjp/pgplot/) to linking it against [PLplot](http://plplot.sourceforge.net/), which is open source and maintained. Currently, many PGPlot routines are included, but the code is by no means exhaustive.

[PlPlotLib](https://github.com/zoziha/PlPlotLib): wrapper for PlPlot inspired by the interface of matplotlib, by zoziha. It is intended to fill the need for rapid feedback while developing numerical simulations, and does not replace more sophisticated packages such as matplotlib or even direct use of PlPlot.

[plplot-windows-bin](https://github.com/arjenmarkus/plplot-windows-bin): provides a binary distribution for PLplot on Windows, even if only ad hoc and limited to Fortran, by Arjen Markus. There are examples of calling PLplot from Fortran.

[pltFor](https://github.com/DamienMinenna/pltFor): Fortran-Python interface library to plot figures directly in Fortran, by Damien Minenna

[PyFerret](https://github.com/NOAA-PMEL/PyFerret): Ferret is an interactive computer visualization and analysis environment designed to meet the needs of oceanographers and meteorologists analyzing large and complex gridded data sets, from NOAA/PMEL. It runs on recent Unix and Mac systems, using X windows for display. PyFerret, introduced in 2012, is a Python module wrapping Ferret.

[pnmio](https://github.com/JeffIrwin/pnmio): I/O routines for portable anymap image files (.pbm, .pgm, .ppm), by Jeff Irwin. Currently only output routines are provided. 

[pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran): generate plots from Fortran using Python's [matplotlib.pyplot](https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.html), by jacobwilliams

[qt-fortran](https://github.com/jacobwilliams/qt-fortran): interface to Qt 6 that can build desktop GUI applications (windows, widgets, menus, dialogs and custom painting), by Jacob Williams

[RayTran](https://github.com/lewisfish/RayTran): ray tracer in pure Fortran, by lewisfish

[tikz-fortran](https://github.com/huijunchen9260/tikz-fortran): module that generates figures using [PGF/Tikz](https://en.wikipedia.org/wiki/PGF/TikZ), a pair of languages for producing vector graphics, by Hui-Jun Chen

[topdrawer](https://github.com/celane/topdrawer): program for scientific data plotting -- a keyword-driven interface to the SLAC Unified Graphics system, designed  specifically to generate  physics  graphs  with  minimal specifications

[vtkmofo](https://github.com/porteri/vtkmofo): VTK format using modern Fortran, by porteri

[xframes-fortran](https://github.com/xframes-project/xframes-fortran): interface to XFrames, a library for building GPU-accelerated, native-like desktop applications using a variety of programming languages

## Interoperability
[Advanced Options and Tables in Universal Scripting (AOTUS)](https://github.com/haraldkl/aotus): wrapper around the C-API of the Lua scripting language, allowing a convenient usage of Lua scripts as configuration files in Fortran applications.

[api_wrapper.c](https://github.com/ricardojacomini/api_wrapper.c): shows how to use a Fortran client with a C wrapper to interact with the Python Flask API, by Ricardo S. Jacomini

[arrayfire-fortran](https://github.com/arrayfire/arrayfire-fortran): Fortran wrapper for ArrayFire, a general purpose GPU library.

[arrow-fortran](https://github.com/ludnic/arrow-fortran): automatic bindings by Ludovico Nicotina and Vincent Magnin to the C API for the arrow project. [Arrow](https://arrow.apache.org/) is a language-independent columnar memory format for flat and hierarchical data, organized for efficient analytic operations on modern hardware like CPUs and GPUs. 

[call_py_fort](https://github.com/nbren12/call_py_fort): call Python from Fortran, by Noah D. Brenowitz. Operates by pushing Fortran arrays into a global python dictionary, calling Python functions with this dictionary as input, and then reading NumPy arrays from this dictionary back into Fortran.

[call-rust-from-fortran](https://github.com/LucaCiucci/call-rust-from-fortran): shows how to call Rust from Fortran, by Luca Ciucci

[cuda_demo](https://github.com/Panadestein/cuda_demo): minimal working example (MWE) demonstrating how to use CUDA with Fortran using the ISO_C_BINDING module, using gfortran and g++, by Ramón L. Panadés-Barrueta 

[Cython_ISO_Fortran_binding](https://github.com/sakamoti/Cython_ISO_Fortran_binding): code for using ISO_Fortran_binding.h from Cython, by Yuichiro Sakamoto. By using ISO_Fortran_binding.pxd, it is possible to call Fortran from Cython in the same way as one calls Fortran from C.

[dopey](https://github.com/lanl/dopey): library for passing Fortran dope vectors to C++, from Los Alamos National Laboratory

[dynload-julia](https://github.com/yundantianchang/dynload-julia): dynamically load Julia from Fortran, by brocolis

[examples](https://github.com/PatNichols/examples): examples of Fortran and C++ interaction, by Pat Nichols

[excelapack](https://github.com/tkdhss111/excelapack): program that retrieves values ​​entered into an Excel spreadsheet using VBA, executes a program written in BLAS or LAPACK, and reflects the results of that execution in an Excel spreadsheet, by Hisashi Takeda

[F2Py Sockets](https://github.com/b-fg/f2py-sockets): example of how to use sockets to transfer data from Fortran to Python and viceversa, by Bernat Font

[f2py-with-derived-types](https://github.com/Nicholaswogan/f2py-with-derived-types): demonstrates how to use f2py with Fortran derived types with type-bound procedures, by Nick Wogan

[farray](https://github.com/ivan-pi/farray): experimental Python array class implemented on top of Fortran arrays, by Ivan Pribec. The goal is to cover a decent subset of the [Python array API standard](https://data-apis.org/array-api/latest/index.html).

[FarrayInterop](https://github.com/AshLink95/FarrayInterop): header-only library that allows the use of Fortran arrays in C++, by AshLink

[fckit](https://github.com/ecmwf/fckit): Fortran toolkit for interoperating Fortran with C/C++, from ecmwf

[Fcpp](https://github.com/ivan-pi/Fcpp): seamless interoperability between C++ containers and Fortran arrays, by Ivan Pribec. Two classes are provided, cdesc and cdesc_ptr, that act as adaptors between C++ and Fortran, helping to re-establish type and attribute safety when moving between languages.

[fcppstring](https://github.com/willdickson/fcppstring): Fortran wrapper for C++ strings, by Will Dickson

[flibcpp](https://github.com/swig-fortran/flibcpp): uses SWIG-Fortran to expose useful functionality from the C++ standard library to Fortran 2003 application developers. It generates self-contained Fortran modules with native proxy classes and functions which wrap the C++ standard library.

[flibhpc](https://github.com/swig-fortran/flibhpc): uses SWIG-Fortran to generate Fortran-2003 wrappers to common high performance computing (HPC) libraries. It can be used as a support library for other libraries that want to generate MPI-friendly Fortran wrappers to their code, or used by application developers who want to adapt Fortran CUDA/OpenACC code to their C++ kernels.

[Fortran-C-interoperability](https://github.com/HugoMVale/Fortran-C-interoperability): examples of Fortran interoperation with C, by HugoMVale

[fortran-cython-examples](https://github.com/Nicholaswogan/fortran-cython-examples): examples for how to wrap Fortran with Cython, by Nick Wogan

[FortranDriver](https://github.com/ja72/FortranDriver): skeleton code for calling a Fortran DLL compiled with ifx from a C# driver program, by John Alexiou. There are procedures for linear algebra, random number generation, spline interpolation, and quaternions.

[fortran-in-go](https://github.com/ryanrocket/fortran-in-go): shows how to compile Fortran code into a shared object with relative memory positioning (-fPIC) and allow Go to dynamically link it at compilation time, by Ryan Wans

[fortran-in-python](https://github.com/HugoMVale/fortran-in-python): examples of how to build and call Fortran modules in Python using ctypes and f2py, by HugoMVale

[FortranInterop](https://github.com/Vereyon/FortranInterop): documentation and example code on how to make Fortran interoperate with the .NET framework, covering callbacks, strings and mixed mode assemblies, by Christ Akkermans, with links to three blog posts.

[Fortran-Lua-hook library (flook)](https://github.com/ElectronicStructureLibrary/flook): allows abstraction of input files to be pure Lua files to enable configuration of internal variables through an embedded Lua interpreter. Any valid Lua script can be executed from within any fortran application at points where the application creates Lua channels. Its main usage is the ability to change run-time variables at run-time in order to optimize, or even change, the execution path of the parent program.

[fortran-modbus](https://github.com/interkosmos/fortran-modbus): interface bindings to [libmodbus](https://libmodbus.org/), for Modbus RTU/TCP access, by interkosmos

[forpy](https://github.com/ylikx/forpy): use Python in Fortran and vice versa

[FortCL](https://github.com/stfc/FortCL): Fortran wrapper library providing OpenCL functionality, from stfc

[fortran-c-cpp-interface](https://github.com/scivision/fortran-c-cpp-interface): interoperability examples between C, C++ and Fortran, from scivision. Uses the standard C binding to define variable and bind functions/subroutines.

[fortran-curl](https://github.com/interkosmos/fortran-curl): collection of ISO C binding interfaces to libcurl for Fortran 2008, by interkosmos. Compilation has been tested with GNU Fortran 10 and cURL 7.74.0.

[Fortran Language Compatibility Layer (FLCL)](https://github.com/kokkos/kokkos-fortran-interop): API for Fortran to C and C to Fortran multi-dimensional array interoperability, part of the Kokkos C++ Performance Portability Programming EcoSystem

[fortran-lua54](https://github.com/interkosmos/fortran-lua54): Fortran 2008 interface bindings to Lua 5.4, from interkosmos. There is also [fortran-lua53](https://github.com/interkosmos/fortran-lua53).

[Fortran-RInside](https://github.com/ivan-pi/Fortran-RInside): demonstration of Fortran interface to Rinside, for calling R from Fortran, by ivan-pi

[fortran-tcl86](https://github.com/interkosmos/fortran-tcl86): ISO_C_BINDING interface library for interoperability with Tcl/Tk 8.6, by interkosmos, allowing the user to embed Tcl into Fortran, create Tcl extensions in Fortran (with Tcl Stubs), access (a subset of) the Tcl/Tk C API from Fortran, use Tcl as an evaluatable configuration file format, and add graphical user interfaces to Fortran programs.

[fortran-unix](https://github.com/interkosmos/fortran-unix): Fortran 2008 ISO C binding interfaces to selected POSIX and SysV types, functions, and routines on 64-bit Unix-like operating systems, by interkosmos

[Fortran Unsigned Wrapper (funsignedwrapper)](https://github.com/johandweber/funsignedwrapper): module with functions for accessing unsigned variables in standard Fortran 2008, by Johann Andreas Weber

[fortran-xmpp](https://github.com/interkosmos/fortran-xmpp): interface bindings to the [XMPP](https://xmpp.org/about/technology-overview/) (Extensible Messaging and Presence Protocol) client library [libstrophe](http://strophe.im/libstrophe/), by interkosmos.

[fpydemo](https://github.com/banskt/fpydemo): demonstration of packaging a command line tool written in Python and Fortran, by Saikat Banerjee. The minimum working example has native Fortran codes compile to a shared library with F2PY, Lapack routines, and uses mpi4py for MPI parallelization.

[Frumpy](https://github.com/LynnColeArt/Frumpy): Fortran 2018 NumPy-compatible array engine, by Lynn Cole. It aims to provide a NumPy-shaped foundation for native Fortran array programming: an ndarray substrate with familiar semantics, explicit memory behavior, and understandable source code.

[fsys](https://github.com/yymmt742/fsys): wrapper module for system control, with procedures `isatty`, `sleep`, and `winsize`, by yymmt742

[Fortran_Julia_HPC](https://github.com/mbzadegan/Fortran_Julia_HPC): demo of high performance computing by linking Fortran and Julia with multithreading, by Mohamad Badiezadegan

[gld-arrow-fortran](https://github.com/leo-gan/gld-arrow-fortran): Fortran numeric arrays over the Arrow C Data Interface, by Leonid Ganeline. The library fills and reads ArrowSchema and ArrowArray for contiguous little-endian numeric buffers. It does not link libarrow, and it does not read or write Arrow IPC files or streams.

[hwinfo-fortran](https://github.com/ShinobuAmasaki/hwinfo-fortran): provides access to hardware information using OS APIs for Unix-like operating systems, by Shinobu Amasaki

[interfacing_fortran_from_python](https://github.com/ofmla/interfacing_fortran_from_python): training course -- interfacing Fortran and Python: using cffi, ctypes and Cython, by Oscar Mojica. It focuses on the explicit C interface route, that is, coding explicit C interface in Fortran and calling that with Python libraries.

[ISO_Fortran_binding_m](https://github.com/BerkeleyLab/ISO_Fortran_binding_m): provides an interface to the ISO_Fortran_binding.h C header file defined in the Fortran standard, including kind parameters, C-interoperable derived types, wrappers for standard functions, and utility functions, by Damian Rouson and Katherine Rasmussen

[java-f90-jni-dll](https://github.com/johnvanderton/java-f90-jni-dll): demonstrates calling a Fortran dynamic link library (DLL) from Java bean by using JNI/JNA, by John Van Derton

[Linking-f90-C-C-and-CUDA](https://github.com/CarvFS/Linking-f90-C-C-and-CUDA): Initial steps for calling C, C++ and CUDA from Fortran using the iso_c_binding, by Felipe_SC

[Low Precision Fortran (LPF)](https://github.com/mpimd-csc/low_precision_fortran): implements fp16 and bfloat16 on top of an int16 datatype, such that they become interoperable between C and Fortran via a reinterpretation of the pointers, by Martin Köhler. It uses Fortran 2008 features to provide an easy to use interface on the Fortran side.

[MatlabAPI](https://github.com/robince/MatlabAPI): Fortran 95 Matlab API

[MatlabFortran](https://github.com/aledinola/MatlabFortran): easily export data from Matlab to Fortran and back, by Alessandro Di Nola

[M_process](https://github.com/urbanjost/M_process): read and write lines to or from a process from Fortran via a C wrapper, by urbanjost

[M_system](https://github.com/urbanjost/M_system): module that allows Fortran to call commonly available C routines that perform basic system operations like creating and deleting files and directories, changing and querying file permits, getting basic ID and process information, ... and other POSIX system requests, by urbanjost

[node-fortran](https://github.com/IonicaBizau/node-fortran): bridge allowing Fortran code to be run from Node.js, by Ionică Bizău. Also [node.fortran](https://github.com/IonicaBizau/node.fortran) to execute Node.js in Fortran programs.

[NPY for Fortran](https://github.com/MRedies/NPY-for-Fortran): allows saving numerical Fortran arrays in Numpy's .npy or .npz format, by MRedies

[pkgfortran](https://github.com/albertopessia/pkgfortran): minimal R package for using Modern Fortran code in the backend, by Alberto Pessia

[pmem_fortran_interface](https://github.com/adrianjhpc/pmem_fortran_interface): interface by Adrian Jackson to the [libpmem](https://github.com/pmem/pmdk) library from the PMDK set of libraries. The aim is to allow persistent memory to be programmed directly from Fortran, rather than requiring every Fortran code developer to create their own interface or C/C++ code to exploit this functionality.

[popen-fortran](https://github.com/jacobwilliams/popen-fortran): module for popen() by Jacob Williams, which executes a command specified by a string argument, creates a pipe between the calling program and the executed command, and returns a pointer to a stream that can be used to either read from or write to the pipe.

[PythonFortran](https://github.com/tkotani/PythonFortran): simple example for Python calling Fortran codes in MPI, by Takao Kotani. The main program, which calls Fortran subroutines, is in Python invoking MPI by [mpi4py](https://mpi4py.readthedocs.io/en/stable/).

[python-fortran](https://github.com/pnavaro/python-fortran): Python-Fortran bindings examples, by Pierre Navaro

[python_from_fortran](https://github.com/halungge/python_from_fortran): examples of calling Python from Fortran using CFFI or [Forpy](https://github.com/ylikx/forpy), by halungge

[rclf](https://github.com/AChompSitsIn/rclf): minimal binding for ROS2 that enables Fortran programs to participate in ROS2 communication networks, by Noah Potischman. The Robot Operating System (ROS) is a meta operating system for robots.

[sockets-in-Fortran](https://github.com/ph-preux/sockets-in-Fortran): demonstration of a Fortran code communicating through a socket with a a C code that acts as a client in a socket based server/client communication, by Philippe Preux

[statamod](https://github.com/ajshephard/statamod): provides read/write access for Stata datasets from within Fortran, by Andrew Shephard

[sysexits-f18](https://github.com/kevinmatthes/sysexits-f18): Fortran 2018 version of the [sysexits.h](https://man.freebsd.org/cgi/man.cgi?query=sysexits&manpath=FreeBSD+4.3-RELEASE) codes, by Kevin Matthes

[tagarray](https://github.com/Open-Quantum-Platform/tagarray): small, dependency-light container by Cheol Ho Choi that holds named, typed, multi-dimensional arrays and lets every language bind to the same bytes — no copies, no serialization on the hot path

[tcp-client-server](https://github.com/modern-fortran/tcp-client-server): minimal TCP client and server in Fortran, used to teach interoperability with C. Companion code for Chapter 11 of [Modern Fortran: Building Efficient Parallel Applications](https://www.manning.com/books/modern-fortran), by Milan Curcic.

[uint-fortran](https://github.com/ShinobuAmasaki/uint-fortran): unsigned integer, 16 or 32 bit, that is interoperable with C, by Shinobu Amasaki

## Interpolation
[akima](https://github.com/andrewning/akima): 1-Dimensional Akima spline implementation with derivatives not only of the function, but also with respect to the original data points, by andrewnin. An Akima spline is a polynomial spline method that avoids overshooting issues common with many other splines (e.g., cubic splines), resulting in a more natural curve. 

[akima86](https://github.com/NRLMMD-GEOIPS/akima86): improved Akima method (Akima 1986) for 1-D piecewise polynomial interpolation, originally by H. Akima, updated by D. Ryglicki

[bspline-fortran](https://github.com/jacobwilliams/bspline-fortran): Multidimensional B-Spline Interpolation of Data on a Regular Grid, by Jacob Williams

[cubicsplines](https://github.com/thomasbiekoetter/cubicsplines): package for one-dimensional cubic spline interpolation, including evaluation of the function value, first derivative, and second derivative, by Thomas Biekötter. It is numerically robust and thread-safe.

[Delaunay Density Diagnostic (DDD)](https://github.com/LLNL/ddd): general purpose, computational approach to detecting the geometric scale of real-valued functions over a fixed domain using a deterministic interpolation technique from computational geometry. Associated paper: [Algorithm 1049: The Delaunay Density Diagnostic](https://dl.acm.org/doi/10.1145/3700134), by Andrew Gillette et al., ACM Transactions on Mathematical Software (2024).

[DelaunaySparse](https://github.com/vtopt/DelaunaySparse): interpolation in medium to high dimensions via a sparse subset of the Delaunay triangulation, from vtopt

[finterp](https://github.com/jacobwilliams/finterp): performs multidimensional (1D-6D) linear interpolation of data on a regular grid, by Jacob Williams. The code is written in modern Fortran (2003/2008) and is object-oriented and thread safe.

[FOLLIA](https://github.com/giacrossi/FOLLIA): evaluation of Lagrange coefficients and interpolation on uniform and non-uniform one-dimensional grids, by giacrossi

[FortranConsoleSpline](https://github.com/ja72/FortranConsoleSpline): module for cubic spline interpolation, by John Alexiou

[Fortran Library for Interpolating and Evaluating Splines (FLIES)](https://github.com/jkkr2/FLIES): spline library for operations on B-spline based shapes as e.g. wings or rotor blades, by jkkr2 and RiekeJ. It provides easy-to-use classes with high level interfaces.

[fortran-rbf](https://github.com/dongli/fortran-rbf): implementation of radial basis functions (RBF), by dongli

[gf_int_node](https://github.com/gfell/gf_int_node): subroutines to find the index of the right interpolating node for each data point in an ordered array, by Giulio Fella. It speeds up computation by exploiting the ordering of both the array of interpolating nodes and of the array of data points.

[grid_interpolation](https://github.com/ChristianSteger/grid_interpolation): interpolates between regular and unstructured grid (e.g. triangle mesh), by Christian Steger. The former interpolation is performed with bilinear interpolation, the latter with inverse distance weighting (IDW) and the application of a k-d tree to efficiently find the nearest neighobours.

[HiPPIS](https://github.com/ouermijudicael/HiPPIS): polynomial-based data-bounded and positivity-preserving interpolation software for function approximation and mapping data values between structure (uniform and nonuniform) meshes. Associated preprint: [Algorithm xxxx: HiPPIS A High-Order Positivity-Preserving Mapping Software for Structured Meshes](https://arxiv.org/abs/2310.08818), by Timbwaoga A. J. Ouermi, Robert M Kirby, Martin Berzins (2023)

[interpolation2d3d](https://github.com/arjenmarkus/interpolation2d3d): interpolation in two and three dimensions, by Arjen Markus. The packages srfpak, sphpak, qshep2d and qpshep3d implement an object-oriented interface to the interpolation packages by Robert Renka.

[interpolation](https://github.com/furstj/interpolation): Matlab/Octave-like interpolation functions such as linear and PCHIP (Piecewise Cubic Hermite Interpolating Polynomial), by Jiří Fürst

[kernelyze-base](https://github.com/kernelyze/kernelyze-base): computes low-rank approximations of two-variable functions ("kernels").
For many practically useful two-variable functions ("sign-regular kernels"), KernelyzeBase can compute new approximations which numerically achieve the smallest possible worst-case error among all rank-n approximations.

[lagrange_interpolator](https://github.com/jlokimlin/lagrange_interpolator): OOP library for 1 and 2-dimensional Lagrange interpolation, by Jon Lo Kim Lin

[Mean-preserving interpolation (mp-interp)](https://github.com/pjbartlein/mp-interp): implements four approaches for mean-preserving interpolation as might be applied, for example, to the interpolation of pseudo-daily values from monthly means, that when averaged, reproduce those monthly means, by Pat Bartlein

[NdSpline](https://github.com/Takayuki-Miyagi/NdSpline): multidimensional spline interpolation based on the B-spline method, by Takayuki Miyagi. For details, see G. D. Knott, [Interpolating cubic splines](https://www.springer.com/us/book/9781461270928), Springer 2000.

[newspline](https://github.com/ARVE-Research/newspline): mean-preserving spline interpolation scheme for interpolating one-dimensional data series into smaller time step, with additional options to impose lower, upper and/or percentage limit to interpolated values, by Jed O. Kaplan and Leo Lai

[PCHIP](https://github.com/jacobwilliams/PCHIP): piecewise cubic Hermite interpolation of data, by Jacob Williams. It features software to produce a monotone and "visually pleasing" interpolant to monotone data.

[Piecewise Polynomial Reconstruction (PPR)](https://github.com/dengwirda/PPR): high-order accurate piecewise polynomial reconstruction library, by Darren Engwirda

[polynomial_interpolation](https://github.com/jlm785/polynomial_interpolation): Lagrange polynomial interpolation with derivatives and error indication, by José Luís Martins

[pytspack](https://github.com/noaa-oar-arl/pytspack): Python wrapper by Barry Baker and Zachary Moon of Robert J. Renka's [TSPACK](http://www.netlib.no/netlib/toms/716), a curve-fitting package based on exponential tension splines with automatic selection of tension factors. TSPACK is a curve-fitting package based on exponential tension splines with automatic selection of tension factors.

[regridpack](https://github.com/jacobwilliams/regridpack): routines for interpolating values between one-, two-, three-, and four-dimensional arrays defined on uniform or nonuniform orthogonal grids, from Jacob Williams

[SHEPPACK](https://github.com/vtopt/sheppack): modified Shepard algorithm for interpolation of scattered multivariate data, by William Thacker and Layne Watson. It is [Algorithm 905](https://dl.acm.org/doi/10.1145/1824801.1824812) of ACM Transactions on Mathematical Software.

[sosie](https://github.com/brodeau/sosie): SOSIE is Only a Surface Interpolation Environment, by brodeau

[spharm-interp](https://github.com/ahbarnett/spharm-interp): MATLAB and Fortran routines for interpolation from scattered points on the sphere via spherical harmonics, by Alex Barnett et al.

[spline_interpolation_fortran](https://github.com/jlm785/spline_interpolation_fortran): spline subroutines written by Rondall E. Jones, modernized by José Luís Martins

[sprint](https://github.com/dongli/sprint): Spherical Remapping and Interpolation library, from dongli

[stripy](https://github.com/underworldcode/stripy): Python interface from underworldcode to TRIPACK and STRIPACK Fortran code for (constrained) triangulation in Cartesian coordinates and on a sphere. Stripy is an object-oriented package and includes routines from SRFPACK and SSRFPACK for interpolation (nearest neighbor, linear and hermite cubic) and to evaluate derivatives.

[ttcross](https://github.com/savostyanov/ttcross): cross interpolation of high-dimensional arrays in tensor train format. An associated preprint is [Parallel cross interpolation for high-precision calculation of high-dimensional integrals](https://arxiv.org/abs/1903.11554) (2019), by Sergey Dolgov and Dmitry Savostyanov.

[WenOOF](https://github.com/Fortran-FOSS-Programmers/WenOOF): Weighted Essentially Non-Oscillatory (WENO) interpolation, from Fortran-FOSS-Programmers

## Linear Algebra
[aldaas2021robust](https://github.com/prj-/aldaas2021robust): code associated with paper by Al Daas, Hussam and Jolivet, Pierre and Scott, Jennifer A., "A Robust Algebraic Domain Decomposition Preconditioner for Sparse Normal Equations", 2021, SIAM Journal on Scientific Computing

[amg4psblas](https://github.com/sfilippone/amg4psblas): Algebraic Multigrid Package based on PSBLAS (Parallel Sparse BLAS version 3.7), for the iterative solution of large and sparse linear systems, by sfilippone et al.

[arpack-ng](https://github.com/opencollab/arpack-ng): collection of Fortran77 subroutines designed to solve large scale eigenvalue problems, from opencollab

[ARPACK_PARPACK](https://github.com/KingJGod/ARPACK_PARPACK): solves large eigenvalue problems in double precision in standard Fortran 90, by KingJGod

[Automatically Tuned Linear Algebra Software (ATLAS)](https://github.com/math-atlas/math-atlas): applies empirical techniques in order to provide portable performance. At present, it provides C and Fortran77 interfaces to a portably efficient BLAS implementation, as well as a few routines from LAPACK.

[bddcml](https://github.com/sistek/bddcml): massively parallel solver of systems of linear equations using Multilevel Balancing Domain Decomposition based on Constraints (BDDC), by sistek

[Bidiagonal updating algorithms (BDUP)](https://github.com/johannesbrust/bdup): algorithms to use Givens rotations to restore the updated bidiagonal to new bidiagonal again and to use a compact representation of Householder reflectors, by Johannes J. Brust. A related preprint is [Fast and Accurate SVD-Type Updating in Streaming Data](https://arxiv.org/abs/2509.02840), by Johannes J. Brust and Michael A. Saunders.

[BLAS77Interface](https://github.com/foxtran/BLAS77Interface/): modules and wrappers for BLAS and LAPACK routines, by foxtran and acidicMercury8. The goal is to expose all BLAS/LAPACK interfaces through type-safe Fortran modules, enabling safer usage of BLAS/LAPACK and optional masking or renaming of BLAS/LAPACK symbols.

[blas-interface](https://github.com/awvwgk/blas-interface): interface declarations for basic linear algebra subprograms, by Sebastian Ehlert

[blis-fortran](https://github.com/ivan-pi/blis-fortran): prototype bindings by Ivan Pribec for the [BLIS](https://github.com/flame/blis) (BLAS-like Library Instantiation Software) framework, that can be used to perform high-performance dense linear algebra operations via a BLAS-like API

[Bolander-Linear-Algebra-Library](https://github.com/bolanderc/Bolander-Linear-Algebra-Library): implements several numerical linear algebra techniques for solving systems of equations, finding eigenvalues and decomposition techniques, by Christian Bolander

[BLZPACK](https://github.com/oamarques/BLZPACK): set of subprograms to compute the eigenvalues and eigenvectors (x) of the "standard" eigenvalue problem or the "generalized" eigenvalue problem for sparse symmetric matrices, by Osni Marques

[ButterflyPACK](https://github.com/liuyangzhuan/ButterflyPACK): software for rapidly solving large-scale dense linear systems that exhibit off-diagonal rank-deficiency, by liuyangzhuan

[chol-rev](https://github.com/imurray/chol-rev): reverse-mode routine written in FORTRAN 77, modeled after the fast LAPACK Cholesky routine DPOTRF, which uses blocked level-3 BLAS routines

[cosma_fortran_example](https://github.com/moritzleucke/cosma_fortran_example): minimal example of how to call Communication-Optimal-Matrix-Multiplication (COSMA) pxgemm from Fortran, by Moritz Leucke

[cyclic-banded-matrix](https://github.com/mostlyharmlessone/cyclic-banded-matrix): solves cyclic banded matrices, by mostlyharmlessone

[DBCSR](https://github.com/cp2k/dbcsr): Distributed Block Compressed Sparse Row matrix library, by cp2k

[diaglib](https://github.com/Molecolab-Pisa/diaglib): library of matrix-free iterative algorithms to compute a few eigenvalues and eigenvectors of large matrices, by Ivan Gianni et al. The available algorithms are locally optimal block preconditioned conjugate gradient and [Davidson-Liu](https://gqcg-res.github.io/knowdes/the-davidson-liu-diagonalization-method.html).

[DLA-Future-Fortran](https://github.com/eth-cscs/DLA-Future-Fortran): interface for [DLA-Future](https://github.com/eth-cscs/DLA-Future), a C++ task-based linear algebra library providing GPU-enabled distributed eigensolvers, by Rocco Meli et al.

[EigenExa](https://github.com/RIKEN-RCCS/EigenExa): high-performance parallel eigenvalue solver, from the [RIKEN Center for Computational Science](https://www.r-ccs.riken.jp/en/), that works on many cutting-edge HPC platforms, including the [K Computer](https://www.riken.jp/en/collab/resources/kcomputer/)

[Eigensolver_gpu](https://github.com/NVIDIA/Eigensolver_gpu): generalized eigensolver for symmetric/hermetian-definite eigenproblems with functionality similar to the DSYGVD/X or ZHEGVD/X functions available within LAPACK/MAGMA, by Josh Romero et al. This solver has less dependencies on CPU computation than comparable implementations within MAGMA, which may be of benefit to systems with limited CPU resources or to users without access to high-performing CPU LAPACK libraries.

[Eigenvalue SoLvers for Petaflop-Applications (ELPA)](https://github.com/marekandreas/elpa): scalable eigensolver for dense, symmetric (Hermitian) matrices

[eigensolvers based on unitary core transformations (eiscor)](https://github.com/eiscor/eiscor): subroutines for accurately and efficiently solving matrix eigenvalue problems using essentially 2x2 unitary matrices. An associated paper is Jared L. Aurentz, Thomas Mach, Raf Vandebril, and David S. Watkins. [Fast and stable unitary QR algorithm](https://etna.math.kent.edu/volumes/2011-2020/vol44/abstract.php?vol=44&pages=327-341). Electronic Transactions on Numerical Analysis. Vol. 44, pp. 327-341. 2015.

[eplinalg](https://github.com/kyungminlee/eplinalg): automated type-migration pipeline for the classical numerical-linear-algebra stack — BLAS, BLACS, LAPACK, PBLAS, ScaLAPACK, MUMPS — retargeted from the standard DOUBLE PRECISION / DOUBLE COMPLEX working type to a wider arithmetic, by Kyungmin Lee

[expokit](https://github.com/rasmusgo/expokit): matrix exponential package

[Fortran GeneraL Math modules (fglm)](https://github.com/jordan4ibanez/fglm): defines types and operations for a 4x4 matrix and 3-element vectors, for `int32`, `real32`, and `real64` data, providing some functionality of the JOML – Java OpenGL Math Library, by jordan4ibanez

[fortran-lapack-examples](https://github.com/perazz/fortran-lapack-examples): FortranCon 2025: Precision-Agnostic BLAS/LAPACK and Modern Linear Algebra API Presentation Materials and Examples, by Federico Perini et al.

[fortran_lu_solver](https://github.com/fluman4u/fortran_lu_solver): high-performance library for performing LU matrix factorization and solving systems of linear equations, by fluman4u. It employs a partially pivoting algorithm to ensure numerical stability and includes a complete test suite and application examples.

[fortsparse](https://github.com/lazy-fortran/fortsparse): backend-pluggable sparse direct solver, by Christopher Albert. It solves square real or complex double systems `A x = b` through one public API, independent of the library that does the factorization. 

[FLAPWxHZ](https://github.com/venovako/FLAPWxHZ): Hari-Zimmermann complex generalized hyperbolic SVD and EVD. Associated paper: [The LAPW Method with Eigendecomposition Based on the Hari--Zimmermann Generalized Hyperbolic SVD](https://epubs.siam.org/doi/10.1137/19M1277813), by Sanja Singer, Edoardo Di Napoli, Vedran Novaković, and Gayatri Čaklović, SIAM Journal on Scientific Computing, Vol. 42, Iss. 5 (2020)

[FlexiBLAS](https://github.com/mpimd-csc/flexiblas): wrapper library that enables the exchange of the BLAS (Basic Linear Algebra System) and LAPACK (Linear Algebra PACKage) implementation used in an executable without recompiling or re-linking it, by Martin Köhler and Jens Saak

[ForBLAS](https://github.com/gha3mi/forblas): compile the BLAS and their drivers using the Fortran Package Manager, by Seyed Ali Ghasemi. [ForLAPACK](ForLAPACK) does so for LAPACK. 
[ForSVD](https://github.com/gha3mi/forsvd) provides functions and subroutines for calculating the singular value decomposition (SVD) of a matrix, calling LAPACK. [ForEig](https://github.com/gha3mi/foreig) calculates eigenvalues and eigenvectors using LAPACK or MKL. [ForPCA](https://github.com/gha3mi/forpca) does principal component analysis (PCA).
[ForInv](https://github.com/gha3mi/forinv) calculates the inverse and pseudoinverse of a matrix.

[ForDot](https://github.com/gha3mi/fordot): overloads the dot_product function to enable efficient dot product with/without coarrays, by Seyed Ali Ghasemi

[ForMatMul](https://github.com/gha3mi/formatmul): library that overloads the matmul function to enable efficient matrix multiplication with coarrays, by Seyed Ali Ghasemi

[fortran_csr](https://github.com/cometscome/fortran_csr): library to construct and multiply a matrix in compressed sparse row (CSR) format, by Yuki Nagai

[Fortran_Davidson](https://github.com/NLESC-JCER/Fortran_Davidson): Modern Fortran implementation of the Davidson diagonalization algorithms, from NLESC-JCER

[fortran-lapack](https://github.com/perazz/fortran-lapack): modern Fortran implementation of the Reference-LAPACK library, by Federico Perini. The reference Fortran 77 library is automatically downloaded from its master repository, and processed to create Modern Fortran modules with full explicit typing features.

[fortran_lsp](https://github.com/ivan-pi/fortran_lsp): Fortran routines from "Solving Least Squares Problems" by C. Lawson and R. Hanson, with improved interfaces, from ivan-pi

[FortranMatrix](https://github.com/KNAnagnostop/FortranMatrix): code for matrix multiplication, trace, hermitianization, special matices, Pauli matrices, sorting, as well as more complicated calculations like computing eigenvalues, eigenvectors, determinants, Pfaffians, inverse of a matrix, and tensor products, calling Lapack and BLAS, by Konstantinos Anagnostopoulos

[FSPARSE](https://github.com/jalvesz/FSPARSE): object-oriented API for sparse matrices with some basic kernels and utility functions, such as conversion from dense matrices and matrix-vector products, by jalvesz. Supported sparse matrix types are COordinate Sparse format (COO), Compressed Sparse Row format (CSR), Compressed Sparse Column format (CSC), and [ELLPACK](https://people.math.sc.edu/Burkardt/data/sparse_ellpack/sparse_ellpack.html) (ELL).

[GEVP-PDHGEQZ](https://github.com/NLAFET/GEVP-PDHGEQZ): parallel ScaLAPACK-style package of routines for solving nonsymmetric real generalized eigenvalue problems, from NLAFET

[hello-sparse-blas](https://github.com/jfdev001/hello-sparse-blas): minimal sparse BLAS CMake project with Fortran and Intel MKL, demonstrating sparse matrix-vector multiplication, by Jared Frazier

[HSSPACK](https://github.com/shengguolsg/HSSPACK): fast algorithms for the symmetric tridiagonal eigenvalue problems, the bidiagonal SVD and the banded DC problems, which are based on the hierarchically semiseparable (HSS) matrix techniques. Associated paper: [An improved divide-and-conquer algorithm for the banded matrices with narrow bandwidths](https://www.sciencedirect.com/science/article/pii/S0898122116301249), by Xiangke Liao et al., Computers & Mathematics with Applications (2016)

[Induced Dimension Reduction (IDRS-package)](https://github.com/mbvangijzen/IDRS-package): package for solving large and sparse nonsymmetric linear systems of equations, by Martin van Gijzen. An iteration parameter determines the amount of vector operations and storage required by the method.

[insitu_array](https://github.com/PaulStryck/insitu_array): in-place array transpose for Fortran, by Paul Stryck. Module uses a 1D array for storage and mimics differently shaped views to the same underlying data via pointer reassignment. 

[Interpolative Decomposition Library (libid)](https://github.com/fastalgorithms/libid): a related preprint is [ID: a software package for low-rank approximation of matrices via interpolative decompositions](https://tygert.com/id_doc.4.pdf), by P. Martinsson et al. (2014)

[JACSD](https://github.com/venovako/JACSD): utilities for the Jacobi-type (G/H)SVD algorithms and beyond, plus a Cosine-Sine Decomposition tester, by Vedran Novaković. Associated projects [here](https://github.com/venovako)

[JKogb](https://github.com/venovako/JKogb): software supplement for the paper [Kogbetliantz-type algorithm for the hyperbolic SVD](https://link.springer.com/article/10.1007/s11075-021-01197-4), by Vedran Novakovi & Sanja Singer, Numerical Algorithms (2022). Also [KogAcc](https://github.com/venovako/KogAcc), a portable Kogbetliantz-type SVD for general matrices

[keksipurkki-demos-qr](https://github.com/keksipurkki/keksipurkki-demos-qr): implicit QR method, by Elias Toivanen

[kiss](https://github.com/ivan-pi/kiss): Krylov-based iterative sparse solvers, by Ivan Pribec

[Lanczos_Iterator](https://github.com/lanczos-iterator/Lanczos_Iterator): Lanczos program for large sparse Hermitian matrices, by F. D. M. Haldane -- Fortran with a C99 interface. It obtains maximally-accurate low-lying eigenvalues and the corresponding orthonormal eigenvectors.

[lapack](https://github.com/Reference-LAPACK/lapack): subroutines for solving the most commonly occurring problems in numerical linear algebra

[LAPACK_Examples](https://github.com/numericalalgorithmsgroup/LAPACK_Examples): example programs showing how to call LAPACK driver and computational routines (Fortran double precision), from numericalalgorithmsgroup

[LAPACK95](https://github.com/scivision/LAPACK95): CMake and Meson enhanced mirror of Netlib LAPACK95, from SciVision

[libsparse](https://github.com/jvdp1/libsparse): Fortran 2003 library that provides objects to create and handle rectangular and square sparse matrices using different formats: Linked List, COOrdinate storage (with elements stored using a hashing function), or Compressed Row Storage, by Jeremie Vandenplas. The library relies on different libraries, such as BLAS/LAPACK libraries, PARDISO (at this stage, Intel MKL PARDISO), and METIS 5. 

[LIBXSMM](https://github.com/hfp/libxsmm): library for specialized dense and sparse matrix operations as well as for deep learning primitives such as small convolutions, from hfp

[LightKrylov](https://github.com/nekStab/LightKrylov): provides a simple set of Krylov-based techniques to study the spectral properties of the exponential propagator. Associated paper: R. S. Frantz, J.-Ch. Loiseau, and J.-Ch. Robinet. [Krylov methods for large-scale dynamical systems: applications in fluid dynamics.](https://asmedigitalcollection.asme.org/appliedmechanicsreviews/article-abstract/75/3/030802/1156502/Krylov-Methods-for-Large-Scale-Dynamical-Systems?redirectedFrom=fulltext) Appl. Mech. Rev., 2023.

[Lin_Alg](https://github.com/Quentin-Marecat/Lin_Alg): pedagogical codes for Cholesky, QR, and Hessenberg decompositions, Gram-Schmidt orthonormalization, matrix inversion, RQ process diagonalization + shift method, Jacobi diagonalization, iterative power diagonalization + shift method, eigenvectors using iterative method, and A.x = b solution with residual improvement, by Quentin Marecat

[linalg](https://github.com/jchristopherson/linalg): linear algebra library that provides a user-friendly interface to several BLAS and LAPACK routines, by jchristopherson

[LinAlgf90](https://github.com/Takayuki-Miyagi/LinAlgf90): modern Fortran wrappers for the eigenvalue functionality of Lapack, by Takayuki Miyagi

[linalg_fortran](https://github.com/Euler-37/linalg_fortran): interface to Lapack procedures that invert matrices, compute determinants, compute eigenvalues and eigenvectors of symmetric or Hermitian matrices, and compute U*A*U.T, by Euler-37

[linear_system_solvers](https://github.com/M-Badri/linear_system_solvers): wrappers by M-Badri for libraries solving systems of linear equations, including [Lis: Library of Iterative Solvers for Linear Systems](https://www.ssisc.org/lis/index.en.html)

[LRAP](https://github.com/sbudzinskiy/LRAP): subroutines for the constrained low-rank approximation of matrices and tensors: low-rank nonnegative matrix and tensor approximation, 
low-rank nonnegative matrix completion, and low-rank matrix and tensor approximation in the maximum norm, associated with paper [On the distance to low-rank matrices in the maximum norm.](https://www.sciencedirect.com/science/article/pii/S0024379524000570), by Stanislav Budzinskiy, Linear Algebra Appl (2024)

[LSMR](https://github.com/jacobwilliams/LSMR): code for sparse equations and least squares, originally by David Fong and Michael Saunders, updated by Jacob Williams

[LSQR](https://github.com/jacobwilliams/LSQR): Fortran 2008 edition of [LSQR](https://web.stanford.edu/group/SOL/software/lsqr/), a conjugate-gradient type method for solving sparse linear equations and sparse least-squares problems, by Jacob Williams.

[lusol](https://github.com/jacobwilliams/lusol): sparse LU factorization for square and rectangular matrices A, with Bartels-Golub-Reid updates for column replacement and other rank-1 modifications, by Michael Saunders, updated by Jacob Williams

[madrigal](https://github.com/octoflar/madrigal): matrix derivative tests for forward and reverse mode automatic differentiation, by R. Quast

[MARIA-Fortran](https://github.com/sbudzinskiy/MARIA-Fortran): library for working with low-rank matrices and tensors: truncated SVD, truncated SVD with sketching, adaptive cross approximation with rook pivoting, cross approximation based on the maximum-volume principle, cross approximation based on the maximum-projective-volume principle, elements of Riemannian geometry of fixed-rank matrices, and tensor-train SVD, by Stanislav Budzinskiy

[Matran](https://github.com/Beliavsky/Matran): wrapper that implements matrix operations and computes matrix decompositions using Lapack and the Blas, by G. W. Stewart. Although Matran is not based on a formally defined matrix language, it provides the flavor and convenience of coding in matrix oriented systems like Matlab or Octave.

[Matrix Equations PACKage (MEPACK)](https://github.com/mpimd-csc/mepack): library for the solution of dense Sylvester-like matrix equations, by Martin Köhler.

[M_blas](https://github.com/urbanjost/M_blas): Fortran BLAS library implemented as a free-format module, by urbanjost

[mfi](https://github.com/14NGiestas/mfi): modern Fortran Interfaces to BLAS and LAPACK, by 14NGiestas

[Minimum Split Checkerboard Decomposition (MSCBDECOMP)](https://github.com/CaptainSifff/mscbdecomp): obtain sparse representations of the matrix exponential, by CaptainSifffl. Reference: Minimal Split Checkerboard Method for Exponentiating Sparse Matrices and Its Applications in Quantum Statistical Mechanics, by Che-Rung Lee, SIAM J. Sci. Comput. 35-2 (2013), pp. C143-C171, https://doi.org/10.1137/110838716

[M_LA](https://github.com/urbanjost/M_LA): small collection of linear algebra routines, including reshaping an array, creating a [magic square](https://en.wikipedia.org/wiki/Magic_square) array, and computing the determinant and inverse of a matrix, by urbanjost

[minila](https://github.com/ghbrown/minila): lightweight, standalone set of common linear algebraic operations for vectors and matrices, by Gabriel Brown

[minres](https://github.com/willdickson/minres): implementation of MINRES by Will Dickson based on the original Fortran 90 code by Chris Paige, Sou-Cheng Choi, and Michael Saunders, which solves sparse symmetric systems Ax = b

[moa-fortran](https://github.com/wyphan/moa-fortran): Mathematics of Arrays library for modern Fortran, by Wileam Y. Phan

[Monolis](https://github.com/nqomorita/monolis): Morita's non-overlapping / overlapping domain decomposition based linear equation solver. Has both a direct solver (LU) and many iterative solvers

[MPI_GEVP](https://github.com/sims-code/MPI_GEVP): Fortran 90+ program for solving the generalized eigenvalue problem on distributed computers, by sims-code

[MSOLV](https://github.com/TRIBO-Pprime/MSOLV): API for the direct sparse solvers [MUMPS](https://mumps-solver.org/index.php), [UMFPACK](https://en.wikipedia.org/wiki/UMFPACK), [SuperLU](https://github.com/xiaoyeli/superlu), and [MA48](http://www.hsl.rl.ac.uk/catalogue/ma48.html), by Arthur Francisco

[nnls](https://github.com/cuamll/nnls): non-negative least squares (NNLS) solver calling BLAS and LAPACK, by cuamll

[NTPoly](https://github.com/william-dawson/ntpoly): massively parallel library for computing the functions of sparse matrices, by william-dawson

[OpenBLAS](https://github.com/xianyi/OpenBLAS): optimized BLAS library based on GotoBLAS2 1.13 BSD version, by xianyi

[PaScaL_TDMA](https://github.com/MPMC-Lab/PaScaL_TDMA): efficient and scalable computational procedure to solve many tridiagonal systems in multi-dimensional partial differential equations, from MPMC-Lab

[pcgcoarray](https://github.com/jvdp1/pcgcoarray): Coarray Fortran library and programs for running some iterative solvers in parallel, by Jeremie Vandenplas. The iterative solvers currently implemented are Chebyshev, Conjugate Gradient (CG), Preconditioned CG (PCG), and Flexible PCG.

[pfapack-sys-rs](https://github.com/Duumbo/pfapack-sys-rs): Rust bindings by Dimitri Bonanni-Surprenant to the Fortran library [pfapack](https://michaelwimmer.org/downloads.html), a library by Michael Wimmer for numerically computing the Pfaffian of a real or complex skew-symmetric matrix

[PFLARE](https://github.com/stevendargaville/PFLARE): library to solve linear systems in parallel with PETSc, with interfaces in C, Fortran, and Python. An associated paper is [AIR multigrid with GMRES polynomials (AIRG) and additive preconditioners for Boltzmann transport](https://www.sciencedirect.com/science/article/pii/S0021999124005904), by Steven Dargaville et al., Journal of Computational Physics (2024).

[polynomial_arnoldi](https://github.com/loiseaujc/polynomial_arnoldi): polynomial Arnoldi preconditioner for GMRES, applied to the 2D Poisson equation, by Jean-Christophe Loiseau

[PROPACK](https://github.com/poulson/PROPACK): set of functions for computing the singular value decomposition of large and sparse or structured matrices  

[PSBLAS3](https://github.com/sfilippone/psblas3): Parallel Sparse Basic Linear Algebra Subroutines, from sfilippone

[psfun](https://github.com/Cirdans-Home/psfun): library under development focused on the computation of matrix-function vector products equation for large and sparse matrix in a distributed setting, by Fabio Durastante and Salvatore Filippone

[PSMMA_Git](https://github.com/shengguolsg/PSMMA_Git): Parallel Structured Matrix Multiplication Algorithms for low-rank displacement matrices, including Toeplitz, Hankel, Cauchy and Vandermonde matrices, by Shengguo Li. 

[qdldl-fortran](https://github.com/jacobwilliams/qdldl-fortran): port of QDLDL, the sparse $LDL^T$ solver for quasi-definite matrices used inside the OSQP solver, by Jacob Williams. It comes with fill-reducing orderings (AMD and reverse Cuthill–McKee) and an object-oriented interface. 

[qrupdate-ng](https://github.com/mpimd-csc/qrupdate-ng): library for fast updating of QR, LU, and Cholesky decompositions, by Jaroslav Hajek, updated by M. Koehler and C. Himpe

[scalapack](https://github.com/Reference-ScaLAPACK/scalapack): library of high-performance linear algebra routines for parallel distributed memory machines. ScaLAPACK solves dense and banded linear systems, least squares problems, eigenvalue problems, and singular value problems.

[ScalapackFx](https://github.com/dftbplus/scalapackfx): modern Fortran 2003 wrappers for the routines of the ScaLAPACK library, by Ben Hourahine et al. Currently mostly the routines related to diagonalization are covered.

[SEVP-PDHSEQR-Alg953](https://github.com/NLAFET/SEVP-PDHSEQR-Alg953): parallel ScaLAPACK-style library for solving nonsymmetric standard eigenvalue problems, using the Hessenberg QR algorithm with aggressive early deflation on distributed memory HPC systems, from NLAFET

[Sherman-Morrison](https://github.com/TREX-CoE/Sherman-Morrison): matrix-inversion algorithms based on the paper of P. Maponi, "The solution of linear systems by using the Sherman–Morrison formula", doi:10.1016/j.laa.2006.07.007, from TREX-CoE

[SOLVERS_BCGSTAB_GMRES](https://github.com/JNSresearcher/SOLVERS_BCGSTAB_GMRES): BiConjugate Gradient STABilization (BiCGSTAB) and Generalized Minimum RESidual (GMRES) methods for solving sparse linear systems, with an application to calculating of three-dimensional fields, by J. Sochor

[spag_lapack](https://github.com/urbanjost/spag_lapack): experimental WIP of LAPACK processed with plusFORT spag(1) and configured to build with FPM, by urbanjost

[spam: SPArse Matrix](https://github.com/cran/spam): set of R functions for sparse matrix algebra with underlying Fortran code. An associated paper is [Block Sparse Cholesky Algorithms on Advanced Uniprocessor Computers](https://epubs.siam.org/doi/10.1137/0914063), by Esmond G. Ng and Barry W. Peyton, SIAM Journal on Scientific Computing (1993).

[sparse-fortran](https://github.com/scivision/sparse-fortran): sparse array examples using MUMPS, Scalapack, BLACS, PARDISO with CMake and Meson, from SciVision

[sparse_fortran](https://github.com/Euler-37/sparse_fortran): derived types for sparse matrices in COO and CSR format with functions for matrix multiplication, by Euler-37

[Sparse Iterative parallel linear solver](https://github.com/tueboesen/Sparse-iterative-parallel-linear-solver): developed in Fortran/OpenMP by Tue Bosen, and designed with focus on speed especially in parallel. The code uses a block-splitting of the linear system without any overlap. It is intended to be used on matrices which have already been reordered using a reverse Cuthill-Mckee reordering.

[SParse matrices in Object-Oriented Fortran (SPOOF)](https://github.com/samharrison7/spoof): modern, object-oriented Fortran library for sparse matrix computations, by Sam Harrison. It largely draws on the SPARSKIT library, adding an object-oriented interface to improve usability.

[Sparse Parallel Robust Algorithm Library (SPRAL)](https://github.com/ralna/spral): library for sparse linear algebra and associated algorithms. It is primarily developed by the Numerical Analysis group at STFC Rutherford Appleton Laboratory.

[sparseSET](https://github.com/dorivalpiedadeneto/sparseSET): library for assembling sparse matrices, by Dorival Piedade Neto et al.

[SpecialMatrices](https://github.com/loiseaujc/SpecialMatrices): simple package providing specialized routines for operations such as computing the determinant, inverse, singular value decomposition, and eigenvalues, for common structured matrix types, such as diagonal, bidiagonal, tridiagonal, symmetric tridiagonal, Poisson2D, by Jean-Christophe Loiseau

[Spectrum-Revealing CUR (SR-CUR)](https://github.com/Rioghasarig/sr-cur): tool for the low rank CUR decomposition of sparse matrices, by Onyebuchi Ekenta. SR-CUR implements a novel CUR decomposition method that allows it to scale to larger matrices and produce more accurate factorizations than previous methods.

[SpLLT](https://github.com/NLAFET/SpLLT): sparse direct solver for computing the solution of symmetric positive definite linear systems, from NLAFET. The factorization phase, which is the most computationally intensive part, is based on a task-based Cholesky algorithm and the parallel code is implemented using a runtime system. 

[STCollection](https://github.com/oamarques/STCollection): contains matrices that have been used for testing LAPACK's symmetric tridiagonal eigensolvers and bidiagonal SVD algorithms. The collection includes symmetric tridiagonal matrices and (upper) bidiagonal matrices. The original set of matrices in the collection has been described in Marques, Demmel, Voemel, and Parlett, [A Testing Infrastructure for Symmetric Tridiagonal Eigensolvers](https://people.eecs.berkeley.edu/~demmel/Demmel_pubs_07_11_final/J82_Alg880_Testing_Infrastructure_for_LAPACK.pdf), ACM TOMS, 35:2008. 

[TensorTools](https://github.com/llamm-de/tensor_tools): modern Fortran library for tensor calculus, by Lukas Lamm

[transpose-free Quasi Minimal Residual library for GPUs (tfQMRgpu)](https://github.com/real-space/tfQMRgpu): solves linear equations for several right hand sides (RHSs) at a time using *vectorization* over CUDA threads, for block sparse matrices in BSR format, by Paul Baumeister et al. Written in CUDA C and callable from Fortran.

[tri_indices](https://github.com/yymmt742/tri_indices): provides a mapping/inverse mapping from an index of an upper triangular matrix to an index of a one-dimensional array, by yymmt742

[tt-fort](https://github.com/oseledets/tt-fort): Fortran computing core of the TT-Toolbox. It also includes two slightly customized libraries for doing fast local solvers in eigenvalue and dynamical problems.

[vanhuffel](https://github.com/ivan-pi/vanhuffel): partial total least squares routines from Sabine Van Huffel

[Visual-Fortran-Solvers](https://github.com/Niceno/Visual-Fortran-Solvers): linear equation solvers, including preconditioned conjugate gradient, by Bojan Niceno, adapted from [Numerical Analysis: Mathematics of Scientific Computing](https://web.ma.utexas.edu/CNA/NA3/), by David Kincaid & Ward Cheney, using OpenACC to access GPUs

[Zolo-SVD](https://github.com/shengguolsg/Zolo-SVD): implements QDWH-PD, QDWH-SVD, and Zolo-SVD algorithms. It uses the [ELPA](https://pure.mpg.de/rest/items/item_2029617/component/file_2030620/content) package to compute the eigendecompositions when computing SVD. A structured QR factorization algorithm is also included, which are modified from Scalapack routines and are usually faster. Associated paper: [A high performance implementation of Zolo-SVD algorithm on distributed memory systems](https://www.sciencedirect.com/science/article/abs/pii/S0167819118301807), by Shengguo Li et al., Parallel Computing (2019).

## Materials Science
[Abaqus-Fortran-Subroutine](https://github.com/SpringNuance/Abaqus-Fortran-Subroutine): documentation and examples of Fortran subroutines calling Abaqus, by Nguyen Xuan Binh

[ABAQUS_subroutines](https://github.com/davidmorinNTNU/ABAQUS_subroutines): codes covering some aspects of material mechanics, by David Morin. Each example has a Fortran subroutine, an ABAQUS input file for both Standard and Explicit, a Python post-processing script to extract results from ABAQUS/viewer, a Python script to plot the results, and a PDF presentation of the subroutine, the input file structure and the results.

[Ab Initio Restructuring Tool Enabling Modelling of Interface Structures (ARTEMIS)](https://github.com/ExeQuantCode/ARTEMIS): generates and predicts interfaces between two crystals, by Ned Thaddeus Taylor and Steven Paul Hepplestone

[AMSimulator](https://github.com/Shahid718/AMSimulator): code associated with the paper [High performance additive manufacturing phase field simulation: Fortran Do Concurrent vs OpenMP](https://www.sciencedirect.com/science/article/abs/pii/S0927025625001314), by Shahid Maqbool and Byeong-Joo Lee, <i>Computational Materials Science</i> (2025)

[ANSYS-USERELEMENT-PHFLD](https://github.com/Andrey-Fog/ANSYS-USERELEMENT-PHFLD): Phase field fracture realized by ANSYS custom USERELEMENT subroutine, by Andrey Tumanov. Also [ANSYS_USERMAT_LEMAITRE](https://github.com/Andrey-Fog/ANSYS_USERMAT_LEMAITRE), a Lemaitre damage accumulation model with combined isotropic (Voce) and kinematic (Chaboche) hardening, [ANSYS-USERMAT-Ramberg-Osgood](https://github.com/Andrey-Fog/ANSYS-USERMAT-Ramberg-Osgood), a plasticity model of 3D solid elements or plane elements in plane strain or axisymmetric stress state, and [ANSYS-USERMAT-CMSG](https://github.com/Andrey-Fog/ANSYS-USERMAT-CMSG), for mechanism-based strain gradient plasticity.

[Atom/Molecule/Material Software Kit (atomsk)](https://github.com/pierrehirel/atomsk): command-line program meant to manipulate atomic systems, and convert from and to various file formats, by pierrehirel et al.

[Boundary Element Software for 3D Linear Elasticity (BESLE_v1.0)](https://github.com/Afgr1087/BESLE_v1.0): software for carrying out 3D simulations of solids under quasi-static, inertial and high-rate boundary conditions for transient analysis, associated with a [paper](https://www.sciencedirect.com/science/article/abs/pii/S0010465521001211) by Andres F. Galvis et al., Computer Physics Communications (2021)

[BraWl](https://github.com/ChrisWoodgate/BraWl): performs lattice-based atomistic simulations of alloys with an internal energy given by a Bragg-Williams Hamiltonian, implementing both Monte Carlo methods (simulated annealing, transition matrix Monte Carlo, Wang-Landau sampling) and nested sampling. An associated paper is [Compositional phase stability in medium-entropy and high-entropy Cantor-Wu alloys from an ab initio all-electron Landau-type theory and atomistic modeling](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.105.115124), by Christopher D. Woodgate and Julie B. Staunton, <i>Physical Review B</i>, (2022).

[cdpm2](https://github.com/githubgrasp/cdpm2): related [paper](https://www.sciencedirect.com/science/article/pii/S0020768313002886): Grassl, Peter, Dimitrios Xenos, Ulrika Nyström, Rasmus Rempling, and Kent Gylltoft. "CDPM2: A damage-plasticity approach to modelling the failure of concrete." International Journal of Solids and Structures 50, no. 24 (2013): 3805-3816

[CompDam - Deformation Gradient Decomposition (DGD)](https://github.com/nasa/CompDam_DGD): continuum damage mechanics (CDM) material model intended for use with the Abaqus finite element code, by Frank A. Leone et al. It aims to provide an accurate representation of mesoscale damage modes in fiber-reinforced polymer composite materials in finite element models in which each ply is discretely represented.

[Computational Resource for Eroded Surface Topology (CREST)](https://github.com/TRIBO-Pprime/CREST): generate numerical rough surfaces that respect size, statistical moments (skewness and kurtosis), principal correlation lengths, asperity orientation, and periodicity, by Arthur Francisco. Also [TPGLIB](https://tribo-pprime.github.io/TPGLIB/), routines related to surface topographic analyses.

[DiffuseCode](https://github.com/tproffen/DiffuseCode): suite of programs to simulate disordered and nanomaterials, by tproffen et al.

[disorder](https://github.com/jichunlian/disorder): code corresponding to paper "Algorithm for generating irreducible site-occupancy configurations" (2020), by Ji-Chun Lian et al.

[DMFTwDFT](https://github.com/DMFTwDFT-project/DMFTwDFT): calculates electronic, vibrational and elastic properties in strongly correlated materials (SCM) using beyond-DFT methods such as DFT+U, DFT+Hybrids and DFT+DMFT (Dynamical Mean Field Theory) with a variety of different DFT codes

[Düsseldorf Advanced Material Simulation Kit (DAMASK)](https://github.com/eisenforschung/DAMASK): flexible and hierarchically structured model of material point behavior for the solution of elastoplastic boundary value problems along with damage and thermal physics, from eisenforschung. An associated paper is [DAMASK – The Düsseldorf Advanced Material Simulation Kit for modeling multi-physics crystal plasticity, thermal, and damage phenomena from the single crystal up to the component scale](https://www.sciencedirect.com/science/article/pii/S0927025618302714), by F. Roters et al., Computational Materials Science (2019).

[EXCEED-DM](https://github.com/tanner-trickle/EXCEED-DM): EXtended Calculation of Electronic Excitations for Direct detection of Dark Matter, by tanner-trickle

[FEV-tools](https://github.com/edugirao/FEV-tools): collection of tools to work with embedding tensors representing 3-regular graphs (analogous to 2D nanocarbon structures made solely of tricoordinated atoms), by Eduardo Girao. Deals with a simple .fev tensor format and with related .flg/.fcs formats associated to more complex entities describing the 3-regular graphs (flag graph/faces info set).

[Finite Element Polycrystal Plasticity (FEPX)](https://github.com/acmelab-ua/FEPX): parallel finite element-based elasto-viscoplastic framework for use in modeling large deformations of polycrystalline aggregates, from acmelab-ua

[gbXstallography](https://github.com/gr20cmu/gbXstallography): programs used to compute and plot distributions of grain boundary properties, by Gregory S. Rohrer et al. More information is [here](http://mimp.materials.cmu.edu/rohrer/gbXstallography/).

[General Tool for Electron Emission Calculations (GETELEC)](https://github.com/AndKyr/GETELEC): computational tool for calculating electron emission current and Nottingham effect heat for metallic emitters, associated with the paper [A general computational method for electron emission and thermal effects in field emitting nanotips](https://www.sciencedirect.com/science/article/abs/pii/S0927025616305523), by A. Kyritsakis and F. Djurabekova, Computational Materials Science (2017)

[GLaMM_model](https://github.com/RichGraham/GLaMM_model): code associated with paper [Microscopic theory of linear, entangled polymer chains under rapid deformation including chain stretch and convective constraint release](https://pubs.aip.org/sor/jor/article-abstract/47/5/1171/239803/Microscopic-theory-of-linear-entangled-polymer), by Richard S. Graham et al., <i>Journal of Rheology</i> (2003)

[GPMaterials](https://github.com/felipefr/gpmaterials): implements a rich set of finite element formulations for finite strain hyperelasticity, damage, multi-scale solid mechanics in both continuum and discrete level (truss-like network of fibres), by Felipe Figueredo Rocha

[GraSPH](https://github.com/edoyango/GraSPH): Smoothed-particle Hydrodynamics (SPH) program originally intended for simulations of bulk granular material as well as fluids, by Edward Yang. Src_CAF contains code intended to run multi-core configuration enabled with the Coarray Fortran 2008 features, and src_GPU contains code intended to run on a CUDA-enabled GPU.

[Hard-fit-by-minimization](https://github.com/LaszloSToth/Hard-fit-by-minimization): efficient program to fit a stress-strain curve by the empirical function derived from crystal plasticity, by LaszloSToth

[hyplas](https://github.com/mestradam/hyplas): finite element program for implicit small and large strain analysis of hyperelastic and elasto-plastic two-dimensional and axisymmetric solids, from the book [Computational Methods for Plasticity: Theory and Applications](https://www.wiley.com/legacy/wileychi/desouzaneto/)

[Inverse Design of Materials by Multi-objective optimization (IM2ODE)](https://github.com/YueyuZhang/IM2ODE): target properties of concern include the optical and electronic-structure properties of semiconductors, hardness of crystals, etc, by Yueyu Zhang et al.  IM2ODE can easily predict the atomic configurations with desired properties for three dimensional structure, interface and cluster, even complex defect in solid.

[LBsoft](https://github.com/copmat/LBsoft): software for soft glassy emulsion simulations, by Fabio Bonaccorso et al.

[Los Alamos Polycrystal code (LApx)](https://github.com/lanl/LApx): predicts the mechanical response of crystalline materials subjected to arbitrary quasi-static (i.e., low strain rates) scenarios. LApx uses fast Fourier transform based methods to solve for the stress and strain states at each point within a complex microstructure.

[LUSE_ENGR851_ICME](https://github.com/jmanthony3/LUSE_ENGR851_ICME): scripts necessary to bridge certain length scales of Integrated Computational Materials Engineering design process, by Joby M. Anthony III

[mef90](https://github.com/bourdin/mef90): reference implementation of the variational approach to fracture, as described in several papers, by Blaise Bourdin

[merchant_modeling](https://github.com/lfmalves/merchant_modeling): performs machining analysis based on Merchant’s theory of orthogonal cutting, which is a predictive model of chip formation that assumes a perfectly plastic workpiece and a sharp cutting edge, by Luis F. M. Alves

[MulSKIPS](https://github.com/MulSKIPS/MulSKIPS): Kinetic Monte Carlo super-Lattice code designed to simulate with atomic resolution the kinetics of processes (e.g., PVD, CVD, laser annealing) involving elements, alloys and compounds characterized by the sp3 bond symmetry. An associated paper is G. Calogero et al., [Multiscale modeling of ultrafast melting phenomena](https://www.nature.com/articles/s41524-022-00720-y), npj Computational Materials 8, 36 (2022)

[NH-TOPOPT-FORTRAN](https://github.com/jeffreyguevaracorzo/NH-TOPOPT-FORTRAN): generates mechanical metamaterials based on a process of topological optimisation and numerical homogenisation, by Jeffrey Guevara-Corzo. An associated paper is [How to determine composite material properties using numerical homogenization](https://www.sciencedirect.com/science/article/abs/pii/S0927025613005302), by Erik Andreassen and Casper Schousboe Andreasen, Computational Materials Science (2014).

[Nonlinear MetaMaterial MPI Solver (NM^3)](https://github.com/wonnie87/NMCube): codes and example files used in paper, "High-Performance Large-Scale Simulation of Multi-stable Metastructures", by M. Hwang, C. Scalo, and A. F. Arrieta, to be published.

[OrganicSolarCellModel](https://github.com/zhouych87/OrganicSolarCellModel): code associated with the paper [Towards predicting the power conversion efficiencies of organic solar cells from donor and acceptor molecule structures](https://pubs.rsc.org/en/content/articlelanding/2014/TC/C7TC05290A), by Yecheng Zhou et al., Journal of Materials Chemistry C (2018)

[Polymer Self-Consistent Field Theory (PSCF)](https://github.com/dmorse/pscf): numerically solves the polymer self-consistent field theory (SCFT) for spatially periodic structures formed by block copolymer melts and mixtures of block copolymers with linear homopolymers and/or small molecule solvents, by David Morse et al.

[pseudoRandom Approach For Finding Local Energetic minima (RAFFLE)](https://github.com/ExeQuantCode/RAFFLE): package for structural prediction applied to material interfaces, associated with the paper [Predicting Phase Stability at Interfaces](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.132.066201), by J. Pitfield et al., Physical Review Letters (2024)

[RuSseL3D](https://github.com/cjrevelas/RuSseL3D): applies the Finite Element Method to run three-dimensional calculations on heterogeneous polymer systems, based on Self-Consistent Field Theory (SCFT), by Constantinos J. Revelas et al. It can address homopolymer melts in contact with solid surfaces and provide with
useful results regarding the thermodynamics and the structural properties of the system. 

[simulated_tem](https://github.com/mason-daniel/simulated_tem): compute simulated transmission electron microscope images in dynamical two beam condition. An associated paper is [Simulated TEM imaging of a heavily irradiated metal](https://www.sciencedirect.com/science/article/pii/S1359645424005135), by Daniel R. Mason et al., Acta Materialia (2024)

[SISSO](https://github.com/rouyang2017/SISSO): data-driven method combining symbolic regression and compressed sensing toward accurate & interpretable models, by rouyang2017

[sulfur-magma](https://github.com/charlesll/sulfur-magma): predicts of sulfur redox state in magmatic liquids, by Roberto Moretti and Charles Le Losq. Associated paper: Moretti, R., & Ottonello, G. (2003). A polymeric approach to the sulfide capacity of silicate slags and melts. Metallurgical and Materials Transactions B, 34(4), 399–410. doi.org/10.1007/s11663-003-0066-1

[Thermal-Diffusivity](https://github.com/mason-daniel/Thermal-Diffusivity): computes the electronic thermal diffusivity of a highly defected elemental metal. An associated paper is [Estimate for thermal diffusivity in highly irradiated tungsten using molecular dynamics simulation](https://journals.aps.org/prmaterials/abstract/10.1103/PhysRevMaterials.5.125407), by Daniel R. Mason et al., Physical Review Materials (2021)

[thermo_pw](https://github.com/dalcorso/thermo_pw): ab-initio computation of material properties, by dalcorso

[Truchas](https://github.com/truchas/truchas): physics-based modeling and simulation of manufacturing processes, from Los Alamos National Laboratory. Its core capabilities are primarily geared toward metal casting, with developing capabilities for metal additive manufacturing. 

[umat_finite_viscoelasticity](https://github.com/thealanjason/umat_finite_viscoelasticity): User Material Model Implementation (UMAT) based on Finite Viscoelasticity Theory for Hydrogels in Abaqus, by Alan Correa

[usrmat_LS-Dyna_Fortran](https://github.com/jfriedlein/usrmat_LS-Dyna_Fortran): basics to implement user-defined materials (usrmat, umat, utan) in [LS-Dyna](https://www.lstc.com/products/ls-dyna) with Fortran, by jfriedlein

## Mesh Generation
[amiller-geometry](https://github.com/Beliavsky/amiller-geometry): Alan Miller's 2-D convex-hull routine `envelope`, packaged by Beliavsky. The original routine returns the indices of the polygon vertices in clockwise order, and this package preserves the external envelope procedure and also provides a module whose convex_hull wrapper allocates the returned index vector automatically and handles zero- and one-point inputs.

[EqualSpherePartition](https://github.com/GongZheng-Justin/EqualSpherePartition): partitions the surface of a sphere into regions of equal area, by Zheng Gong. Reference: Leopardi P. [A partition of the unit sphere into regions of equal area and small diameter](http://citeseerx.ist.psu.edu/viewdoc/summary?doi=10.1.1.90.2213)[J]. Electronic Transactions on Numerical Analysis Etna, 2006, 25(1):2006.

[FEconv](https://github.com/victorsndvg/FEconv): utility to convert between several mesh and FE field formats, like ANSYS mesh files (.msh), MD Nastran input files (.bdf), I-Deas Universal (.unv), VTK files (.vtk), etc. 

[fishman](https://github.com/dongli/fishman): generate Spherical Centroidal Voronoi Tessellation (SCVT) mesh for using in geophysical modeling, by dongli

[foap4](https://github.com/jannisteunissen/foap4): combines [p4est: Parallel Adaptive Mesh Refinement on Forests of Octrees](https://www.p4est.org/) with OpenAcc and Fortran, by Jannis Teunissen. The goal is to build a simple and compact code for numerical simulations on quadtrees/octrees, using multiple GPUs.

[FOrtran Surfaces, Solids, Immersed boundaries and Level sets (FOSSIL)](https://github.com/szaghi/FOSSIL): geometry for simulation codes: surfaces and 2-D curves read, repaired, processed and measured; signed distances and level sets; immersed-boundary queries and AMR tagging; exact cut cells and their solver support; curvilinear blocks and overset assembly; body-fitted grids; moving bodies and collision; on the CPU or bit-exact on the GPU, by Stefano Zaghi.

[geompack](https://github.com/jchristopherson/geompack): modernization by Jason Christopherson of the [GEOMPACK](https://www.sciencedirect.com/science/article/abs/pii/0961355291900364) Fortran 77 library by Barry Joe for computing Delaunay triangulations

[gmsh-fpm](https://github.com/gnikit/gmsh-fpm): provides access to the Fortran F2018 API of Gmsh, examples of how to use the Fortran API, and a Fortran compiled executable for Gmsh itself, by gnikit

[High Order Hex-Quad Mesh (HOHQMesh)](https://github.com/trixi-framework/HOHQMesh): generates all-quadrilateral meshes with high-order boundary information, by David A. Kopriva et al.

[hopr](https://github.com/flexi-framework/hopr): High Order Preprocessor is an open-source software for the generation of three-dimensional unstructured high-order meshes, from Numerics Research Group. These meshes are needed by high-order numerical methods like Discontinuous Galerkin, Spectral Element Methods or pFEM, in order to retain their accuracy if the computational domain includes curved boundaries.

[IDWarp](https://github.com/mdolab/idwarp): uses an inverse distance method to modify the location of mesh volume nodes given a perturbation of the surface nodes, from mdolab. Associated with paper N. Secco, G. K. W. Kenway, P. He, C. A. Mader, and J. R. R. A. Martins, “Efficient Mesh Generation and Deformation for Aerodynamic Shape Optimization”, AIAA Journal, 2021. doi:10.2514/1.J059491

[LaGriT](https://github.com/lanl/LaGriT): Los Alamos Grid Toolbox (LaGriT) is a library of user callable tools that provide mesh generation, mesh optimization and dynamic mesh maintenance in two and three dimensions.

[libsupermesh](https://github.com/firedrakeproject/libsupermesh): library for serial and parallel mesh intersection, or supermeshing. An associated paper is [Conservative interpolation between volume meshes by local Galerkin projection](https://www.sciencedirect.com/science/article/abs/pii/S0045782510002276), by James R. Maddison and Patrick E. Farrell, Computer Methods in Applied Mechanics and Engineering (2011).

[local_mesh_refinement](https://github.com/PhiPsi-Software/local_mesh_refinement): performs local refinement of XFEM-enriched 3D hexahedral elements, from PhiPsi-Software. Given the original mesh (*.elem and *.node files) and a file (*.ennd) that describes enriched nodes, this program generates the refined mesh (output.elem and output.ndoe).

[meshf](https://github.com/ofgn/meshf): 2D Delaunay triangulation, by ofgn. Future plans include implementing Delaunay refinement, constrained Delaunay, 3D Delaunay, and structured mesh capabilities.

[Model for Ocean-laNd-Atmosphere predictioN (MONAN-Model)](https://github.com/monanadmin/MONAN-Model): community model of the Unified Earth System that aims to be a numerical model that covers all scales, geographical and temporal, of the entire Earth system and its implications, by Denis Eiras et al.

[MPI-AMRVAC](https://github.com/amrvac/amrvac): parallel adaptive mesh refinement framework aimed at solving (primarily hyperbolic) partial differential equations by a number of different numerical schemes. The emphasis is on (near) conservation laws and on shock-dominated problems in particular.

[OpenMeshConverter](https://github.com/nfherrin/OpenMeshConverter): open source utility to convert various publicly available mesh formats, by Nicholas Herring. It takes a version 4 Gmsh file (tested with version 4.1) and converts it to the THOR mesh format, and there are plans to extend this converter to intake other versions of Gmsh and exodus.

[overkit-fortran](https://github.com/majosm/overkit-fortran): overset grid assembly and remapping toolkit, by Matt Smith. Overset meshes are a method for representing complex geometry in computational fluid dynamics and other types of PDE-based simulations. There is a parallel C++ [version](https://github.com/majosm/overkit).

[pyhyp](https://github.com/mdolab/pyhyp): uses hyperbolic volume mesh marching schemes to extrude structured surface meshes into volume meshes, by mdolab. pyHyp is used as a preprocessing step in the geometry and mesh-creation process prior to an optimization.

[shabaka](https://github.com/omhafez/shabaka): command-line tool that reads segmented images and generates watertight surface meshes (or b-reps) of the objects of interest, by omhafez. Surface meshes can be piped into mesh generation tools for scientific computing, 3D printing programs, or visualization software.

[smesh](https://github.com/trixi-framework/smesh): package for generating and handling unstructured triangular and polygonal meshes, by Simone Chiocchetti and Michael Schlottke-Lakemper

[TetMeshF90](https://github.com/Kingdageek/TetMeshF90): mesh Library, based on the [Hierarchical Array-based Half-facet Data Structure](https://link.springer.com/article/10.1007/s00366-014-0378-6) by X. Zhao et al, for representation and multilevel refinement of 3D tetrahedral meshes, by Nonso Mgbechi

[XH5For](https://github.com/victorsndvg/XH5For): library to read and write parallel partitioned FEM meshes taking advantage of the Collective/Independent IO provided by the HDF5 library, by victorsndvg and Stefano Zaghi. XH5For is not a general-purpose XDMF library, it only reads XDMF files written by itself

## Molecular Dynamics
[ABIN](https://github.com/PHOTOX/ABIN): performs ab initio molecular dynamics, by Daniel Hollas et al. It was designed specifically to deal with quantum nuclear effects.

[AUTOSURF-v1.3](https://github.com/autosurf/AUTOSURF-v1.3): suite of codes for the automated construction of potential energy surfaces (PES) for van der Waals systems. The fitting algorithms implemented in the code are based on the L-IMLS methodology, and have many advanced features such as options for data-point placement, flexibility to include gradients in the fit, iterative refinement, and symmetry recognition.

[Caracal](https://github.com/Trebonius91/Caracal): enables a wide variety of molecular dynamics applications. Associated paper: [Caracal: A Versatile Ring Polymer Molecular Dynamics Simulation Package](https://pubs.acs.org/doi/10.1021/acs.jctc.3c00568), by Julien Steffen, J. Chem. Theory Comput. 2023

[DeePMD-kit-Fortran-Cpp-interface](https://github.com/robinzyb/DeePMD-kit-Fortran-Cpp-interface): Fortran interface by Yongbin Zhuang and Futaki Haduki to [DeePMD-kit](https://github.com/deepmodeling/deepmd-kit), a package written in Python and C++, designed to minimize the effort required to build deep learning-based model of interatomic potential energy and force field and to perform molecular dynamics (MD).

[dl-poly](https://github.com/ccp5UK/dl-poly): general-purpose classical molecular dynamics (MD) simulation software developed at Daresbury Laboratory since 1992. Over the years has been transformed from a replicated memory code to a distributed memory one. 

[EmDee](https://github.com/atoms-ufrj/EmDee): platform to test simulation methods that involve the mechanics of many atoms, such as different thermostats and barostats, hybrid Monte Carlo algorithms, etc, from atoms-ufrj

[Empirical Valence Bond - Quantum mechanical derived force field (EVB-QMDFF)](https://github.com/Trebonius91/EVB-QMDFF): Ring Polymer Molecular Dynamics (RPMD) and rate constant calculations on black-box potential energy surfaces, by Julien Steffen

[examples from "Computer Simulation of Liquids"](https://github.com/Allen-Tildesley/examples): code by Michael P. Allen and Dominic J. Tildesley to accompany book. The programs contain some explanatory comments, and are written, in the main, in Fortran 2003/2008.

[j_presto](https://github.com/jikebe-AIST/j_presto): program suite that compiles subprograms for preparing input files and executing molecular dynamics (MD) simulations, specifically for biomolecules such as proteins, by Jinzen Ikebe. This suite features the original computational method, Adaptive Lambda Square Dynamics (ALSD) simulation, which enables comprehensive conformational sampling by enhancing conformational changes in specific regions of the molecule.

[kg4vasp](https://github.com/conodipaola/kg4vasp): Kubo-Greenwood for transport properties from First Principle Molecular Dynamics with VASP, by conodipaola

[laser_diatom_md](https://github.com/Shikshokio/laser_diatom_md): time-dependent molecular dynamics simulation of a gas of diatomic molecules (several molecular parameters, such as mass, bond length and force parameters may be chosen), by Shikshokio. A related paper is [Dynamics and Hydrodynamics of Molecular Superrotors](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cphc.201600508), by Uri Steinitz et al., <i>ChemPhysChem</i> (2016).

[Hefei-NAMD](https://github.com/QijingZheng/Hefei-NAMD): ab-initio nonadiabatic molecular dynamics program, by QijingZheng and WeibinChu

[Molecular-Dynamics-Simulation](https://github.com/itsfuad/Molecular-Dynamics-Simulation): molecular dynamics simulation program for simulating Lennard-Jones particles, with Python-based analysis tools, by Fuad Hasan

[Non-adiabatic EXcited-state Molecular Dynamics (NEXMD)](https://github.com/lanl/NEXMD): command-line program to understand the non-radiative relaxation of a main-block molecule with 100s of atoms and 10s of relevant excited states on the picosecond time scale after a vertical photoexcitation, by Walter Malone et al.

[Packmol](https://github.com/m3g/packmol): creates an initial point for molecular dynamics simulations by packing molecules in defined regions of space, from Martinez Molecular Modeling Group. The packing guarantees that short range repulsive interactions do not disrupt the simulations.

[Phonon-Inspired Normal Dynamics of Lattices (PINDOL)](https://github.com/acammarat/pindol): package to performs atom dynamics in the NVE and NVT ensembles, exploiting the Normal Dynamics formalism, allowing to perform ab initio molecular dynamics at the cost of molecular dynamics. An associated paper is [Integrating Newton’s equations of motion in the reciprocal space](https://pubs.aip.org/aip/jcp/article-abstract/161/8/084111/3309613/Integrating-Newton-s-equations-of-motion-in-the), by Antonio Cammarata et al., <i>Journal of Chemical Physics</i> (2024).

[PIMDkk](https://github.com/kuwahatakazuaki/PIMDkk): Path Integral Molecular Dynamics program by kuwahatakazuaki. Also [PIMDanalysis2](https://github.com/kuwahatakazuaki/PIMDanalysis2) to analyze the results of PIMD simulations.

[Playmol](https://github.com/atoms-ufrj/playmol): software for building molecular models, by ‪Charlles Abreu‬ et al. Molecules are created with simple scripts consisting of a small set of commands, molecular topology arises naturally when atoms are connected (automatic detection of angles and dihedrals), integration with Packmol provides a way of creating complex molecular systems, and generation of LAMMPS and OpenMM files provides a way of performing efficient MD simulations.

[QUIP](https://github.com/libAtoms/QUIP): collection of software tools to carry out molecular dynamics simulations, from libAtoms. It implements a variety of interatomic potentials and tight binding quantum mechanics, and is also able to call external packages, and serve as plugins to other software such as LAMMPS, CP2K and also the python framework ASE.

[QXMD](https://github.com/USCCACS/QXMD): scalable, parallel program for Quantum Molecular Dynamics simulations with various eXtensions, from USCCACS. Its simulation engine is based on (time-dependent) density functional theory using pseudopotentials and plane-wave basis, while extensions include nonadiabatic electron-nuclei dynamics and multiscale shock technique.

[Reactive MultiParticle Collision Dynamics - Molecular Dynamics (RMPCDMD)](https://github.com/pdebuyl-lab/RMPCDMD): code associated with paper [RMPCDMD: Simulations of colloids with coarse-grained hydrodynamics, chemical reactions and external fields](https://openresearchsoftware.metajnl.com/articles/10.5334/jors.142), by Pierre de Buyl et al., <i>Journal of Open Research Software</i> (2017).

[Reactive_PB_NN_MD](https://github.com/jmcdaniel43/Reactive_PB_NN_MD): reactive molecular dynamics code based on PB-NN potentials, in which neural networks are utilized in the off-diagonal elements of the Hamiltonian to mediate the chemical reactions, by Sam Delmerico et al. This code uses a custom update algorithm to calculate PME forces for the diabatic states in the Hamiltonian matrix.

[Relativistic and Electromagnetic Molecular Dynamics Simulation for Nanoscale Phenomena](https://github.com/Mtanaka77/Relativistic_Molecular_Dynamics_Simulation): associated paper: M. Tanaka and M. Murakami, [Relativistic and electromagnetic molecular dynamics simulations for a carbon-gold nanotube accelerator](https://www.sciencedirect.com/science/article/abs/pii/S0010465519300906), Computer Physics Communications, 241, 56-63 (2019)

[Reykjavík University Molecular Dynamics code for Electron Emission and Dynamics (RUMDEED)](https://github.com/NanoPhysicsCenter/RUMDEED): molecular dynamics program for simulations of vaccum diodes, by Kristinn Torfason et al.

[RXMD](https://github.com/USCCACS/RXMD): simulates large-scale Reactive Force Field molecular dynamics (MD) simulations on from commodity laptops to high-end supercomputing platforms, from USCCACS. rxmd has been used in a various class of material studies, such as shock-induced chemical reactions, stress corrosion cracking, underwater bubble collapse, fracture of self-healing ceramics and oxidation of nanoparticles.

[SIS](https://github.com/Hori-Lab/SIS): coarse-grained molecular dynamics simulation with the Single-Interaction-Site RNA model, by Naoto Hori et al.

[Strain_CGMD](https://github.com/ieebon/Strain_CGMD): nonlinear bending motion of single walled carbon nanotubes (SWCNT) calculated by molecular dynamics simulation has been depicted using coarse grained molecular dynamics (CGMD), which is modeled as a simple beads system, by Heeyuen Koh et al.

[Structure_factor_FFT](https://github.com/jmcdaniel43/Structure_factor_FFT): computes structure factors using the particle mesh Ewald approach, by Jesse Gatten McDaniel. Either the electron density structure factor can be computed for X-ray scattering (uses form factors), or the total charge density can be computed (uses input force field charges) to evaluate sum rules

## Multiple Precision
[amiller-quad-precision](https://github.com/beliavsky/amiller-quad-precision): modernization of Alan Miller's quadruple-precision Fortran interfaces, by Beliavsky

[ARbitrary PRECision Computation Package (ARPREC)](https://github.com/BL-highprecision/ARPREC): software package for performing arbitrary precision arithmetic. It consists of a revision and extension of David H. Bailey's earlier [MPFUN](https://www.davidhbailey.com/dhbsoftware/) package, enhanced with special IEEE numerical techniques.

[814-fm-2001](https://github.com/ToMs-Algo/814-fm-2001): [Algorithm 814: Fortran 90 software for floating-point multiple precision arithmetic, gamma and related functions](https://dl.acm.org/doi/10.1145/504210.504211), by David M. Smith, whose [site](https://dmsmith.lmu.build/) has the latest version. Also [911-fm-2010](https://github.com/ToMs-Algo/911-fm-2010), Algorithm 911: Multiple-Precision Exponential Integral and Related Functions, and [786-fm-1997](https://github.com/ToMs-Algo/786-fm-1997), Algorithm 786: multiple-precision complex arithmetic and functions.

[FmaX](https://github.com/htymjun/FmaX): fypp-powered GPU device function generator to maximize performance with hardware-native FMA (fused multiply-add) optimization, by Jun Hatayama

[FMPFR](https://github.com/tkoenig1/FMPFR): Fortran binding to the [GNU MPFR Library multi-precision library](https://www.mpfr.org/), by Thomas Koenig

[Fortran Multiple Precision Library (FMPL)](https://github.com/supercomputerprimesearch/fmpl): by Zander Lewis

[mpfun90](https://github.com/APN-Pucky/mpfun90): software by David H. Bailey that permits a new or existing Fortran 90 program to utilize multiple-precision arithmetic, or in other words a level of numeric precision that ranges from 50 digits to hundreds or thousands of digits if required. A more recent version is MPFUN2020.

[MPFUN2020](https://github.com/jacobwilliams/MPFUN2020): thread-safe arbitrary precision package that enables one to perform floating-point computations (real and complex) to arbitrarily high numeric precision, by making only relatively minor changes to existing Fortran-90 programs (mostly changes to type statements), by David H. Bailey. All basic arithmetic operations and transcendental functions are supported, together with several special functions. FPM package by Jacob Williams [here](https://github.com/jacobwilliams/mpfun2020-var1). Bailey's [High-Precision Software Directory](https://www.davidhbailey.com/dhbsoftware/) also has <b>DQFUN</b>: A double-quad precision package with special functions (approx. 66 digits), <b>QXFUN</b>: A quad precision package with special functions (approx. 33 digits), and <b>DDFUN</b>: A double-double precision package with special functions (approx. 30 digits).

[QD](https://github.com/BL-highprecision/QD): double-double and quad-double package for Fortran and C++, by Michael Orlitzky and X. Sherry Li

## Neural Networks and Machine Learning
[Adaptive Training for High Efficiency Neural Network Applications (ATHENA)](https://github.com/nedtaylor/athena): library for developing and handling neural networks (with a focus on convolutional neural networks), by Ned Taylor

[ANN-Fortran](https://github.com/Box-Tools/ANN-Fortran): Fortran-C interface from Box-Tools for using [ANN](http://www.cs.umd.edu/~mount/ANN/), a C++ library for both exact and approximate nearest neighbor searching in spaces of various dimensions, by David M. Mount and Sunil Arya

[autofit](https://github.com/Auto-Mech/autofit): fit permutationally invariant polynomials (PIPs), by Auto-Mech

[Easy Neural Networks for Use in Fortran (ENNUF)](https://github.com/metoffice/ennuf): software for translating machine learning models defined in Python into Fortran code, from the UK Met Office.

[fastGPT](https://github.com/certik/fastGPT): fast GPT-2 inference, by Ondřej Čertík, described in a post [FastGPT: Faster than PyTorch in 300 Lines of Fortran](https://ondrejcertik.com/blog/2023/03/fastgpt-faster-than-pytorch-in-300-lines-of-fortran/)

[ferrite](https://github.com/rbitr/ferrite): code for simple, lightweight transformers, such as a [Sentence Transformer](https://www.sbert.net/index.html), by Andrew Marble

[FKB](https://github.com/scientific-computing/FKB): two-way deep learning bridge between Keras and Fortran, from scientific-computing

[fnn](https://github.com/cerea-daml/fnn): implements simple, sequential neural networks, by CEREA DA-ML team. Once a network is constructed, the forward operator is available with apply_forward and can be applied both in training and inference mode. 

[forncnn](https://github.com/mizu-bai/forncnn): experimental Fortran binding for [ncnn](https://github.com/Tencent/ncnn) c_api, by mizu-bai. Ncnn is a high-performance neural network inference framework optimized for the mobile platform.

[fortgp](https://github.com/lazy-fortran/fortgp): implementation of exact, zero-mean scalar Gaussian-process regression, by Christopher Albert. The squared-exponential covariance has amplitude measured as a standard deviation and one positive length per input dimension, in that input's units.

[FortInfer](https://github.com/thirawat27/FortInfer): modern LLM inference engine written from scratch, by Thirawat Sinlapasomsak. It runs the same GGUF files as llama.cpp and decodes on an NVIDIA GPU at 76–96 % of llama.cpp's speed (91 % on average).

[FortLearner](https://github.com/NaoMatch/FortLearner): linear regression, logistic regression, stochastic gradient descent, decision trees, ensemble trees, boosting trees, and dimension reduction, by NaoMatch

[fortml](https://github.com/lazy-fortran/fortml): machine-learning library providing dense regression (including weighted Bayesian-ridge posterior inference), binary classification, neural models, exact and approximate Gaussian processes, lazy linear operators, and optimizer-facing derivative products, by Christopher Albert

[fortnet](https://github.com/vanderhe/fortnet): using atom-centered symmetry functions to characterize local atomic environments, Fortnet provides easy access to the Behler-Parrinello-Neural-Network architecture to predict atomic or global properties of a physical system, featuring powerful but optional MPI parallelism, by vanderhe

[fortran2xgb](https://github.com/christophkeller/fortran2xgb): interface for calling XGBoost from Fortran, by Christoph Keller. The idea is to train an XGBoost model externally, e.g. in Python, then save that model to disk (in the XGBoost internal binary format, e.g. using Booster.save_model() in Python), and later call the model from Fortran to make a prediction.

[fortran_calls_tensorflow](https://github.com/putschblos/fortran_calls_tensorflow): how to calls a TensorFlow from Fortran 2003, by putschblos

[fortran_dnn_from_tf](https://github.com/ajfurlong/fortran_dnn_from_tf): provides a straightforward yet very accurate framework for using deep neural networks (DNNs) previously trained with TensorFlow to make predictions in a Fortran project, by ajfurlong. This approach allows Fortran programs to leverage the predictive power of TensorFlow-trained models without requiring complex integration or dependencies beyond HDF5 for data handling. Also [fortran_bayesian_nn_from_tf](https://github.com/ajfurlong/fortran_bayesian_nn_from_tf) for Bayesian neural networks.

[Fortran FLANN binding](https://github.com/ivan-pi/fortran-flann): Fortran bindings to the FLANN library for performing fast approximate nearest neighbor searches in high dimensional spaces, by ivan-pi

[Fortran-ML-Interface](https://github.com/RWTH-HPC/Fortran-ML-Interface): interface to the [AIxeleratorService](https://github.com/RWTH-HPC/AIxeleratorService), a library to couple HPC applications with machine/deep learning inference accelerated on GPUs or other devices, from RWTH-HPC

[fortran-NeuralNetwork](https://github.com/Jonas-Finkler/fortran-NeuralNetwork): Simple implementation of a neural network, implemented in Fortran, by Jonas-Finkler 

[fortransformer](https://github.com/pueo-labs/fortransformer): transformer inference engine, by Nick Seal. Verified against llama.cpp, run on every CPU and GPU its compilers can target, and kept small enough to read end to end.

[fortran-tf-lib](https://github.com/Cambridge-ICCS/fortran-tf-lib): code and examples on directly calling Tensorflow / Pytorch / Keras ML models from Fortran, from Cambridge-ICCS

[Fortran-Torch-Adapter](https://github.com/luc99hen/FTA): integrates a deep learning model into a Fortran environment, by luc99hen

[FTorch](https://github.com/Cambridge-ICCS/FTorch): code and examples on directly calling Pytorch ML models from Fortran, from Cambridge-ICCS

[gpf](https://github.com/ots22/gpf): small Fortran library for Gaussian process regression. It currently implements value predictions with dense Gaussian processes, and projected-process approximate Gaussian processes

[Inference-Engine](https://github.com/BerkeleyLab/inference-engine): software library by Damian Rouson et al. for researching ways to efficiently propagate inputs through deep, feed-forward neural networks exported from Python by the companion package nexport

[KohonenF03](https://github.com/khaors/KohonenF03): library for Self-Organizing Maps, by Oscar Garcia-Cabrejo. Self-Organizing Maps or Kohonen Maps are powerful computational tools to cluster multivariate data using a topology preservation approach

[KohonenF08](https://github.com/khaors/KohonenF08): library for Self-Organizing Maps using object-oriented programming and modern Fortran features, by Oscar Garcia-Cabrejo

[llama2.f90](https://github.com/rbitr/llama2.f90): Toy LLaMA2 model inference, by rbitr, based on [llama2.c](https://github.com/karpathy/llama2.c) by Andrej Karpathy

[ML4ESM](https://github.com/tzhang-ccs/ML4ESM): code associated with paper [A Fortran–Python interface for integrating machine learning parameterization into earth system models](https://gmd.copernicus.org/articles/18/1917/2025/), by Tao Zhang et al., <i>Geoscientific Model Development</i> (2025)

[MlFortran](https://github.com/Etdescamps/MlFortran): library designed for the writing and the development of Complex System models, by Etienne Descamps. It is written in a modern object-oriented Fortran 2008 and has a C and C++ interface. Its aim is to ease the development of complex models in lower level language such as C/C++ and Fortran by providing structures and algorithms that can be found in higher level programming language such as Matlab or Python/SciPy.

[mlxanes](https://github.com/tneth/mlxanes): machine learning x-ray absorption near edge structure: An OpenMP parallelised multivariate linear regression Fortran program for predicting XANES spectra from an xyz file, by tneth

[mlx-fortran](https://github.com/hael/mlx-fortran): interface to [MLX](https://github.com/ml-explore/mlx), Apple's array framework for the unified CPU/GPU memory of Apple silicon, built on MLX's C API [mlx-c](https://github.com/ml-explore/mlx-c), by Hans Elmlund

[nerofort](https://github.com/rae-ra/nerofort): implements a convolutional neural network (CNN), by Rares Polenciuc, inspired by the instructions provided in [Python and Machine Learning](https://pythonandml.github.io/dlbook/content/intro.html)

[NetsPredict](https://github.com/vidaurre/NetsPredict): Matlab code by Diego Vidaurre and Steve Smith calling Fortran code for elastic net with squared-error loss. It makes cross-validation predictions with elastic net, taking into account the structure of the data to organise the cross-validation folds (necessary e.g. when the data points are subjects and the subjects are family-related).

[neural-fortran](https://github.com/modern-fortran/neural-fortran): parallel neural net microframework, from modern-fortran

[Neural-nets-in-FORTRAN](https://github.com/WildSmilodon/Neural-nets-in-FORTRAN): neural network implementation by Jure Ravnik. The size, number of hidden layers and activation function type can be selected, and training is done via gradient descent or via genetic optimization.

[Neural Network](https://github.com/anjohan/neuralnetwork): simple, fully connected, dense, deep neural network, implemented in modern Fortran and parallelised using coarrays, by anjohan

[NN_MOD](https://github.com/thchang/NN_MOD): Fortran 2008 Module/Class for training neural network regressors, by thchang

[ParallelForest](https://github.com/bert9bert/ParallelForest): R package implementing random forest classification using parallel computing, built with Fortran and OpenMP in the backend, by bert9bert

[pytorch_from_fortran](https://github.com/ChrisDeGrendele/pytorch_from_fortran): PyTorch neural network called from Fortran, by Chris DeGrendele. A C helper library (built with Python/NumPy C APIs), allows the Fortran code (via iso_c_binding) to directly execute the PyTorch model and exchange numerical data.

[pytorch-fortran](https://github.com/alexeedm/pytorch-fortran): provides Fortran HPC codes with a simple way to use Pytorch deep learning framework, so that Fortran developers can take advantage of rich and optimized Torch ecosystem from within their existing codes.

[qwen3.8-27B](https://github.com/certik/qwen3.8-27B): Qwen3.8-27B (MLX 8-bit) inference: C reference, Fortran (LFortran GPU) and CUDA, by Ondřej Čertík

[rwkv.f90](https://github.com/FortAI-Hub/rwkv.f90): port by Matteo Grella and Marco Nicola of RWKV-LM, an open-source large language model initially developed in Python. RWKV is an RNN with Transformer-level LLM performance, which can also be directly trained like a GPT transformer

[roseNNa](https://github.com/comp-physics/roseNNa): fast, portable, and minimally-intrusive library for neural network inference, by Ajay Bati and Spencer Bryngelson. The library is optimized Fortran and outperforms PyTorch (by a factor between 2 and 5x) for the relatively small neural networks used in physics applications, like CFD.

[Tangent-linear and adjoint test of a neural network (nn_tl_ad)](https://github.com/samhatfield/nn_tl_ad): fully-connected neural network implemented in Fortran, along with its "tangent-linear" and "adjoint" versions (i.e. the Jacobian and transpose of the Jacobian), by Sam Hatfield. It also includes standard tests for the consistency of these.

[TensorFlow Fortran Binding library (TFFB)](https://github.com/flexi-framework/tffb): loads and evaluates Keras models directly from Fortran in a straightforward manner. Associated preprint: [Towards Exascale CFD Simulations Using the Discontinuous Galerkin Solver FLEXI](https://arxiv.org/abs/2306.12891), by Marcel Blind, Min Gao, Daniel Kempf, Patrick Kopper, Marius Kurz, Anna Schwarz, and Andrea Beck, 2023.

[TensorFlow to Fortran (tf2)](https://github.com/ivanZanardi/tf2): enables the integration of TensorFlow models into C++/Fortran projects seamlessly, without the need for TensorFlow installation or compilation, by Ivan Zanardi

[TorchFort](https://github.com/NVIDIA/TorchFort): deep learning training and inference interface from NVIDIA for HPC programs implemented using LibTorch, the C++ backend used by the PyTorch framework. This library can be invoked directly from Fortran or C/C++ programs.

[util](https://github.com/tchlux/util): machine learning, optimization, and data science utilities package, by tchlux. [tlux](https://github.com/tchlux/tlux) has code for nonlinear regression and the ball tree algorithm for nearest neighbors

[wandb-fortran](https://github.com/nedtaylor/wandb-fortran): interface for [Weights & Biases](https://wandb.ai/site/) to enable training metrics logging and sweeps directly in Fortran, by Ned Taylor

## Nonlinear Equations
[dfsaneacc](https://github.com/cran/dfsaneacc): R package with underlying Fortran code implementing the algorithm in [Secant Acceleration of Sequential Residual Methods for Solving Large-Scale Nonlinear Systems of Equations](https://epubs.siam.org/doi/10.1137/20M1388024), by Ernesto G. Birgin and J. M. MartÍnez, SIAM Journal on Numerical Analysis, Vol. 60, Iss. 6 (2022). An implementation by John L. Gardenghi is [here](https://github.com/johngardenghi/dfsaneacc/tree/main/dfsaneacc-in-Fortran).

[ForSolver](https://github.com/gha3mi/forsolver): solves linear and nonlinear equations, by Seyed Ali Ghasemi. For nonlinear equations the available methods are newton, newton-modified, newton-quasi-fd, newton-quasi-fd-modified, newton-quasi-cs, and newton-quasi-cs-modified, where "fd" and "cs" stand for the finite difference and complex step methods.

[hompack](https://github.com/HugoMVale/hompack): package for finding zeros or fixed points of nonlinear systems using globally convergent probability-one homotopy algorithms, by Hugo Vale. It is a modernization of [HOMPACK90](https://github.com/vtopt/hompack90), intended to make the library easier to use and maintain. 

[HOMPACK90](https://github.com/vtopt/hompack90): solves nonlinear systems of equations by homotopy methods. There are subroutines for fixed point, zero finding, and general homotopy curve tracking problems, utilizing both dense and sparse Jacobian matrices, and implementing three different algorithms: ODE-based, normal flow, and augmented Jacobian. Associated paper: [Algorithm 777: HOMPACK90: a suite of Fortran 90 codes for globally convergent homotopy algorithms](https://dl.acm.org/doi/10.1145/279232.279235), by Layne T. Watson et al.

[JFNK-Hookstep](https://github.com/apwillis1/JFNK-Hookstep): Jacobian-Free Newton-Krylov solver with Hookstep-trust-region approach, by Ashley P. Willis. It solves F(x) = 0, where F and x are n-vectors.

[NITSOL](https://github.com/cmacmackin/nitsol): Newton-iterative solution of large-scale nonlinear systems, by Homer F. Walker

[NITSOL2](https://github.com/vadim-z/NITSOL2): version of NITSOL, the inexact Newton-Krylov solver, without common blocks and some extra parameters, such as to set the finite-difference precision, by Vadim Zborovskii

[Nonlinear Equation Solver with Modern Fortran (nlesolver-fortran)](https://github.com/jacobwilliams/nlesolver-fortran): basic Newton-Raphson type nonlinear equation solver for dense systems with m functions of n input variables, by Jacob Williams. Uses LAPACK routines (dgesv or dgels) to solve the linear system.

[polyhomocont](https://github.com/EVADEVacStab/polyhomocont): library for computing all isolated complex solutions of square systems of polynomial equations F(x) = 0, x ∈ Cⁿ, with homotopy continuation, from EVADEVacStab

[pypolsys](https://github.com/nennigb/pypolsys): Python wrapper to [POLSYS_PLP](https://dl.acm.org/doi/abs/10.1145/347837.347885) Fortran 90 package from Layne T. Watson, Steven M. Wise, Andrew J. Sommese, August, 1998. POLSYS_PLP is a solver for N complex coefficients polynomial systems of equations in N unknowns by a probability-one, globally convergent homotopy method.

## Numerical Methods
[afnl](https://github.com/ramos/afnl): Fortran 90 numerical library with modules for numerical types, constants, error handling, integration, optimization, linear algebra, sorting and search, special functions, statistics, polynomials, root-finding, Fourier transforms, and dates and times, by Alberto Ramos

[antia_numerical_methods](https://github.com/Beliavsky/antia_numerical_methods): codes from "Numerical methods for scientists and engineers, 3rd ed." (2012), by H. M. Antia

[arithmetic_geometric_mean_fortran](https://github.com/DSCF-1224/arithmetic_geometric_mean_fortran): library for computing the arithmetic-geometric mean (AGM) of two non-negative floating-point numbers, by DSCF-1224. There are two interfaces:
fast lightweight functions that return only the final AGM value, and type-bound methods with iteration history storage for convergence analysis.

[Burkardt-Fortran-90-codes](https://github.com/Beliavsky/Burkardt-Fortran-90-codes): codes for cluster analysis, combinatorics, computational geometry, eigenvalues, FFTs, graph algorithms, interpolation and approximation, dense and sparse linear algebra, nonlinear equations and nonlinear least squares, uniform and non-uniform random number generation, quasirandom number generation, optimization, probability distributions, numerical integration, root-finding, sorting, special functions, wavelet transforms, and other topics, by John Burkardt. Codes from his older site are [here](https://github.com/Beliavsky/Burkardt-Fortran-90-codes-SC).

[chebpak](https://github.com/saridut/chebpak): routines for Chebyshev polynomials, derivative matrices, and interpolation, by Sarit Dutta

[compare](https://github.com/tcanich/compare): module to aid in comparison of real or complex numbers, by Tom Canich and Magnus Hagdorn. The module specifies a tolerance when making the comparisons to determine equality or inequality.

[Computer Methods for Mathematical Computations](https://github.com/Beliavsky/Computer-Methods-for-Mathematical-Computations): code from the [book](https://www.pdas.com/fmm.html) by Forsythe, Malcolm, and Moler, translated to Fortran 90 by Ralph Carmichael

[DATAPLOT](https://github.com/usnistgov/dataplot): powerful and flexible program for performing scientific, engineering, statistical, mathematical, and graphical analysis, from usnistgov

[ectrans](https://github.com/ecmwf-ifs/ectrans): global spherical harmonics transforms library, extracted from the [IFS](https://www.ecmwf.int/en/forecasts/documentation-and-support/changes-ecmwf-model), by Sam Hatfield et al. It contains both CPU and GPU (Nvidia) code-paths.

[exponential_sum_approximations](https://github.com/Alexey-Kuznetsov-math/exponential_sum_approximations): code associated with paper [Approximating functions on R+ by exponential sums](https://www.sciencedirect.com/science/article/abs/pii/S0377042726003985), by Alexey Kuznetsov and Armin Mohammadioroojeh, Journal of Computational and Applied Mathematics (2026)

[faiNumber-Fortran](https://github.com/kevinhng86/faiNumber-Fortran): fast, flexible, and secure numerical library for Fortran with fast number parsing as one of its features

[Fast Bessel Transform](https://github.com/UCLA-TMD/Ogata): performing fast Bessel transforms of Transverse Momentum Distributions using Ogata quadrature, by John Terry et al.

[fastconv](https://github.com/gronki/fastconv): simple library for 1D and 2D convolutions, by Dominik Gronkiewicz

[fastmath](https://github.com/perazz/fastmath): library for fast, approximate math functions: exp, log, 1/sqrt, by Federico Perini. These functions provide fast, approximate evaluations of the exponential, logarithm and normalization functions in 64-bit precision.

[fast_math](https://github.com/jalvesz/fast_math): collection of functions for fast number crunching, including a fast and precise sum and dot_product for 1D arrays, a reciprocal square root, the logarithm, and trigonometric functions, by jalvesz

[fctables](https://github.com/mfontanaar/fctables): computes FC-Gram tables, by Mauro Fontana and sabian2008, using the MPFUN2020 library for arbitrary precision floating point arithmetic. The algorithm is described in the paper [Fourier continuation method for incompressible fluids with boundaries](https://www.sciencedirect.com/science/article/abs/pii/S0010465520302265?via%3Dihub)

[fgsl](https://github.com/reinh-bader/fgsl): Fortran interface to the GNU Scientific Library, by reinh-bader

[Field Abstract Calculus Type Usable and Aesthetic Library (FACTUAL)](https://github.com/cmacmackin/factual): provides abstract types to represent mathematical fields in Fortran, by Chris MacMackin. These are both scalar and vector fields. It also contains (at present) one concrete implementation of these types, using a pseudo-spectral approach and tracking field values at Chebyshev collocation points.

[findiff](https://github.com/PunchesMalone/findiff): finite differencing code for derivative approximation, by PunchesMalone

[finite_difference](https://github.com/jlr581/finite_difference): package to calculate the finite difference weighting coefficients for arbitrary sets of points, by Jason Roberts. The method uses a self-contained arbitrary precision library and Taylor series acceleration via hyper-dual numbers.

[ForDiff](https://github.com/gha3mi/fordiff): numerical differentiation using the complex step method or finite differences, by Seyed Ali Ghasemi

[forlab](https://github.com/zoziha/forlab): module that provides a lot of functions for scientific computing mostly inspired by Matlab and Python's module NumPy, by zoziha

[forSISL](https://github.com/rweed/forSISL): Modern Fortran interfaces to the [SINTEF Spline Library (SISL)](https://github.com/SINTEF-Geometry/SISL), by Richard Weed

[fortnum](https://github.com/lazy-fortran/fortnum): library special functions, integration, quadrature, FFT, ODE solvers, root finding, interpolation, and random number generation, by Christopher Albert. 

[fortran-approx](https://github.com/suzuyuyuyu/fortran-approx): enables approximate comparisons, defining custom operators such as .aeq., .ane., .alt., .ale., .agt., and .age. that perform comparisons that take the specified tolerance into account, by Yuta Suzuki

[ForTran LIBrary for numerical analysis (FTLIB)](https://github.com/fradevita/FTLIB): some topics covered are numerical integration, root-finding, and fitting polynomials to surfaces, by fradevita

[fortran-numerical-methods](https://github.com/c4rlosr4ul/fortran-numerical-methods): implements methods for solving ordinary differential equations, numerical interpolation, finding roots of equations, and other topics, by Carlos Raúl

[fortranpack](https://github.com/jacobwilliams/fortranpack): numerical and scientific programming package that combines many FPM packages, covering interpolation, optimization, CSV file I/O, directed acyclic graphs, ODEs, machine constants, searching and sorting, JSON files, RNG, nonlinear equations, numerical differentiation, root-finding, plotting, numerical integration, and spline approximation, by Jacob Williams

[fortran-primes](https://github.com/perazz/fortran-primes): library to return the nth prime number, the prime numbers in a range, test if a number is prime, return the nth prime number greater than a specified number, and factor a number into primes, by Federico Perini, based in part on codes by Michal Forisek, David Deley and Primes.jl

[fortran_rationals](https://github.com/willklausler/fortran_rationals): implements rationals number as a numeric type, useful for lossless computations, by Will Klausler. Arithmetic procedures are all pure and elemental.

[fortran_toolkit](https://github.com/borjapetit/fortran_toolkit): modules for statistics, linear algebra, optimization and other topics, by Borja Petit

[ForTrilinos](https://github.com/trilinos/ForTrilinos): provides Fortran interfaces for the following capabilities of the C++ [Trilinos](https://trilinos.github.io/) library: Parameter lists and XML parsers (through Teuchos); Distributed linear algebra object including sparse graphs, sparse matrices, and dense vectors (through Tpetra); Linear solvers and preconditioners (through Stratimikos, Ifpack2, Belos, MueLu); and Eigen solvers (through Anasazi).

[FURY](https://github.com/szaghi/FURY): Fortran Units (environment) for Reliable phYsical math, by Stefano Zaghi

[HDMod](https://github.com/atmmod/HDMod): hyperdual number based calculations, from atmmod

[ieee_class_fortran](https://github.com/DSCF-1224/ieee_class_fortran): additional functions for [ieee_class_type](https://www.ibm.com/docs/en/xl-fortran-linux/16.1.1?topic=constants-ieee-class-type), by DSCF-1224

[knuth-eve-algorithm](https://github.com/ammrat13/knuth-eve-algorithm): implements the preprocessing ("encoder") portion of the Knuth-Eve algorithm, by Ammar Ratnani. The algorithm aims to minimize the number of operations required to evaluate a some fixed polynomial at an arbitrary real number. 

[library](https://github.com/alexander-mead/library): code for array operations, numerical differentiation and integration, mathematical and physical constants, FFTs, interpolation, optimization, ODEs, finding roots, random number generation, sorting, statistics, strings, and other topics, by Alexander Mead

[Library of Numerical Analysis - Moscow State University](https://github.com/VadimAnIsaev/Library-of-Numerical-Analysis-MSU): Translation of subroutines into modern Fortran (Fortran90 or higher) from Fortran 66. Original website: http://num-anal.srcc.msu.ru/lib_na/cat/cat0.htm

[libslam](https://github.com/Space-Systems/libslam): algorithms used for space applications, such as [NEPTUNE](https://github.com/Space-Systems/neptune), by Christopher Kebschull et al. `src/math` has code for interpolation, linear algebra, mathematics, random number generation, sorting, and statistics.

[lookup_table_fortran](https://github.com/jannisteunissen/lookup_table_fortran): module for linear lookup tables, by jannisteunissen. Supports multiple columns and various ways to read values from the table 

[monolis_utils](https://github.com/nqomorita/monolis_utils): utilities for monolithic library of numerical simulation, by Naoki Morita. There are modules for I/O, data processing, algebraic computations, memory allocation and release, MPI, tabular data, bounding boxes, Kd-trees, and hashing.

[Modern Fortran Utilities (ModForUtils)](https://github.com/rweed/ModForUtils): variety of tasks including computing binomial coefficients, factorials, routines for checking for NaN and Infinity floating point exceptions, root finders, random number utils and array sorters, and findloc, by Richard Weed. Future releases will expand on these utilities and add interpolation routines and other utilities.

[NAFPack](https://github.com/Minard-Jules/NAFPack): numerical analysis package, offering a comprehensive set of algorithms for diverse numerical computations, by Jules Minard. These computations include Fast Fourier Transform, linear system solving, and eigenvalue/eigenvector calculations.

[Naval Surface Warfare Center (NSWC) Library of Mathematics Subroutines](https://github.com/Beliavsky/nswc): modernization of NSWC, by Beliavsky. Subroutines are available in the following areas: elementary operations, geometry, special functions, polynomials, vectors, matrices, large dense systems of linear equations, banded matrices, sparse matrices, eigenvalues and eigenvectors, L1 solution of linear equations, least-squares solution of linear equations, optimization, transforms, approximation of functions, curve fitting, surface fitting, manifold fitting, numerical integration, integral equations, ordinary differential equations, partial differential equations, and random number generation.

[Naval Surface Warfare Center (NSWC) Mathematical Library](https://github.com/jacobwilliams/nswc): collection of Fortran 77 routines specializing in numerical mathematics.  Subroutines are available in the following areas: elementary operations, geometry, special functions, polynomials, vectors, matrices, large dense systems of linear equations, banded matrices, sparse matrices, eigenvalues and eigenvectors, L1 solution of linear equations, least-squares solution of linear equations, optimization, transforms, approximation of functions, curve fitting, surface fitting, manifold fitting, numerical integration, integral equations, ordinary differential equations, partial differential equations, and random number generation.

[NCAR-Classic-Libraries-for-Geophysics](https://github.com/NCAR/NCAR-Classic-Libraries-for-Geophysics): **FFTPACK**: A library of fast Fourier transforms; **FISHPACK**: subprograms for solving separable elliptic partial differential equations (PDEs); **FISHPACK 90**: FISHPACK subprograms with a Fortran 90 interface; **MUDPACK**: Multigrid subprograms for solving separable and non-separable elliptic PDEs; and **SPHEREPACK**: A library for modeling geophysical processes

[Numerical_differentiation](https://github.com/theysy/Numerical_differentiation): numerical differentiation performed using the finite difference method, complex step method, or hyper-Dual numbers, by Seongyong Yoon

[NumDiff](https://github.com/jacobwilliams/NumDiff): modern Fortran numerical differentiation library, by Jacob Williams

[numerical-analysis](https://github.com/JeffIrwin/numerical-analysis): exercises from the textbook [Introduction to numerical analysis](https://link.springer.com/book/10.1007/978-0-387-21738-3) by J. Stoer and R. Bulirsch, by Jeff Irwin

[Numeric Library for Modern Fortran (fortran-numeric)](https://github.com/degawa/fortran-numeric): deals with integers (handling integer constants, digits, convert to string with format), reals (handling real constants, convert to string with format), and NaN (handling quiet NaN and positive/negative inf as constants, check whether an array of floating-point numbers has at least one quiet nan, positive/negative inf value), by Tomohiro Degawa

[Numerical-Methods](https://github.com/Manan-Rawat/Numerical-Methods): codes for course in numerical methods, including linear equations, finding roots, eigenvalue problems, interpolation and approximation, numerical integration and differentiation, random numbers, and Monte Carlo, by Manan Rawat and H. M. Antia. Codes from Antia's book are [here](https://www.tifr.res.in/~antia/nmse3.html) and archived [here](https://github.com/Beliavsky/antia_numerical_methods).

[Numerical_utilities](https://github.com/osada-yum/Numerical_utilities): Kahan algorithms for the sum, variance, and covariance, using MPI, by osada-yum

[Numeric Modern Fortran (numfor)](https://github.com/numericfor/numfor): has submodules <b>Utils</b> with basic, non-specific, functionality used in many scientific programs, <b>Array_utils</b> with basic functionality to work with arrays, including generation of grids, search of elements and sorting, <b>Interpolate</b> with routines to perform interpolation, fitting of data, and some work on polynomials, and <b>Integrate</b> with routines to perform integration of real and complex functions, and of sampled data.

[NumFort](https://github.com/AnthonyKalaitzis/NumFort): numerical library for FORTRAN that includes quadpack, lapack, PLplot and Matplotlib source code, by Anthony Kalaitzis and Curtis Abell. It enables the use of handy mathematical macros such as linspace.

[numfort](https://github.com/richardfoltyn/numfort): library implementing a subset of NumPy and SciPy, by Richard Foltyn. Has modules for creating grids, numerical integration, interpolation, optimization, finding roots, and regression.

[NumLib](https://github.com/ebrooker/NumLib): Numerical Library: Demonstration of various numerical methods/recipes, by ebrooker

[NumericalHUB](https://github.com/jahrWork/NumericalHUB): set of modern Fortran numerical libraries covering: zeroes of Systems of Equations, Lagrange Interpolation, Finite Differences, Cauchy Problems, Boundary Value Problems, and Initial Boundary Value Problems, associated with book [How to learn Applied Mathematics through modern FORTRAN](https://www.amazon.com/Applied-Mathematics-through-modern-FORTRAN/dp/B0851LN6HT) 

[Numerical_Methods](https://github.com/Dario-Maglio/Numerical_Methods): numerical methods with specific applications to classical, statistical and quantum physics, including root-finding, minimization and integration, diagonalizing NxN matrices, methods for ordinary, stochastic and partial differential equations, Monte Carlo simulations and pseudo-random number generators, and path integral and quantum systems simulations, by Dario Maglio

[Numerical_Methods](https://github.com/brito-leonardo/Numerical_Methods): useful numerical methods applied to simple problems, which are a starting point to solving physical problems, implemented in Fortran 90 and Python 3, by brito-leonardo

[Numerical methods in Fortran](https://github.com/planelles20/numerical-methods-fortran): solving linear, nonlinear equations, integral, ordinary differential equations, ... using numerical methods in Fortran, by Carlos Planelles Alemany 

[Numerical methods in Fortran](https://github.com/mrtkp9993/Numerical-Methods-in-Fortran): numerical analysis and statistics algorithms, by Murat Koptur

[NVIDIA Performance Libraries Samples (NVPLSamples)](https://github.com/NVIDIA/NVPLSamples): collection of high performance mathematical libraries optimized for the NVIDIA Grace Armv9.0-A Neoverse-V2 architecture. These CPU-only libraries have no dependencies on CUDA or CTK, and are drop in replacements for standard C and Fortran mathematical APIs allowing HPC applications to achieve maximum performance on the Grace platform.

[OEIS-Search-GCD-reduced](https://github.com/HugoPfoertner/OEIS-Search-GCD-reduced): extended search in the On-Line Encyclopedia of Integer Sequences (OEIS) with GCD reduction and data variants, by Hugo Pfoertner

[Pade_approximants](https://github.com/JohanSchott/Pade_approximants): perform analytical continuation using Pade approximants, in Python and Fortran, by Johan Schott. Also [NNLS_NNT_MEM](https://github.com/JohanSchott/NNLS_NNT_MEM), which does analytical continuations using non-negative least squares, non-negative Tikhonov, or the maximum entropy method

[polylogarithm](https://github.com/Expander/polylogarithm): C, C++ and Fortran implementations of various polylogarithms, including the real and complex dilogarithm, trilogarithm, and standard Clausen functions, by Alexander Voigt. The implementations have been fully tested against the literature and many other implementations and are highly optimized for fast numerical evaluation.

[Precision, Compression, and Stochasticity (PCS)](https://github.com/MartinKarp/pcs): library to enable experimentation with different floating point formats, compression, and introducing randomness/stochasticity in codes based on C++ and Fortran, by Martin Karp and Timofey Mukha. An associated paper is [CPFloat: A C Library for Simulating Low-precision Arithmetic](https://dl.acm.org/doi/10.1145/3585515), by Massimiliano Fasi and Mantas Mikaitis,  
ACM Trans. Math. Softw. (2023).

[rational_number](https://github.com/art-rasa/rational_number): procedures for rational numbers, such as arithmetic operations, conversion to and from real variables, and conversion to a string, by art-rasa

[rgsafemath](https://github.com/OmniPotentRPC/rgsafemath): interface to a Rust numerical library providing compensated and reproducible summation and dot products, error-bounded matrix multiplication using the Ozaki scheme, and accurate elementary and special functions, by Rohit Goswami

[rpn-calc-fortran](https://github.com/scivision/rpn-calc-fortran): Fortran 2018 Reverse Polish Notation (RPN) calculator from scivision. Over 100 functions not in standard Fortran

[SciFort](https://github.com/Beliavsky/scifort): almost all algorithms of SciPy, by Beliavsky. It provides probability distributions, special functions, statistical methods, and numerical tools for integration, interpolation, optimization, linear algebra, and signals.

[SciFortran](https://github.com/QcmPlab/SciFortran): A library of fortran modules and routines for scientific calculations (*in a way* just like scipy for python), from QcmPlab

[SciJit](https://github.com/Shmuel-Gilbaum/SciJit): SciPy-equivalent numerical routines callable from inside numba @njit code, backed by the same Fortran packs SciPy wraps, by Shmuel Gilbaum. It includes FITPACK splines, MINPACK/L-BFGS-B/SLSQP/PRIMA optimization, and QUADPACK/ODEPACK integration. 

[SLATEC](https://github.com/MehdiChinoune/SLATEC): comprehensive software library containing over 1400 general purpose mathematical and statistical routines, translated to modern Fortran by Mehdi Chinoune

[SLATEC](https://github.com/Zaneham/SLATEC): modernization of the SLATEC Common Mathematical Library, by Zane Hambly

[Tensor Toolbox for Modern Fortran (ttb)](https://github.com/adtzlr/ttb)

[ToolboxFortran](https://github.com/aledinola/ToolboxFortran): code to replicate basic Matlab functions, sort, interpolate, optimize, find roots, and perform other numerical tasks, by Alessandro Di Nola. Also code to read and write multidimensional arrays.

[VecFor](https://github.com/szaghi/VecFor): Object-Oriented designed API for handling vectors in a (3D) three dimensional frame of reference, by szaghi and pdebuyl. It exposes (among others) the object Vector that posses a far complete set of overloaded operators for performing vectorial calculus algebra.

[Warton Legacy](https://github.com/daoudclarke/wartonlegacy): RSA code scrambling and unscrambling, code generating via robust prime construction, code breaking and secret sharing, by Robert Warton. Routines in number theory and algebraic numbers exist both within programs and separately.

## Numerical Integration (Quadrature)
[amiller-quadrature](https://github.com/Beliavsky/amiller-quadrature): Hermite and half-Hermite Gaussian quadrature routines by Alan Miller, packaged by Beliavsky

[dcuhre](https://github.com/Zaneham/dcuhre): multidimensional adaptive integration, TOMS Algorithm 698 by Berntsen et al., modernized by Zane Hambly

[F90-Extrapolation-Integration](https://github.com/irukoa/F90-Extrapolation-Integration): implements the Richardson extrapolation method on 1-, 2- and 3-dimensional scalar or vector integrals, by Álvaro R. Puente-Uriona. It specializes in providing an adaptive method, based on extrapolation over the trapezium method, to obtain increasingly accurate values for, depending only on the number of sample points in which the integrand is evaluated. A related project is [Extrapolation_Integration](https://github.com/irukoa/Extrapolation_Integration).

[FORbID](https://github.com/giacrossi/FORbID): object-oriented Fortran 2008 library for numerical integration of definite integrals, by Giacomo Rossi and Stefano Zaghi

[GaussJacobiQuad](https://github.com/HaoZeke/GaussJacobiQuad): routines for the Gauss-Jacobi Quadrature, by Rohit Goswami and Ondřej Čertík

[GGQ](https://github.com/JamesCBremerJr/GGQ): package for constructing generalized Chebyshev and generalized Gaussian quadrature rules for collections of univariate and bivariate functions, by James Bremer

[INTEGRAL](https://github.com/jchristopherson/integral): routines for the integration of functions of various types, by jchristopherson. Additionally, the INTEGRAL library provides routines for the integration of systems of ordinary differential equations (ODEs).

[IntegralALL](https://github.com/neutrinomuon/IntegralALL): integrate arrays and functions numerically using Gauss-Legendre Quadrature, Simpson's rule, the trapezoidal rule, and other methods, by Jean Gomes. The Python package pyintegralall calls the Fortran code. 

[integrate_fortran](https://github.com/Euler-37/integrate_fortran): Gauss-Legendre quadrature for 1D and multidimensional integrals, by Euler-37

[Legendre-Gauss-Lobatto-Quadrature](https://github.com/SpirosZafeiris/Legendre-Gauss-Lobatto-Quadrature): module that calculates the Legendre-Gauss-Lobatto Quadrature as well as a useful set of functions for the Jacobi polynomials, by SpirosZafeiris

[kronrod](https://github.com/jacobwilliams/kronrod): generates [Gauss-Kronrod](https://en.wikipedia.org/wiki/Gauss%E2%80%93Kronrod_quadrature_formula) coefficients, by Jacob Williams

[modern quadpack](https://github.com/nshaffer/modern_quadpack): provides QUADPACK as a module with explicit interfaces to the user-level routines and names for magic constants, by nshaffer

[orthpol](https://github.com/ivan-pi/orthpol): generate orthogonal polynomials and Gauss-type quadrature rules, by ivan-pi

[Quadpack2](https://github.com/jacobwilliams/quadpack): update by Jacob Williams and Sebastian Ehlert of QUADPACK, a FORTRAN subroutine package for the numerical computation of definite one-dimensional integrals

[quadrature-fortran](https://github.com/jacobwilliams/quadrature-fortran): adaptive Gaussian quadrature with modern Fortran, by jacobwilliams

[stroud_quad](https://github.com/ivan-pi/stroud_quad): routines from the book "Gaussian Quadrature Formulas" by Stroud & Secrest (1966), updated by ivan-pi

[triasymq](https://github.com/zgimbutas/triasymq): high-order quadratures for triangles, squares, cubes, and tetrahedra, by zgimbutas

## Ordinary Differential Equations
[AUTO](https://github.com/auto-07p/auto-07p): software for continuation and bifurcation problems in ordinary differential equations originally written in 1980 and widely used in the dynamical systems community

[dae4py](https://github.com/JonasBreuling/dae4py): Python wrappers by Jonas Breuling for the daskr, daspk, dassl, pside, and radau Fortran codes

[daskr](https://github.com/davidpfister/daskr): differential-algebraic system solver with rootfinding, by P. N. Brown et al. It includes options for both direct and iterative (Krylov) methods for the solution of the linear systems arising at each (implicit) time step.

[daskr](https://github.com/HugoMVale/daskr): modernized version of DASKR, a differential-algebraic system solver with root-finding, by HugoMVale

[ddeabm](https://github.com/jacobwilliams/ddeabm): modern object-oriented Fortran implementation of the DDEABM Adams-Bashforth-Moulton ODE solver, by Jacob Williams and web-flow

[dde_solver](https://github.com/WarrenWeckesser/dde_solver): update by Warren Weckesser of Shampine and Thompson's DDE_SOLVER, a Fortran library for delay differential equations

[diffeq](https://github.com/jchristopherson/diffeq): library providing an object-oriented approach to solving ordinary differential equations, by Jason Christopherson. Available ODE solvers are 4th Order Runge-Kutta and Adams-Bashforth-Moulton (fixed step) and Dormand-Prince Runge-Kutta 5th/4th Order
and Bogacki-Shampine Runge-Kutta 3rd/2nd Order (variable step).

[divalib](https://github.com/jacobwilliams/divalib): DIVA, the variable order Adams method ODE solver by Fred T. Krogh, modernized by Jacob Williams. It is an efficient, full-featured solver for non-stiff ordinary differential equations.

[dop853](https://github.com/jacobwilliams/dop853): modern Fortran (2003/2008) implementation of Hairer's DOP853 ODE solver, by Jacob Williams. The original FORTRAN 77 code has been extensively refactored, and is now object-oriented and thread-safe, with an easy-to-use class interface. DOP853 is an explicit Runge-Kutta method of order 8(5,3) due to Dormand & Prince (with stepsize control and dense output).

[dvode](https://github.com/jacobwilliams/dvode): Modern Fortran Edition of the [DVODE](https://computing.llnl.gov/projects/odepack) ODE Solver, by Jacob Williams

[easydop853](https://github.com/GasinAn/easydop853): modern implementation of Hairer's DOP853 ODE solver by Jiachen An, simplifying that of Jacob Williams. A much-easier-to-use subroutine interface has been created by using the original easy-to-use class interface, however, for simplicity, users can only set the ODE and the initial condition, and cannot set other parameters, such as error tolerance parameters, which can be set by using the original implementation.

[FATODE](https://github.com/ComputationalScienceLaboratory/FATODE): set of integrators to solve ordinary differential system y'=f(t,y) with capabilities of direct and adjoint sensitivity analysis, from ComputationalScienceLaboratory

[Fortran Library for numerical INTegration of differential equations (FLINT)](https://github.com/princemahajan/FLINT): modern object-oriented fortran library that provides four adaptive step-size explicit Runge-Kutta (ERK) methods of order 5, 6, 8, and 9 along with dense-output and multiple event-detection support for each of the methods, by Bharat Mahajan. The code is written such that any other ERK method can be implemented by including its coefficients with minimum changes required in the code. 

[FORTRAN-ODE-Toolbox](https://github.com/bryand4140/FORTRAN-ODE-Toolbox): codes for solving linear and non-linear ordinary differential equations using the RK4, RK4 adaptive, and Dormand-Prince RK5 adaptive step methods, by Bryan Durham

[fortran-xtfc](https://github.com/neuralXray/fortran-xtfc): Extreme Theory of Functional Connections (X-TFC) algorithm to solve ordinary differential equations (ODEs) as initial value problems, applied to Robertson's problem in chemical kinetics, by neuralXray

[fvode](https://github.com/jacobwilliams/fvode): translation of the CVODE ODE integrator from SUNDIALS v7.9.0, by Jacob Williams. CVODE is a solver for stiff and nonstiff ordinary differential equation (ODE) systems (initial value problem) given in explicit form.

[generic_rk](https://github.com/cbcoutinho/generic_rk): modularize solvers for ordinary differential equations (ODEs) in Fortran, by cbcoutinho

[Hairer-Wanner solvers for stiff ODE problems (hwode)](https://github.com/cpmech/hwode): code from the books Hairer, Norsett and Wanner (1993): [Solving Ordinary Differential Equations. Nonstiff Problems. 2nd edition](https://link.springer.com/book/10.1007/978-3-540-78862-1). Springer Series in Comput. Math. and Hairer and Wanner (1996): [Solving Ordinary Differential Equations. Stiff and Differential-Algebraic Problems. 2nd edition](https://link.springer.com/book/10.1007/978-3-642-05221-7). Springer Series in Comput. Math.

[n-dimensional-scalar](https://github.com/murdock-aubry/n-dimensional-scalar): computes a basis of the solution space of n^th order scalar equations, time-independent of the magnitude and complexity of the coefficient functions, associated with preprint [The Levin approach to the numerical calculation of phase functions](https://arxiv.org/abs/2308.03288) (2023), by Murdock Aubry and James Bremer

[odeint](https://github.com/thomasbiekoetter/odeint): library for integrating ordinary differential equations (ODEs), by Thomas Biekötter. Provides fixed-step Euler and fourth-order Runge-Kutta (RK4) integrators, plus an adaptive Cash-Karp Runge-Kutta method (RK45) with automatic step-size control, all behind a uniform interface.

[ODEPACK](https://github.com/jacobwilliams/odepack): collection of solvers for the initial value problem for ordinary differential equation systems

[ODEPACK](https://github.com/cfinch/odepack): re-packaging of the ODEPACK differential equation library, with improved HTML documentation, by cfinch

[odepack](https://github.com/Nicholaswogan/odepack): Modern Fortran interface by Nick Wogan for the LSODA and LSODAR routines in ODEPACK, which is for solving ordinary differential equation initial value problems. This repository contains a modified version of ODEPACK which is threadsafe.

[ode-solvers-fortran](https://github.com/Gio137/ode-solvers-fortran): one-step methods for the scalar initial-value problem in Fortran 2018, by Giovanni Baccarin. Explicit Euler, implicit Euler, Crank-Nicolson, Heun, and classical Runge-Kutta 4 share one interface and are checked against exact solutions for order and stiff stability.

[Parareal-Lorenz](https://github.com/KyFaxTeam/Parareal-Lorenz): implements both sequential RK4 and parallel Parareal solvers to efficiently simulate four dynamic regimes (non-walker, regular walker, chaotic walker, oscillations), from KyFaxTeam

[RKAdaptiveMethods](https://github.com/kayejlli/RKAdaptiveMethods): implements adaptive Runge-Kutta methods rk54Sharp, rk54Dormand, rk65Dormand, rk87Dormand, rk87EnrightVerner, rk108Feagin, rk109Legendre, rk1210Feagin, rk1211Peter, rk1412Long, and rk1412Feagin and tests them on the Pleiades problem, a 7 body 2-dimensional gravitational system, by kayejlli. Can be called by Python via f2py or by a Fortran main program.

[rksuite](https://github.com/jacobwilliams/rksuite): Runge-Kutta methods for the numerical solution of the initial value problem for a first order system of ordinary differential equations

[rkf45](https://github.com/zoziha/rkf45): Fehlberg fourth-fifth order Runge-Kutta method, adapted by zoziha from the code at Netlib

[rklib](https://github.com/jacobwilliams/rklib): Fixed and variable-step Runge-Kutta solvers in Modern Fortran, by Jacob Williams

[Stage-wise Evolution Library for Accelerators and HPC (SELAH)](https://github.com/szaghi/SELAH): time-evolution operators for block-structured field solvers, by Stefano Zaghi and Giacomo Rossi. Successor of [FOODIE](https://github.com/szaghi/FOODIE): verified scheme tableaux, bandwidth-bound kernels over the caller's arrays, and a stepper the caller drives one stage at a time, with no dynamic dispatch where the cells are swept.

[stiff3](https://github.com/ivan-pi/stiff3): subprogram for solving stiff autonomous systems of ordinary differential equations (ODE's) using a semi-implicit Runge-Kutta method with three steps (SIRK3), by Ivan Pribec and Sebastian Ehlert. The stiff3 source code was originally published in the following book: Villadsen, J., & Michelsen, M. L. (1978). [Solution of differential equation models by polynomial approximation](http://www.gbv.de/dms/ilmenau/toc/011270667.PDF). Prentice-Hall, Inc.

[sundials_cuda_fortran](https://github.com/VictoriaGuenter/sundials_cuda_fortran): interfaces for the NVector and Magma Dense SUNMatrix for [Sundials](https://github.com/LLNL/sundials), by Victoria Guenter. An associated talk is [GPU Acceleration of the SUMMA-SUNDIALS Land Model](https://agu.confex.com/agu/agu24/meetingapp.cgi/Paper/1659173).

[SymplecF](https://github.com/tmfss/SymplecF): library of symplectic integrators for separable and non-separable Hamiltonian flows, by Timóteo Fassoni. Implements structure-preserving integration schemes whose discrete flow maps satisfy the symplectic condition $$ M^T J M = J $$ obeying Liouville's theorem and bounding energy errors to small, non-drifting oscillations around a modified (shadow) Hamiltonian.

[twopnt](https://github.com/perazz/twopnt): modern Fortran translation by Federico Perini of the [TWOPNT](https://citeseerx.ist.psu.edu/document?repid=rep1&type=pdf&doi=dcf780dafc70adedeff9a9348d5e5e2225031326) program for boundary value problems

## Optimization
[Clustering via Nonsmooth Optimization](https://github.com/SnTa2019/Clustering-via-Nonsmooth-Optimization):  codes of optimization based clustering algorithms described in the book [Partitional Clustering via Nonsmooth Optimization](http://napsu.karmitsa.fi/) by Adil M. Bagirov, Napsu Karmitsa and Sona Taheri, Springer, 2020.

[conmax](https://github.com/jacobwilliams/conmax): general nonlinearly constrained function minimization, by Edwin H. Kaufman, Jr. et al., updated by Jacob Williams

[conmin](https://github.com/jacobwilliams/conmin): subroutine for the solution of linear or nonlinear constrained optimization problems, by G. N. Vanderplaats, updated by Jacob Williams

[CUTEst](https://github.com/ralna/CUTEst): Constrained and Unconstrained Testing Environment with safe threads for optimization software

[daqp-fortran](https://github.com/jacobwilliams/daqp-fortran): port of [DAQP](https://github.com/darnstrom/daqp), the dual active-set solver for dense convex quadratic programs by Daniel Arnström, with an object-oriented interface, by Jacob Williams. It is suitable for small and medium dense QPs (up to a few hundred variables) where the Hessian is factored once per QP, and the working set's factorization is updated, not recomputed, at each iteration and for sequences of similar QPs (model predictive control, SQP) where new data can be given without refactoring, and each solve starts from the previous working set.

[DFL](https://github.com/DerivativeFreeLibrary/DFL): Derivative-Free Linesearch algorithm for mixed-integer black-box problems by Giampaolo Liuzzi et al. Also [DDFSA](https://github.com/DerivativeFreeLibrary/DDFSA), a derivative-free simulated annealing global optimizer for bound constrained global optimization problems, [ACRS](https://github.com/DerivativeFreeLibrary/ACRS), A Controlled Random Search algorithm for bound constrained global optimization, [DIRDFN](https://github.com/DerivativeFreeLibrary/DIRDFN), derivative-free optimizer for constrained global nonlinear programming, [DIRMIN](https://github.com/DerivativeFreeLibrary/DIRMIN), A [DIRECT-based approach](https://link.springer.com/article/10.1007/s10898-020-00952-6) exploiting local minimizations for the solution of large-scale global optimization problems, [MODIR](https://github.com/DerivativeFreeLibrary/MODIR), derivative-free optimizer for inequality constrained multiobjective global optimization problems, [SDMINMAX](https://github.com/DerivativeFreeLibrary/SDMINMAX), Derivative-Free Algorithm for Linearly Constrained Finite Minimax Problems, [TESTGO](https://github.com/DerivativeFreeLibrary/TESTGO) which has bound constrained problems for global optimization, and [TESTMO](https://github.com/DerivativeFreeLibrary/TESTMO) which has multi-objective test problems

[dfo](https://github.com/jacobwilliams/dfo): package for solving general nonlinear optimization problems that have the following characteristics: they are relatively small scale (less than 100 variables) and their objective function is relatively expensive to compute and derivatives of such functions are not available, from COIN-OR

[differential-evolution_f95](https://github.com/ian-mmm/differential-evolution_f95): basic differential evolution optimization algorithm, by Ian Morrall

[Differential Evolution Parallel Program (DEPP)](https://github.com/gbertoldo/DEPP): designed to solve non-linear optimization problems of real-valued functions (objective functions) constrained to boxed domains, by gbertoldo. Additionally, this software is gradient-free, it is not code-invasive, i.e., objective function is treated as a "black-box", it is tolerant to failures, to poor precision calculated or noisy objective functions, it uses parallelization, that is particularly useful for handling computationally expensive objective functions, and it allows a Response Surface Methodology-Differential Evolution hybridization for convergence acceleration.

[Diver](https://github.com/diveropt/Diver): fast parameter sampler and optimiser based on differential evolution, by Pat Scott et al.

[DualSimplex](https://github.com/thchang/DualSimplex) Fortran 90 module for solving linear programs of the form max c^T x s.t. A x <= b where, c is a cost vector and A x <= b is a system of linear inequality constraints, by Tyler Chang

[EMSOL](https://github.com/ERGO-Code/EMSOL): primal simplex linear programming solver

[evortran](https://gitlab.com/thomas.biekoetter/evortran): library designed to implement genetic algorithms for optimization problems, by Thomas Biekötter. With evortran, users can quickly apply genetic algorithms to a wide
range of problems, from parameter optimization to complex search tasks, parameter scans or parameter reconstruction from nosiy data, all within a high-performance environment.

[fast_critical_line_algorithm](https://github.com/afniedermayer/fast_critical_line_algorithm): fast implementation of Markowitz's Critical Line Algorithm with bindings in Matlab and Python, by Andras Niedermayer

[ForTimize](https://github.com/fedebenelli/ForTimize): aims to standarize the way to call optimization functions to ease the process of selecting algorithms to optimize problems, by Federico E. Benelli. The gradient descent and Nelder-Mead algorithms are implemented.

[fortopt](https://github.com/lazy-fortran/fortopt): differentiable optimization algorithms, by Christopher Albert. Adam, AdamW, Adagrad, dense BFGS, bound-constrained L-BFGS-B, Levenberg-Marquardt, Gauss-Newton, a trust-region Newton–Krylov method and Newton-MR are implemented. 

[Fortran Differential Evolution (FDE)](https://github.com/jklebes/fDE): differential evolution and other parallel samplers, by Jason Klebes, using the algorithm from the paper [Differential Evolution Markov Chain with snooker updater and fewer chains](https://link.springer.com/article/10.1007/s11222-008-9104-9), by Cajo J. F. ter Braak and Jasper A. Vrugt, Statistics and Computing (2008)

[Fortran-Grid-Search](https://github.com/JonBMay/Fortran-Grid-Search): simple serial grid search algorithm, by JonBMay

[FilterSD](https://github.com/jacobwilliams/FilterSD): Fortran 77 subroutines for solving nonlinear programming problems and linearly constrained problems in continuous optimization

[fmin](https://github.com/jacobwilliams/fmin): derivative-free 1D function minimizer in modern Fortran, by Jacob Williams

[fOptimize](https://github.com/volpatto/fOptimize): 1-D optimization methods of Bisection, Golden Ratio, Newton, and Secant, and N-D methods of Gradient (Cauchy), Newton, Self-scaling Davidon--Fletcher--Powell (DFP), Self-scaling Broyden--Fletcher--Goldfarb--Shanno (BFGS), Self-scaling Broyden family (DFP+BFGS), Box Method (Direct coordinate search), and Hooke & Jeeves, by Diego Volpatto

[FortranFilterSLP](https://github.com/ERGO-Code/FortranFilterSLP): for a particular class of non-convex nonlinear programming problems, this implementation of FilterSLP by jajhall uses sequential linear programming to find a (local) optimal solution.

[gadfit](https://github.com/raullaasner/gadfit): global nonlinear curve fitting, based on a modified Levenberg-Marquardt algorithm, by Raul Laasner. Global fitting refers to fitting many datasets simultaneously with some parameters shared among the datasets. The fitting procedure is very fast and accurate thanks to the use of automatic differentiation.

[GALAHAD](https://github.com/ralna/GALAHAD): library of modern Fortran modules for nonlinear optimization

[Genetic Algorithm Library (ga_lib)](https://github.com/dacarnazzola/ga_lib): genetic algorithm solver, by dacarnazzola

[Generalized PROgram for OPTimization (GPROPT)](https://github.com/iarlopes/GPROPT): generic tool to minimize a user-defined objective function, by Igor A. R. Lopes. Several classical methods are implemented along with a genetic algorithm.

[hyperBOB](https://github.com/maxEntropyProd/hyperBOB): Optimization using MPI parallel Latin hypercube sampling and BOBYQA, by maxEntropyProd

[Jlp22](https://github.com/juhalappi/Jlp22): software for mathematical and statistical computations, with special reference to linear programming in forestry, by Juha Lappi

[lbfgs](https://github.com/jmbr/lbfgs): L-BFGS Software for Large-scale Unconstrained Optimization by Jorge Nocedal

[lbfgsb](https://github.com/jacobwilliams/lbfgsb): limited memory code for solving bound constrained optimization problems, by Jorge Nocedal and Jose Luis Morales 

[L-BFGS-B](https://github.com/jonathanschilling/L-BFGS-B): limited-memory quasi-Newton code for bound-constrained optimization, i.e., for problems where the only constraints are of the form l <= x <= u. It is intended for problems in which information on the Hessian matrix is difficult to obtain, or for large dense problems.

[L-BFGS-B](https://github.com/scivision/L-BFGS-B): code for L-BFGS-B, modernized by scivision

[L-BFGS-B-NS](https://github.com/wilmerhenao/L-BFGS-B-NS): code for thesis by Wilmer Henao, [An L-BFGS-B-NS optimizer for non-smooth functions](https://cs.nyu.edu/~overton/mstheses/henao/msthesis.pdf)

[L-BFGS-B_wrapper_f90](https://github.com/snljty/L-BFGS-B_wrapper_f90): Fortran 90 wrapper of L-BFGS-B local minimization routine, by Mingda Zhang

[lcmin](https://github.com/johngardenghi/lcmin): code by John L. Gardenghi associated with the paper [On the solution of linearly constrained optimization problems by means of barrier algorithms](https://link.springer.com/article/10.1007/s11750-020-00559-w), The Operations Research journal (2021). Also [ar4](https://github.com/johngardenghi/ar4) associated with the paper [On the use of third-order models with fourth-order regularization for unconstrained optimization](https://link.springer.com/article/10.1007/s11590-019-01395-z), Optimization Letters (2020), [mgh](https://github.com/johngardenghi/mgh), updated (from [Moré et al.](https://dl.acm.org/doi/pdf/10.1145/355934.355936)) Fortran routines for testing unconstrained optimization software with derivatives up to third-order, and [bglcovering](https://github.com/johngardenghi/bglcovering) associated with the paper "Asymptotic bounds on the optimal radius when covering a set with minimum radius identical balls", Mathematics of Operations Research (2024).

[libdlfind](https://github.com/digital-chemistry-laboratory/libdlfind): C-API and Python interface to the [DL-FIND](https://chemshell.org/dl-find/) geometry optimization library. It is mainly intended for use in high-level libraries as an optimization backend.

[libdogleg-f](https://github.com/ivan-pi/libdogleg-f): Fortran bindings to libdogleg - a large-scale nonlinear least-squares optimization library, by Ivan Pribec. Currently only the dense optimizer calls are supported.

[libga](https://github.com/ramos/libga): genetic algorithm optimisation library by Alberto Ramos

[LightConvex](https://github.com/loiseaujc/LightConvex): convex programming solvers that provide an easy-to-use API for solving both dense and sparse convex programs, by Jean-Christophe Loiseau

[limSolve](https://cran.r-project.org/web/packages/limSolve/index.html): R package with Fortran code for finding the minima of linear or quadratic functions subject to linear equality and inequality constraints, by Karline Soetaert et al.

[linprog](https://github.com/loiseaujc/linprog): simplex solver for linear programming, by Jean-Christophe Loiseau

[LMBM](https://github.com/wilmerhenao/LMBM): Limited Memory Bundle Method for general, possible nonconvex, nonsmooth (nondifferentiable) large-scale minimization, by Napsu Karmitsa. Her [site](http://napsu.karmitsa.fi/) has other codes for nonsmooth optimization, clustering, regression, and imputation

[Method of Moving Asymptotes (MMA-in-Fortran)](https://github.com/jeffreyguevaracorzo/MMA-in-Fortran): subroutines by Jeffrey Guevara-Corzo that are adaptations/translations of Matlab code associated with the paper [A class of globally convergent optimization methods based on conservative convex separable approximations](https://epubs.siam.org/doi/abs/10.1137/S1052623499362822?download=true&journalCode=sjope8), by Krister Svanberg, SIAM Journal of Optimization (2002)

[MJDP_software](https://github.com/ralna/MJDP_software): Fortran 77 optimization codes by M. J. D. Powell -- bobyqa, cobyla, lincoa, newuoa, tolmin, and uobyqa. The modernized reference implementation is [PRIMA](https://github.com/libprima/prima).

[Minimization](https://github.com/BramvandePut/Minimization): numerical minimization of n-dimensional mathematical functions, by BramvandePut

[minimize](https://github.com/ryokbys/minimize): minimization routines such as steepest descent, conjugate gradient, and quasi-Newton methods with line search method such as quadratic interpolation and golden section, by ryokbys

[Minpack](https://github.com/certik/minpack): library for solving nonlinear equations and nonlinear least squares problems, with CMake makefiles and examples by certik et al.

[Minpack](https://github.com/jacobwilliams/minpack): modernization of the original Fortran 77 code, by Jacob Williams

[minuit](https://github.com/ramos/minuit): Fortran 77 library for function minimization and error Analysis by F. James

[mknapsack](https://github.com/jmyrberg/mknapsack): algorithms for solving knapsack problems with Python, calling Fortran code from the book [Knapsack problems: algorithms and computer implementations](https://dl.acm.org/doi/book/10.5555/98124) (1990), by Silvano Martello and Paolo Toth

[nlopt-f](https://github.com/awvwgk/nlopt-wrap): Fortran bindings for the NLopt library, by awvwgk. While the NLopt library supports Fortran by using implicit interface calling conventions, those are not type-safe. 

[nonlin](https://github.com/jchristopherson/nonlin): solves systems of nonlinear equations, by jchristopherson

[nonlinear-optimization-algorithms-multilang](https://github.com/rgolubtsov/nonlinear-optimization-algorithms-multilang): unconstrained minimization algorithms (Hooke-Jeeves and Nelder Mead) in Fortran and other languages, by Radislav Golubtsov

[Open source Fortran Simulated Annealing Module (OpenFSAM)](https://github.com/nfherrin/OpenFSAM): module that can be generally assigned to solve a simulated annealing optimization problem, by Nicholas Herring. A user can easily add this module to any existing modern Fortran program since the module is self contained and sufficiently abstracted.

[optgra](https://github.com/jacobwilliams/optgra): optimization algorithm specifically designed for near-linear constrained problems, which commonly occur in trajectory optimization, developed and implemented by Johannes Schoenmaekers, and modernized by Jacob Williams

[OptimusPrime](https://github.com/RWatson54/OptimusPrime): population-based optimisation schema, with modules for Evolutionary Strategy optimisation, genetic algorithm optimisation, and simulated annealing, by Rob Watson

[osqp-fortran](https://github.com/osqp/osqp-fortran): Fortran wrapper for OSQP: the Operator Splitting QP Solver

[Particle Swarm Optimization (PSO) code in Fortran 95](https://github.com/zaman13/Particle-Swarm-Optimization-Fortran-95): general code that can be used with any fitness function, by Mohammad Asif Zaman

[pikaia](https://github.com/jacobwilliams/pikaia): Modern Fortran Edition of the Pikaia Genetic Algorithm by Jacob Williams

[PDFO](https://github.com/pdfo/pdfo): Powell's Derivative-Free Optimization solvers is a cross-platform package by Zhang Zaikun and Tom M. Ragonneau,
providing interfaces for using the late M. J. D. Powell's derivative-free optimization solvers, including UOBYQA, NEWUOA, BOBYQA, LINCOA, and COBYLA.

[PRIMA](https://github.com/libprima/prima): Reference Implementation for Powell's methods with Modernization and Amelioration, by Zhang Zaikun. PRIMA provides a modern-Fortran implementation of Powell's derivative-free optimization methods, namely COBYLA, UOBYQA, NEWUOA, BOBYQA, and LINCOA.

[PowellOpt](https://github.com/jacobwilliams/PowellOpt): collection of derivative-free optimization algorithms by M.J.D. Powell. 

[psqp](https://github.com/jacobwilliams/psqp): sequential quadratic programming algorithm, with simple bounds on variables and general nonlinear constraints, by Ladislav Luksan, modernized by Jacob Williams. Other optimization codes are at Luksan's [site](https://www.cs.cas.cz/~luksan/subroutines.html).

[pso](https://github.com/Konrad1991/pso): particle swarm optimization in Fortran, by Konrad1991

[PyDQED](https://github.com/ReactionMechanismGenerator/PyDQED): Python wrapper for the DQED Fortran code that solves bounded and constrained least squares and nonlinear equations, by Richard Hanson and Fred Krogh, updated to Fortran 90 by John Burkardt

[pyoptgra](https://github.com/esa/pyoptgra): Python package wrapping OPTGRA, an optimization algorithm in Fortran by Johannes Schoenmaekers designed for near-linear constrained problems, which commonly occur in trajectory optimization

[PYthon OPTimization Framework (pyOpt)](https://github.com/madebr/pyOpt): object-oriented framework for formulating and solving nonlinear constrained optimization problems, calling Fortran codes

[QAP](https://github.com/mhahsler/qap): R package with Fortran code implementing heuristics for the Quadratic Assignment Problem, by Michael Hahsler

[qnstop](https://github.com/vtopt/qnstop): suite of serial and parallel Fortran 95/2003 codes for deterministic global optimization and stochastic optimization by Layne Watson.

[Quadprog](https://github.com/loiseaujc/Quadprog): code for convex quadratic programs by Jean-Christophe Loiseau, updating code by Berwin Turlach

[quadprog](https://github.com/pedro-ricardo/quadprog): quadratic programming routine based on R Package sources, by Pedro Ricardo C. Souza. Changed to have a Matlab like interface and usage examples in C and Fortran.

[RALFit](https://github.com/ralna/RALFit): non-linear least squares solver that is primarily developed by the Numerical Analysis group at STFC Rutherford Appleton Laboratory. 

[Robust-Gauss-Newton-Algorithm](https://github.com/eachonly/Robust-Gauss-Newton-Algorithm): RGN algorithm introduces three heuristics to enhance its performance on nonlinear least squares problems: (i) the large sampling scale scheme to capture large-scale features of the objective function, (ii) the best-sampling point scheme to take advantage of free information, and (iii) the null-space jump scheme to escape near-flat regions. An associated paper is [A robust Gauss-Newton algorithm for the optimization of hydrological models: From standard Gauss-Newton to robust Gauss-Newton](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2017WR022488), by Youwei Qin et al., <i>Water Resources Research</i> (2018).

[rrelaxiv](https://github.com/josherrickson/rrelaxiv): R interface for [RELAX-IV](https://www.mit.edu/~dimitrib/RELAX4_doc.pdf) minimum cost flow solver in FORTRAN by Dimitri P. Bertsekas and Paul Tseng

[schittkowski-test-problems](https://github.com/jacobwilliams/schittkowski-test-problems): an associated book is [More Test Examples for Nonlinear Programming](https://link.springer.com/book/10.1007/978-3-642-61582-5), by Klaus Schittkowski, Springer (1987)          

[scipydirect](https://github.com/andim/scipydirect): Python wrapper to the DIRECT global optimization algorithm with scipy.optimize compatible call syntax, by andim et al.

[SEISCOPE optimization toolbox wrapper](https://github.com/ofmla/seiscope_opt_toolbox_w_ctypes): demonstrates how to use the [SEISCOPE optimization toolbox](https://seiscope2.osug.fr/SEISCOPE-OPTIMIZATION-TOOLBOX?lang=en) from Python. The original code is public domain and was written by Ludovic Métivier and Romain Brossier.

[slsqp](https://github.com/jacobwilliams/slsqp): Modern Fortran edition of the [SLSQP](https://citeseerx.ist.psu.edu/viewdoc/download?doi=10.1.1.512.2567&rep=rep1&type=pdf) optimizer, by Jacob Williams

[simulated-annealing](https://github.com/jacobwilliams/simulated-annealing): Simulated Annealing with Modern Fortran by Jacob Williams

[sqpopt](https://github.com/jacobwilliams/sqpopt): modular sequential quadratic programming solver for large, sparse nonlinear optimization problems, by Jacob Williams

[StochOptim](https://github.com/keurfonluu/StochOptim): object-oriented routines to sample a parameter model space and optimize objective functions:
Metropolis-Hastings algorithm, Differential Evolution, Particle Swarm Optimization, Competitive Particle Swarm Optimization, and Covariance Matrix Adaptation - Evolution Strategy, by Keurfon Luu. Also [EvoSeis](https://github.com/keurfonluu/EvoSeis), a software package for earthquake seismology using evolutionary algorithms as optimization methods.

[subplex](https://github.com/kingaa/subplex): solves unconstrained optimization problems using a simplex method on subspaces. The method is well suited for optimizing objective functions that are noisy or are discontinuous at the solution.

[TikTak](https://github.com/serdarozkan/TikTak): multistart global optimization algorithm, described in the [paper](https://fguvenendotcom.files.wordpress.com/2019/09/agk2019-september-nber-submit.pdf) "Benchmarking Global Optimizers", by Antoine Arnoud, Fatih Guvenen, and Tatjana Kleineberg (2019)

[Trust Region Derivative-Free algorithm (TRDF)](https://github.com/fsobral/trdf): by F. N. C. Sobral. Reference: P. D. Conejo, E. Karas, and L. G. Pedroso, [A trust-region derivative-free algorithm for constrained optimization](https://www.tandfonline.com/doi/abs/10.1080/10556788.2015.1026968), Optim. Methods Softw., vol. 30, no. 6, pp. 1126–1145, Nov. 2015. Also [vkpss](https://github.com/fsobral/vkpss): algorithm based on sampling approaches for building models in derivative-free trust-region optimization problems, [skinny](https://github.com/fsobral/skinny): derivative-free direct search algorithm for constrained problems, [fird](https://github.com/fsobral/fird): solves general derivative-free constrained optimization problems in which the derivatives of the objective function are not available

[ucminf](https://github.com/hdakpo/ucminf): R package by Hervé Dakpo with Fortran code originally by Robert Schnabel et al. for general-purpose unconstrained non-linear optimization. The algorithm is of quasi-Newton type with BFGS updating of the inverse Hessian and soft line search with a trust region type monitoring of the input to the line search algorithm. A Fortran 90 version of uncmin by John Burkardt is [here](https://people.math.sc.edu/Burkardt/f_src/nms/nms.html).

[vc-sqnm](https://github.com/moritzgubler/vc-sqnm): implements the vc-sqnm and stabilized quasi Newton method (SQNM) optimization algorithms in C++, Fortran and Python. The SQNM is a fast and reliable optimization method that is well adapted to find local minima on the potential energy surface. Associated preprint: [Efficient variable cell shape geometry optimization](https://arxiv.org/abs/2206.07339), by Moritz Gubler, Marco Krummenacher, Hannes Huber, and Stefan Goedecker.

[VTDIRECT95](https://github.com/vtopt/vtdirect95): implementation of D. R. Jones' deterministic global optimization algorithm called DIRECT, which is widely used in multidisciplinary engineering design, biological science, and physical science applications, by Layne T. Watson and Masha Sosonkina. The package includes both a serial code and a data-distributed massively parallel code for different problem scales and optimization (exploration vs. exploitation) goals.

[VTMOP: Solver for Blackbox Multiobjective Optimization Problems](https://github.com/vtopt/VTMOP): package containing a robust, portable solver and a flexible framework for solving MOPs, by Tyler Chang and Layne Watson. Designed for for efficiency and scalability to an arbitrary number of objectives, VTMOP attempts to generate uniformly spaced points on a (possibly nonconvex) Pareto front with minimal cost function evaluations.

[zuprima](https://github.com/pedrobtz/zuprima): R package calling Fortran to minimize a function of several variables from its values alone, with Powell’s five derivative-free solvers as [PRIMA](https://github.com/libprima/prima) implements them, by Pedro Baltazar

## Parallel Programming
[ACM40640-PH504](https://github.com/ICHEC-learn/ACM40640-PH504): Introduction to HPC and Parallel Programming Module, by Buket Benek Gursoy et al.

[Advanced MPI and parallel I/O](https://github.com/csc-training/advanced-mpi): Exercise material and model answers for the CSC course [Advanced MPI and parallel I/O](https://events.prace-ri.eu/event/1224/), by Jussi Enkovaara and Cristian-Vasile Achim

[Advanced Parallel Programming](https://github.com/csc-training/advanced-parallel-prog): exercise material and model answers for a CSC course. Other CSC courses are [Elements of high-performance computing](https://github.com/csc-training/elements-of-hpc) and [Parallel Programming with MPI](https://github.com/csc-training/mpi-introduction) and [CSC Summer School in High-Performance Computing 2022](https://github.com/csc-training/summerschool).

[Atomic_Subroutines--How_the_Parallel_Codes_may_look_like--Part_1](https://github.com/MichaelSiehl/Atomic_Subroutines--How_the_Parallel_Codes_may_look_like--Part_1): Fortran 2008 coarray programming with unordered execution segments (user-defined ordering). First in a series of articles by MichaelSiehl

[cafut](https://github.com/renatomatz/cafut): provides a simple, object-oriented unit testing framework meant for applications using Coarray Fortran, by Renato Zimmermann

[cfdparschool](https://github.com/aroccon/cfdparschool): codes for the School on Computational Fluid Dynamics & SuperComputing, covering OpenACC, OpenMP, Coarrays & CUDA Fortran, by A. Roccon and G. Soligo. Also [cuExamples](https://github.com/aroccon/cuExamples), snippets of code that use CUDA Libraries in Fortran using openACC, with a 3D FFT of an 3D array in one shot, using cuSolverDN to solve a dense linear system, and use of cuSolverSP to solve a sparse linear system.

[clfortran](https://github.com/cass-support/clfortran): Fortran interface to Khronos OpenCL API, from cass-support

[Coarray Collectives](https://github.com/nncarlson/coarray-collectives): module aims to provide various collective parallel procedures for Fortran coarray programs, by Neil Carlson. These are in addition to the several intrinsic collectives introduced in Fortran 2018. Currently the module provides a single procedure, co_sum_scan which computes a prefix sum across all images, similar to MPI_Scan.

[coarray-examples](https://github.com/ljdursi/coarray-examples): simple coarray examples for teaching, by ljdursi

[Coarray Fortran Intel Tutorial](https://github.com/Beliavsky/coarray_fortran_intel_tutorial): examples from Intel Fortran coarray [tutorial](https://software.intel.com/content/www/us/en/develop/documentation/fortran-compiler-coarray-tutorial/top.html)

[CoArray Fortran Framework of Efficient Interfaces to Network Environments (Caffeine)](https://github.com/berkeleylab/caffeine): parallel runtime library that aims to support Fortran compilers with a programming-model-agnostic application binary interface (ABI) to various communication libraries, by Damian Rouson et al. Current work is on supporting the ABI with the GASNet-EX or with POSIX processes.

[code_examples](https://github.com/MeteoSwiss-APN/code_examples): collection of examples showing peculiarities when working with Fortran, OpenACC, PGI, or any other software extensively used at MeteoSwiss

[concatenate_netcdf](https://github.com/weather4evr/concatenate_netcdf): concatenate netcdf files from multiple processors into one file with MPI Fortran, by Craig Schwartz

[CUDA-Fortran-2ed](https://github.com/NVIDIA/CUDA-Fortran-2ed): code from the book [CUDA Fortran for Scientists and Engineers, Best Practices for Efficient CUDA Fortran Programming, Second Edition](https://shop.elsevier.com/books/cuda-fortran-for-scientists-and-engineers/ruetsch/978-0-443-21977-1) (2024), by Gregory Ruetsch and Massimiliano Fatica, arranged by chapter

[CUDA-Fortran-Book](https://github.com/bakmano737/CUDA-Fortran-Book): example codes included in this directory are a portion of the code samples
from the companion website to the book [CUDA Fortran for Scientists and Engineers](http://store.elsevier.com/product.jsp?isbn=9780124169708)

[CUDA Fortran: Fortran programming on GPU](https://github.com/Koushikphy/Intro-to-CUDA-Fortran): a complete introduction for beginners by Koushik Naskar

[cuf23-tutorial](https://github.com/rouson/cuf23-tutorial): coarray Fortran tutorial with three standalone parallel programs: an unsteady 2D heat equation solver, a simple "Hello, world!" program, and an asynchronous "Hello, world!" program, by Damian Rouson

[Custom MPI Wrapper (c_mpi)](https://github.com/gxyd/c_mpi): implementation of MPI wrappers that bind directly to native MPI library routines using ISO_C_BINDING, by Gaurav Dhingra and Aditya Trivedi. The goal is to eliminate intermediate C wrappers and call MPI functions directly from Fortran.

[dmr](https://github.com/giacrossi/dmr):  Fortran 2008 library for mimicking OpenMP device memory routines in Fortran, by Giacomo Rossi

[Elements of high-performance computing](https://github.com/csc-training/elements-of-hpc): general level introduction to high-performance computing, from csc-training

[Emulators](https://github.com/sourceryinstitute/emulators): emulated collectives collection: collective subroutines and other procedures designed to emulate or extend standard language features, by Damian Rouson. Emulated features include the Fortran 2008 intrinsic function findloc and the Fortran 2018 collective subroutines co_sum and co_broadcast.

[examples](https://github.com/timkphd/examples): High Performance Computing examples in Fortran, C, Python, and R, by timkphd

[Examples from OpenMP Application Programming Interface](https://github.com/OpenMP/Examples/tree/v5.0.1): examples from [OpenMP Application Programming Interface](https://www.openmp.org/wp-content/uploads/openmp-examples-5-0-1.pdf) in Fortran, C, and C++

[ExaTENSOR](https://github.com/ORNL-QCI/ExaTENSOR): basic numerical tensor algebra library for distributed HPC systems equipped with multicore CPU and NVIDIA (or AMD) GPU, by Dmitry I. Lyakh. The hierarchical task-based parallel runtime of ExaTENSOR is based on the virtual tensor algebra processor architecture, i.e. a software processor specialized to numerical tensor algebra workloads on heterogeneous HPC systems (multicore/KNL, NVIDIA or AMD GPU).

[EZMPI](https://github.com/lguez/EZMPI): interface to the MPI library, at a higher level than the official interface, by Lionel Guez

[f2dace-artifact](https://github.com/spcl/f2dace-artifact): data, visualization plots, and reproduction scripts for the paper "DaFy: Data-Centric Fortran Portability", which presents a workflow that translates Fortran applications into a data-centric representation called SDFG, applies data-flow optimizations in [DaCe](https://spcl.inf.ethz.ch/Research/DAPP/), and compiles the applications to CPU and GPU, by Marcin Copik and alexnick83

[f77_zmq](https://github.com/zeromq/f77_zmq): Fortran 77 binding library for ZeroMQ, an open-source universal messaging library, by Anthony Scemama et al.

[first-timer](https://github.com/p-costa/first-timer): simple timing routines to be used in codes which use MPI and possibly CUDA/OpenACC using NVTX markers, by Pedro Costa

[FGPU](https://github.com/LLNL/FGPU): code examples focusing on porting FORTRAN codes to run DOE heterogenous architecture CPU+GPU machines, from LLNL. The purpose of these is to provide both learning aids for developers and OpenMP and CUDA code examples for testing vendor compilers capabilities.

[focal](https://github.com/LKedward/focal): modern Fortran abstraction layer for OpenCL, by Laurence Kedward

[fomp](https://github.com/floresab/fomp): Introduction to OMP target offload in Fortran, by Abraham R. Flores. 

[forthread](https://github.com/jordan4ibanez/forthread): threading library with a simple binding to POSIX pthread, by jordan4ibanez. It comes with a thread pool/dispatcher, a concurrent FILO linked queue, and a concurrent FILO array queue.

[fortran-cuda-interfaces](https://github.com/SourceryTools/fortran-cuda-interfaces): interfaces to CUDA libraries for GCC/OpenACC, from Mentor/Siemens. Modules include cublas, cublas_v2, cublasxt, openacc_cublas, cufft.

[fortran_mpi](https://github.com/lfortran/fortran_mpi): MPI wrappers that bind directly to native MPI library routines using ISO_C_BINDING, by Gaurav Dhingra and Aditya Trivedi. The goal is to eliminate intermediate C wrappers and call MPI functions directly from Fortran.

[FortranOpenACC](https://github.com/Niceno/FortranOpenACC): combine Fortran with [OpenACC](https://www.openacc.org/), by Bojan Niceno, implementing a sparse-matrix vector product, vector-vector dot product, and diagonally preconditioned conjugate gradient

[Fortran Coarray and MPI Examples](https://github.com/scivision/fortran-coarray-mpi-examples) from scivision

[Fortran MPI exploration](https://github.com/MatthAlex/mpi-project-exploration): explores a simple MPI cartesian grid with halo region updates, mpi_f08, havaita, some clever encapsulation, and general project structure and architecture, by MatthAlex

[Fortran UNified Device Acceleration Library (FUNDAL)](https://github.com/szaghi/FUNDAL): seamlessly unifies OpenACC and OpenMP runtime routines calling in order to minimize end-user's effort in developing device-offloaded applications, by Francesco Salvadore et al.

[Framework for Extensible Asynchronous Task Scheduling (FEATS)](https://github.com/sourceryinstitute/FEATS): project to develop a parallel Fortran 2018 asynchronous, task-scheduling framework for use in a range of applications, from sourceryinstitute

[ftask](https://github.com/jacobwilliams/ftask): library for running tasks asynchronously, by Jacob Williams. Tasks and the dependencies between them form a directed acyclic graph (DAG), and with OpenMP, a task starts as soon as all of its dependencies have finished and a thread is free, so independent branches of the graph run in parallel.

[FUN_parallel_examples](https://github.com/BerkeleyLab/FUN_parallel_examples): examples of parallel programming using coarrays, `do concurrent`, MPI, and OpenMP, by Brad Richardson

[GPU programming with OpenMP offloading](https://github.com/csc-training/openmp-offload): exercises and other material for [course](https://events.prace-ri.eu/event/1273/), by Jussi Enkovaara et al.

[gpu-programming](https://github.com/ENCCS/gpu-programming): meta-GPU lesson covering general aspects of GPU programming as well as specific frameworks, from ENCCS. Some languages used are Fortran, C++, C, Python, and Julia. Also [OpenMP for GPU offloading](https://github.com/ENCCS/openmp-gpu), materials for a [workshop](https://enccs.github.io/openmp-gpu/).

[gpu-tips](https://github.com/dappelha/gpu-tips): Fortran examples of CUDA and directives tips and tricks for IBM Power + Nvidia Systems, by dappelha

[havaita](https://github.com/jeffhammond/havaita): MPI Fortran type inference -- shows how to write a modern Fortran interface to MPI which infers arguments that are already contained in the Fortran type itself, such as element type and count, and renders optional arguments when context is sufficient, by Jeff Hammond

[HPC Environment, Ranks, Accounting, Logging, Devices (HERALD)](https://github.com/szaghi/HERALD): ranks and node topology, named timers reduced over the ranks, the memory budget of a rank, messages with the rank prefix, a fatal path that stops every rank, and the binding of ranks to devices, by Stefano Zaghi

[HPCLessons](https://github.com/gamati01/HPCLessons): notes and simple programs from a course "HPC lessons for PhD students", by Giorgio Amati and Alessandro Ceci

[Hybrid CPU programming with OpenMP and MPI](https://github.com/csc-training/hybrid-openmp-mpi): exercise material and model answers for the [CSC course](https://events.prace-ri.eu/event/1225/), by Jussi Enkovaara and Martti Louhivuori

[Index Map](https://github.com/nncarlson/index-map): index_map_type Fortran module, by Neil Carlson, provides core capabilities that support use of distributed arrays in MPI-based SPMD programs through the index_map derived type that describes the mapping of an array's index set to processes. The mapping allows for overlap between processes, and provides collective array gather procedures and scatter reduction procedures associated with that overlap.

[INHDF5](https://github.com/nompelis/INHDF5): various utilities for using the parallel HDF5 library with MPI and Fortran, by Ioannis Nompelis

[INshm](https://github.com/nompelis/INshm): library for accessing chunks of shared memory across process running on a Unix host in Fortran, by Ioannis Nompelis

[IntroMPI](https://github.com/WarwickRSE/IntroMPI): codes from the [Introduction to MPI](https://warwick.ac.uk/research/rtp/sc/rse/training/intrompi/) course, by Heather Ratcliffe and Chris Brady. A follow-up is [IntermediateMPI-new](https://github.com/WarwickRSE/IntermediateMPI-new), which has the C and Fortran codes discussed in the talks, suggestions for exploring MPI types and Domain Decomposition problems, and scripts for using MPI on cluster systems.

[Laplace2D](https://github.com/dswesty/Laplace2D): parallel, 2D Laplace equation solver using MPI message passing, by F. D. Swesty

[lecture_fortran2gpu](https://github.com/kazuya-yamazaki/lecture_fortran2gpu): codes from a seminar "Migrating Fortran Programs Parallelized with MPI+OpenMP to GPUs" in Japanese, by Kazuya Yamazaki

[matmul_fortran_tensor_core](https://github.com/samhatfield/matmul_fortran_tensor_core): Example code for calling Tensor Core GEMM from Fortran, by Sam Hatfield

[miniWeather](https://github.com/mrnorman/miniWeather): mini app simulating weather-like flows for training in parallelizing accelerated HPC architectures, by mrnorman. Currently includes MPI (C, Fortran, and C++), OpenACC Offload (C and Fortran), OpenMP Threading (C and Fortran), OpenMP Offload (C and Fortran), and C++ Portability.

[MPI-course](https://github.com/SNIC-MPI-course/MPI-course): material for the course [An introduction to parallel programming using Message Passing with MPI](https://www.pdc.kth.se/about/events/training/an-introduction-to-parallel-programming-using-message-passing-with-mpi-1.1103658)

[mpi_examples](https://github.com/maruthinh/mpi_examples): MPI examples: Bcast, Point-to-point communication, Scattering and Gathering 2D and 3D arrays with variable chunk sizes, and MPI Derived data types: MPI_Type_contiguous, MPI_Type_create_subarray, MPI_Type_resized, by maruthinh

[mpif](https://github.com/eschnett/mpif): provides Fortran bindings for MPI, given any C implementation of MPI, by Erik Schnetter

[mpifort-io-example](https://github.com/dliptai/mpifort-io-example): example of how to parallel read/write 3D arrays (plus a header) with MPI-IO, by David Liptai

[mpifx](https://github.com/dftbplus/mpifx): provides modern Fortran (Fortran 2003) wrappers around routines of the MPI library to make their use as simple as possible, from dftbplus. Currently several data distribution routines are covered.

[nbody-ifx-do-concurrent](https://github.com/sarojadhikari/nbody-ifx-do-concurrent): N-body Fortran code port to test ifx (Intel Fortran) GPU offload of `do concurrent`, by Saroj Adhikari

[NVIDIA OpenACC Course Sources and Labs](https://github.com/NVIDIA-OpenACC-Course/nvidia-openacc-course-sources): contains sources related to the lectures and labs for the [NVIDIA OpenACC course](https://developer.nvidia.com/openacc-courses).

[OpenACC Fortran Memory Library (OAFML)](https://github.com/szaghi/OAFML): eases handling OpenACC memory offloading on devices (GPU), in Fortran 2003+ with OpenACC directives standard compliant, by Francesco Salvadore et al. 

[OpenACC Official Training Materials](https://github.com/OpenACC/openacc-training-materials): training materials by Jeff Larkin et al., covering profiling, OpenACC directives, GPU programming, data management, and loop optimizations, with code examples in Fortran, C, and C++. The [OpenACC Porting and Portability Guide](https://github.com/OpenACC/openacc-best-practices-guide) contains a proposed workflow when refactoring an existing application to use OpenACC, with examples provided in C, C++ and Fortran.

[OpenACC_Training](https://github.com/C2SM-RCM/OpenACC_Training): slides and code examples for OpenACC training, by Xavier Lapillonne et al. The codes were adapted from the book [Parallel Programming With OpenACC](https://shop.elsevier.com/books/parallel-programming-with-openacc/farber/978-0-12-410397-9) by Rob Farber, with code [here](https://github.com/rmfarber/ParallelProgrammingWithOpenACC).

[OpenACC Validation and Verification (OpenACCV-V)](https://github.com/OpenACCUserGroup/OpenACCV-V): OpenACC test codes validating and verifying implementations of features and its conformance to the OpenACC specification, from the OpenACC User Group

[OpenCoarrays](https://github.com/sourceryinstitute/OpenCoarrays): parallel application binary interface for Fortran 2018 compilers, from sourceryinstitute

[OpenMPExamples](https://github.com/WarwickRSE/OpenMPExamples): list of programming assignments from a course [Parallelism with Open MP](https://warwick.ac.uk/research/rtp/sc/rse/training/openmp) and their solutions in C and Fortran, by Heather Ratcliffe and Chris Brady

[OpenMP for Computational Scientists](https://github.com/UoB-HPC/openmp-for-cs): 6-part course introducing the OpenMP programming model to Fortran programmers, with example codes and slides, by Tom Deakin et al.

[OpenMP_fortran_codes](https://github.com/kuldeep-tolia/OpenMP_fortran_codes): basic OpenMP codes written in Fortran, by Kuldeep Tolia

[openmp-series-2024](https://github.com/NERSC/openmp-series-2024): slides and assignment for an [OpenMP training series at NERSC](https://www.nersc.gov/users/training/events/2024/openmp-training-series-may-oct-2024/)

[Parallel Halo Exchange Using Fortran Coarrays](https://github.com/nncarlson/coarray-halo-exchange): code and test cases for investigating Fortran coarray implementations of a parallel halo exchange operation associated with domain decomposition methods for PDE, by Neil Carlson

[PararealF90](https://github.com/Parallel-in-Time/PararealF90): implementation of [Parareal](https://en.wikipedia.org/wiki/Parareal) by Daniel Ruprecht solving 3D Burger's equation using a forward Euler and a RK3SSP method as coarse and fine integrators. It contains three different implementations of Parareal, one based on MPI, one using OpenMP without pipelining and one using OpenMP with pipelining. All three versions compute the same result, the purpose of the code is to compare different implement strategies with respect to speedup, memory footprint and energy consumption.

[Particle-In-Cell Scalable Application Resource (PICSAR)](https://github.com/ECP-WarpX/picsar): high performance repository intended to help scientists porting their Particle-In-Cell (PIC) codes to the next generation of exascale computers. PICSAR exploits the three levels of parallelism that will be required to achieve good performances on future architectures: distributed memory parallelization (internode), shared memory parallelization (intranode) and vectorization.

[ParallelProgrammingWithOpenACC](https://github.com/rmfarber/ParallelProgrammingWithOpenACC): example codes in C, C++, and Fortran from the book [Parallel Programming With OpenACC](https://shop.elsevier.com/books/parallel-programming-with-openacc/farber/978-0-12-410397-9) (2016), by Rob Farber

[PM-Programming-Language](https://github.com/TimBellerby/PM-Programming-Language): The PM Programming Language, implemented in Fortran 95 by Tim Bellerby, is designed to facilitate the creation of numerical models on parallel systems. It combines concepts of parallelisation and vectorisation into a unified model.

[RookieHPC](https://github.com/rookiehpc/rookiehpc.github.io): web site covers major technologies in High-Performance Computing (HPC), such as OpenMP and MPI, providing documentation along with examples, as well as exercises and sometimes tools

[rpncomm](https://github.com/mfvalin/rpncomm): MPI-based communication routines for models, by mfvalin

[rwlock](https://github.com/kc9jud/rwlock): simple readers-writer lock in Fortran using OpenMP atomic constructs, by kc9jud. This can be used to protect a memory location which may be read by many threads simultaneously, but only modified by a single thread.

[Simple OpenACC Fortran Examples](https://github.com/jeng1220/openacc_fortran_examples): hosts fundamental, but useful examples, by jeng1220. Each example is just a few dozen lines of code.

[simple_gpu](https://github.com/scemama/simple_gpu): easy-to-use library for GPU computing in Fortran, providing transparent access to GPU acceleration through a clean interface, by Anthony Scemama

[SLB4MPI](https://github.com/foxtran/SLB4MPI): OpenMP-like simple load balancers for MPI in C++ and Fortran, by Igor S. Gerasimov and foxtran

[SPEL_OpenACC](https://github.com/peterdschwartz/SPEL_OpenACC): code associated with the paper [SPEL: Software tool for Porting E3SM Land Model with OpenACC in a Function Unit Test Framework](https://ieeexplore.ieee.org/document/10029551), by Peter Schwartz et al., 2022 Workshop on Accelerator Programming Using Directives (WACCPD). It provides a robust method to port the [E3SM Land Model (ELM)](https://e3sm.org/model/e3sm-model-description/v1-description/v1-land/) onto GPUs.

[sporkle](https://github.com/LynnColeArt/sporkle): orchestration layer intended to execute through Kronos for production compute workloads, by Lynn Cole. AMD/NVIDIA runtime behavior is the target production path.

[standalone_mpi_f08_module](https://github.com/jeffhammond/standalone_mpi_f08_module): attempt to implement MPI Fortran 2018 support, by Jeff Hammond

[Tensor Algebra Library Routines for Shared Memory Systems: Nodes equipped with multicore CPU, NVIDIA GPU, AMD GPU, and Intel Xeon Phi (TAL_SH)](https://github.com/DmitryLyakh/TAL_SH): implements basic tensor algebra operations with interfaces to C, C++11, and Fortran 90+, by Dmitry I. Lyakh

[ur-parallel-programming](https://github.com/sueskind/ur-parallel-programming): notes and cheatsheets on the course Parallel Programming in Fortran at the University of Regensburg, covering Fortran in general, MPI, and OpenMP, by Jonas Süskind

## Partial Differential Equations
[AFAC_solver](https://github.com/Maxhirt/AFAC_solver): Asynchronous Fast adaptive composite Grid solver for partial differential equations allowing variational formulation, using Coarrays for distributed memory parallelism, by Max Hirtenlehner

[Andromeda](https://github.com/WildSmilodon/Andromeda): Boundary Element Method based code, which solves the Laplace and Stokes partial differential equations in 3D. An associated paper is [Analytical expressions for singular integrals arising from the 3D Laplace and Stokes kernels when using constant or linear triangular and quadrilateral boundary elements](https://www.sciencedirect.com/science/article/pii/S0955799723001133), by Jure Ravnik, <i>Engineering Analysis with Boundary Elements</i> (2023).

[boxcode2d-legacy](https://github.com/mrachh/boxcode2d-legacy): Fortran and Matlab wrapper by Manas Rachh et al. for running the 8th order box code by Greengard and Ethridge, from the paper [A new fast-multipole accelerated poisson solver in two dimensions](https://nyuscholars.nyu.edu/en/publications/a-new-fast-multipole-accelerated-poisson-solver-in-two-dimensions) SIAM Journal of Scientific Computing (2001)

[cedar](https://github.com/cedar-framework/cedar): robust, variational multigrid library implementing Black Box Multigrid (BoxMG) on large scale parallel systems, by David Moulton, Luke N. Olson and Andrew Reisner

[ChiDG](https://github.com/nwukie/ChiDG): framework for solving sets of partial differential equations using the discontinuous Galerkin method on Chimera-overset grid, by Nathan A. Wukie et al.

[Computational Hyperbolic PDE (chpde)](https://github.com/cpraveen/chpde): codes based on [Clawpack](https://github.com/clawpack/apps) and the books [Finite volume methods for hyperbolic problems (2002)](https://www.cambridge.org/core/books/finite-volume-methods-for-hyperbolic-problems/97D5D1ACB1926DA1D4D52EAD6909E2B9), by Randall J. LeVeque and [Riemann Problems and Jupyter Solutions: Theory and Approximate Solvers for Hyperbolic PDEs (2020)](https://www.clawpack.org/riemann_book/) by David I. Ketcheson, Randall J. LeVeque, and Mauricio J. del Razo

[coral](https://github.com/BenMql/coral): spectral PDEs solver for the plane-layer geometry, written in modern Fortran and highly scalable, by BenMql. The name comes from the initial motivation, which was Convection in Rapidly rotating Layers (even though the code has now a much more general scope).

[ElliFEM](https://github.com/md861/ElliFEM): numerically solves the elliptic family of linear partial differential equations. Examples include the Poisson and Helmholtz equations. Reference: M. Drolia, et al. Enriched finite elements for initial-value problem of transverse electromagnetic waves in time domain. Computers & Structures, 182, 354-367, 2017.

[fishpack](https://github.com/jlokimlin/fishpack): collection of Fortran programs and subroutines that solve 2nd- and 4th-order finite difference approximations to separable elliptic Partial Differential Equations (PDEs), by jlokimlin and t-bltg

[FOODIE, Fortran Object-Oriented Differential-equations Integration Environment](https://github.com/Fortran-FOSS-Programmers/FOODIE): numerical integration of Differential-equations such as Ordinary and Partial Differential Equations (ODE, PDE), from Fortran-FOSS-Programmers. FOODIE is tailored to the systems arising from the semi-discretization of PDEs, but it is not limited to them.

[forestclaw](https://github.com/ForestClaw/forestclaw): parallel, multi-block adaptive finite volume code for solving PDEs on a hierarchy of logically Cartesian meshes

[Fortran-Heat-Equation-Solver](https://github.com/KyFaxTeam/Fortran-Heat-Equation-Solver): solves the heat equation in one spatial dimension with the implicit Euler method, spatial discretization by centered finite differences of order 2 and a conjugate gradient solver parallelized with MPI, by Yanel Aina and Elonm

[fortran-weno](https://github.com/dongli/fortran-weno): implements (WENO) weighted essentially non-oscillatory algorithms, by Li Dong and Zhou Lilong

[Generated Interpolations and Derivatives, Exact to Order N (GIDEON)](https://github.com/szaghi/GIDEON): finite-difference and finite-volume stencil operators for HPC: derivatives of order 1 to 6, values and derivatives at faces, conversions between cell averages and point values, centred and upwind, and the 3-D gradient, divergence, curl and Laplacian; flux-form dissipation, filters and compact (Padé) operators with their line solvers, by Stefano Zaghi

[heatcompact3d](https://github.com/tlestang/heatcompact3d): 3D heat equation solver based on 6th order compact finite differences schemes, by Thibault Lestang

[laplace-2D](https://github.com/TarasKuzyo/laplace-2D): solve Laplace (or Poisson) equation in 2D on a rectangular grid using OpenMP, by Taras Kuzyo

[lpm-v2](https://github.com/pbosler/lpm-v2): Lagrangian Particle Methods for PDEs. Associated paper: P. Bosler, J. Kent, R. Krasny, and C. Jablonowski. [A Lagrangian particle method with remeshing for tracer transport on the sphere](https://www.sciencedirect.com/science/article/pii/S002199911730253X), Journal of Computational Physics, Volume 340, (2017), Pages 639-654

[MORFEUS](https://github.com/sourceryinstitute/MORFEUS-Source): framework for the solution of partial differential equations (PDEs) written in modern Fortran, from sourceryinstitute. It is object oriented and attempts to provide useful abstractions for the solution of PDEs that are easy to use and performant.

[N-Dimensional Solver Multigrid (NDSM)](https://github.com/sag2021/ndsm): computes the potential (current-free) magnetic field on a rectilinear mesh in a Cartesian box, given the normal component of the magnetic field on each boundary face. An associated paper is [Relative Magnetic Helicity Based on a Periodic Potential Field](https://iopscience.iop.org/article/10.3847/1538-4357/ab8810), by Kai E. Yang et al., Astophysical Journal (2020).

[Numerical Analysis Problems and Solutions](https://github.com/Papelbon/numerical-anal): codes to solve boundary value problems and the time-dependent (time-independent) heat equation over a one dimensional region, by Pavel Kureichyk

[Octree-mg](https://github.com/jannisteunissen/octree-mg): implements parallel geometric multigrid methods on quadtree/octree grids, which can be used to solve elliptic PDEs such as Poissons's equation. Associated paper: [A geometric multigrid library for quadtree/octree AMR grids coupled to MPI-AMRVAC](https://www.sciencedirect.com/science/article/abs/pii/S001046551930253X), by J. Teunissen and R. Keppens, Computer Physics Communications (2019).

[PadeOps](https://github.com/Howland-Lab/PadeOps): hybrid OpenMP/MPI derivative operators using Compact Difference (6th and 10th Order) and Spectral (Fourier and Chebyshev) Methods to solve PDEs, from Howland-Lab

[pdecheb](https://github.com/ivan-pi/pdecheb): Chebyshev polynomial software for elliptic-parabolic Systems of PDEs, by Ivan Pribec

[pigasus](https://github.com/ratnania/pigasus): generic Python package for solving (system of) Partial Differential Equations, by Ahmed Ratnani. Its core is written in Fortran. The aim of Pigasus is to discretize spatial differential operators, which makes it easier to write different time schemes thanks to the oriented object aspect of Python.

[PoisFFT](https://github.com/LadaF/PoisFFT): solves the Poisson equation on a uniform Cartesian grid using the Fast Fourier Transform, by Vladimír Fuka and Javier Alejandro Acevedo Barroso. It calls the library FFTW3 and (if MPI is used) also PFFT.

[PyClaw](https://github.com/clawpack/pyclaw): Python-based interface to the algorithms of Clawpack and SharpClaw. It also contains the PetClaw package, which adds parallelism through PETSc.

[pyranda](https://github.com/LLNL/pyranda): finite difference solver with Python drivers for arbitrary hyperbolic PDE systems, by Britton Olson. The PDE solver defaults to a 10th order compact finite difference method for spatial derivatives, and a 5-stage, 4th order Runge-Kutta scheme for temporal integration.

[ReCoDE-Turing-Patterns-and-Partial-Differential-Equations](https://github.com/ImperialCollegeLondon/ReCoDE-Turing-Patterns-and-Partial-Differential-Equations): non-linear partial differential equation (PDE) solver, designed to address both boundary value problems (BVP) and initial boundary value problems (IBVP) with temporal progression, by elliot-jamesb et al. It is a component of the Research Computing and Data Science Examples ([ReCoDE](https://www.imperial.ac.uk/admin-services/ict/self-service/research-support/rcs/service-offering/research-software-engineering/case-studies/recode/)) project.

[riemann](https://github.com/clawpack/riemann): centralized location for all Clawpack-compatible Riemann solvers

[Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems (RUTH)](https://github.com/szaghi/RUTH): exact and approximate Riemann solvers for HPC: one pure, device-callable kernel per solver, the exact solution as the reference every approximate solver is tested against, no dynamic dispatch where the faces are swept, by Stefano Zaghi

[Sequential Software for the Robust Multigrid Technique](https://github.com/simartynenko/Robust_Multigrid_Technique_2020): code associated with book by S. I. Martynenko. Presents basic concepts of modern numerical methods for mathematical modeling of physical and chemical processes in the computational continuum mechanics (thermal conductivity, chemical hydrodynamics, convective heat transfer, electrodynamics, etc.). [Robust_Multigrid_Technique_2021_OpenMP](https://github.com/simartynenko/Robust_Multigrid_Technique_2021_OpenMP) is an OpenMP version.

[sippp](https://github.com/nschloe/sippp): solves singularly perturbed parabolic problems, by Nico Schlömer. The library contains routines which handle the generation of meshes (in particular layer adapted meshes) when treating singularly perturbed problems as well as a wide range of A-stable Runge-Kutta methods.

[Smoothness-weighted ENO, TENO and Hybrids (SETH)](https://github.com/szaghi/seth): high-order non-oscillatory reconstruction and interpolation for HPC, by Stefano Zaghi. The successor of [WenOOF](https://github.com/Fortran-FOSS-Programmers/WenOOF): one pure, device-callable kernel per scheme, coefficients as compile-time constants, no dynamic dispatch where the cells are swept.

[Spectral Element Libraries in Fortran (SELF)](https://github.com/FluidNumerics/SELF): object-oriented Fortran library that support the implementation of Spectral Element Methods for solving partial differential equations, by Joe Schoonover. The SELF API is designed based on the assumption that SEM developers and researchers need to be able to implement derivatives in 1-D and divergence, gradient, and curl in 2-D and 3-D on scalar, vector, and tensor functions using spectral collocation, continuous galerkin, and discontinuous galerkin spectral element methods.

[spherepack](https://github.com/jlokimlin/spherepack): computes common spherical differential operators including divergence, vorticity, latitudinal derivatives, gradients, the Laplacian of both scalar and vector functions, and the inverses of these operators, by Jon Lo Kim Lin. For example, given divergence and vorticity, the package can be used to compute velocity components, then the Laplacian inverse can be used to solve the scalar and vector Poisson equations.

[Surfaces](https://github.com/JamesCBremerJr/Surfaces): Code for discretizing certain singular integral operators given on surfaces, including single and double layer potentials, associated with paper [A Nyström method for weakly singular integral operators on surfaces](https://www.sciencedirect.com/science/article/pii/S002199911200174X), by James Bremer and Zydrunas Gimbutas, Journal of Computational Physics Volume 231, Issue 14, 20 May 2012, Pages 4885-4903

[Unstructured Finite Volume Solver](https://github.com/komahanb/unstructured-finite-volume): unstructured Finite Volume Solver for Partial Differential Equations that is standard Fortran 2018, is object-oriented for separation of geometry, physics and solution, uses coarrays for distributed memory parallelism, and uses the pure, elemental, and do concurrent features for shared memory parallelism, by komahanb

## Particle Physics
[APFEL: A Parton Distribution Function Evolution Library](https://github.com/scarrazza/apfel): performs DGLAP evolution up to NNLO in QCD and to NLO in QED, both with pole and MSbar masses. The coupled DGLAP QCD+QED evolution equations are solved in x-space by means of higher order interpolations and Runge-Kutta techniques.

[artemide-development](https://github.com/VladimirovAlexey/artemide-development): package for TMD-physics (transverse momentum dependent), by Alexey Vladimirov. Also [Snowflake](https://github.com/VladimirovAlexey/Snowflake) for the evolution of twist-three parton distribution functions.

[bmad-ecosystem](https://github.com/bmad-sim/bmad-ecosystem): library for the simulation of charged particles and X-rays in accelerators and storage rings, by David Sagan et al.

[Cosmic ray and HadROnic interactiOn MOnte-carlo frontend (chromo)](https://github.com/impy-project/chromo): generic user interface to popular event generators used in cosmic ray and high-energy particle physics, from impy-project

[Cyclone](https://github.com/BruceMilton/Cyclone): cyclotron orbit code by Bruce F. Milton. It calculates orbits using both magnetic and electric field maps and is therefore useful for central region design.

[DDCalc](https://github.com/GambitBSM/DDCalc): set of routines and a frontend for doing various dark matter direct detection calculations for several experimental results, from GambitBSM. Most notably, these include Poisson likelihoods (binned and unbinned) and p-values based on the maximum gap method (Yellin 2002).

[disorder](https://github.com/alexanderkarlberg/disorder): program for computing differential cross sections in massless deep inelastic scattering, by Alexander Karlberg

[dmfortfactor](https://github.com/ogorton/dmfortfactor): program for experimental WIMP analysis that computes the differential event rate per recoil energy for WIMP-nucleon scattering events, by Calvin Johnson and Oliver Gorton 

[DPMJET](https://github.com/DPMJET/DPMJET): Monte Carlo event generator for hadron, photon and nuclear collisions with a several decade-long history. DPMJET is an integral part of FLUKA, a fully integrated particle physics MonteCarlo simulation package, acting as event generator for nucleus-nucleus collisions above 5 GeV/nucleon and for hadronic collisions at high energies. 

[EventProducer](https://github.com/HEP-FCC/EventProducer): produce events for FCC-hh at a center of mass of 100 TeV and for FCC-ee, from HEP-FCC. Any other future collider can also be supported by this framework.

[EventShapes_HiggsTOgg_QCD_NLO](https://github.com/GuglielmoColoretti/EventShapes_HiggsTOgg_QCD_NLO): code for EERAD3 to compute three-jets event shapes QCD corrections up to NLO to Higgs decays into a pair of gluons and up to NLO into a bottom-antibottom pair.

[figures_2025_two_photon_resonance_fluorescence](https://github.com/jnga773/figures_2025_two_photon_resonance_fluorescence): Python and Fortran scripts for generating the data and plots for the preprint [Two-Photon Resonance Fluorescence of a Three-Level Ladder-Type Atom](https://inspirehep.net/literature/2902826) by Jacob Ngaha et al.

[FLUE_Lat](https://github.com/RJaBi/FLUE_Lat): calculates various gluonic quantities in lattice QCD, including various wilson loops or F_uv, by Ryan Bignell

[GEometry ANd Tracking (geant3)](https://github.com/vmc-project/geant3): simulation software using Monte Carlo methods to describe how particles pass through matter, by Ivana Hrivnacova et al.

[halld_sim](https://github.com/JeffersonLab/halld_sim): simulation for the GlueX Experiment in Hall D, from JeffersonLab. Contains programs used to do detector simulation and event generation.

[Higher Order Perturbative Parton Evolution Toolkit (HOPPET)](https://github.com/gavinsalam/hoppet): carries out DGLAP evolution and other common manipulations of parton distribution functions (PDFs), by gavinsalam. Within HOPPET, PDFs are represented on a grid in x-space so as to avoid limitations on the functional form of input distributions.

[IMPACT-T](https://github.com/impact-lbl/IMPACT-T): fully three-dimensional program to track relativistic charged particles taking into account space charge forces, short-range longitudinal and transverse wakefields, coherent synchrotron radiation (CSR) wakefield in accelerators, by Ji Qiang et al.

[IMPACT-Z](https://github.com/impact-lbl/IMPACT-Z): parallel+serial particle-in-cell code whose primary purpose is to model the dynamics of multiple charged particle beams in linear and ring accelerators, by Ji Qiang et al.

[Jet_parton_cascade](https://github.com/wenbin1501110084/Jet_parton_cascade): framework to couple the jet parton shower and parton cascade, by Wenbin Zhao. Also [Coalescence_Fragmentation_code](https://github.com/wenbin1501110084/Coalescence_Fragmentation_code) and [nucleon-coalescence-code](https://github.com/wenbin1501110084/nucleon-coalescence-code), to generate the light nuclei, deuteron and triton, by the coalaescence process.

[JHUGen](https://github.com/JHUGen/JHUGen): generator giving parton-level information including full spin and polarization correlations for the processes ab → X → VV (V=Z,W,gamma), VBF, X+JJ, pp → VX, ee → VX

[LRSM](https://github.com/oozdal/LRSM): Generic Left-Right Symmetric Model, by oozdal

[MAD-X](https://github.com/MethodicalAcceleratorDesign/MAD-X): project with a long history, aiming to be at the forefront of computational physics in the field of particle accelerator design and simulation. Its scripting language is de facto the standard to describe particle accelerators, simulate beam dynamics and optimize beam optics at CERN.

[MCFM-RE](https://github.com/lcarpino/MCFM-RE): NNLL resummation for jet-veto cross sections in colour singlet processes, by lcarpino

[nnlocal](https://github.com/nnlocal/nnlocal): program associated with the paper [NNLOCAL: completely local subtractions for color-singlet production in hadron collisions](https://arxiv.org/abs/2412.21028), by Vittorio Del Duca et al., (2024)

[proVBFH](https://github.com/alexanderkarlberg/proVBFH): QCD corrections to Vector Boson Fusion (VBF) single and double Higgs production, by Alexander Karlberg and Frédéric Dreyer

[Q-ball](https://github.com/mkinach/Q-ball): adaptive solver of the gauged Q-ball equations of motion. An associated paper is [Dynamics of 𝑈⁡(1) gauged 𝑄-balls in three spatial dimensions](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.110.075033), by Michael P. Kinach and Matthew W. Choptuik, <i>Physical Review D</i> (2024).

[remoll](https://github.com/JeffersonLab/remoll): simulations for the MOLLER Experiment at Jefferson Lab, which proposes to measure the parity-violating asymmetry in electron-electron (Møller) scattering

[simc_gfortran](https://github.com/JeffersonLab/simc_gfortran): standard Hall C Monte Carlo for coincidence reactions, from JeffersonLab

[SPheno](https://github.com/JP-Ellis/SPheno): SPheno stands for S(upersymmetric) Pheno(menology). The code, by JP-Ellis, calculates the SUSY spectrum using low energy data and a user supplied high scale model as input.

[subnucleondiffraction](https://github.com/hejajama/subnucleondiffraction): calculates diffractive vector meson production at high energy. An associated paper is [Revealing proton shape fluctuations with incoherent diffraction at high energy](https://link.aps.org/accepted/10.1103/PhysRevD.94.034042), by Heikki M antysaari and Bjorn Schenke, <i>Physical Review D</i> (2016)

[SuperChic](https://github.com/LucianHL/SuperChic): Monte Carlo event generator for central exclusive production, by LucianHL

[thermalfunctions](https://github.com/thomasbiekoetter/thermalfunctions): package that computes thermal one-loop functions in 4D finite-temperature quantum field theory, by Thomas Biekötter. It provides both exact numerical evaluation and fast spline-interpolated approximations for bosonic and fermionic thermal functions.

[USP-JEWEL](https://github.com/leo-barreto/USP-JEWEL): Jet propagation (currently done using an unofficial modification of [JEWEL](https://github.com/leo-barreto/jewel)) in realistic viscous hydrodynamics modeled using vUSPhydro, by Leonardo Barreto de Oliveira Campos

[vbfnlo](https://github.com/vbfnlo/vbfnlo): fully flexible parton level Monte Carlo program for the simulation of vector boson fusion, double and triple vector boson production in hadronic collisions at next-to-leading order in the strong coupling constant

[Whizard-mirror](https://github.com/bijancn/Whizard-mirror): efficient calculation of multi-particle scattering cross sections and simulated event samples. Mirror of [private git](https://gitlab.tp.nt.uni-siegen.de/whizard/public)

## Plasma Physics
[Advanced LOwer Hybrid Antenna (ALOHA)](https://github.com/jhillairet/ALOHA): coupling code for Lower Hybrid Current Drive antennas facing tokamak magnetized fusion plasma, by Julien Hillairet. This coupling code is based on the linear coupling theory.

[Angular Momentum model Of Relativistic Electron beam transport (AMoRE)](https://github.com/michaeltouati/AMoRE): code parallelized using OpenMP for fast simulations of laser-generated relativistic electron beam transport in solid or dense plasma targets, by Michaël J. Touati. It computes the two first angular moments of the relativistic Vlasov-Fokker-Planck-Belaiev-Budker kinetic equation completed with the Minerbo maximum angular entropy closure and coupled with target Magneto-Hydrodynamic equations considering time scales during which the return current has already set up.

[aorsa3d](https://github.com/ORNL-Fusion/aorsa3d): solves for the wave electric field and heating in a 3-D stellerator plasma heated by radio frequency waves using an all orders spectral algorithm, by Naoto Tsujii and David L. Green

[Arbitrary Linear Plasma Solver (ALPS)](https://github.com/danielver02/ALPS): parallelised numerical code that solves the Vlasov-Maxwell dispersion relation in hot (even relativistic) magnetised plasma, associated with paper [ALPS: the Arbitrary Linear Plasma Solver](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/alps-the-arbitrary-linear-plasma-solver/B05A3FFAA8875A37A1BDB128DEB58EA1) by Verscharen, D., Klein, K. G., Chandran, B. D. G., Stevens, M. L., Salem, C. S., and Bale, S. D.: , J. Plasma Phys. (2018)

[bia_3d_gpu](https://github.com/shun-ichi-oikawa/bia_3d_gpu): accelerates three-dimensional N-body simulations by decomposing pairwise interactions into analytical two-body Keplerian/Coulomb orbits (ALG: ellipse, parabola, hyperbola) or adaptive 6-stage, 5th-order Runge–Kutta–Fehlberg (RKF) integrations [Fehlberg, 1969] on NVIDIA GPUs in strict FP64 precision, by shun-ichi-oikawa

[EDIPIC-2D](https://github.com/PrincetonUniversity/EDIPIC-2D): 2D version of [EDIPIC](https://github.com/PrincetonUniversity/EDIPIC), a particle-in-cell code developed for low temperature plasma applications, by Dmytro Sydorenko et al..

[EPOCH](https://github.com/Warwick-Plasma/epoch): particle-in-cell code for plasma physics simulations. An associated paper is [Contemporary particle-in-cell approach to laser-plasma modelling](https://iopscience.iop.org/article/10.1088/0741-3335/57/11/113001), by T. D. Arber et al., <i>Plasma Physics and Controlled Fusion</i> (2015). Also [Cylindrical EPOCH](https://github.com/Warwick-Plasma/cylindrical_epoch), a version of EPOCH re-written using cylindrical co-ordinates, for quasi-3D laser-plasma simulations.

[Flexible Optimized Coils Using Space curves (FOCUS)](https://github.com/PrincetonUniversity/FOCUS): nonlinear optimization code for designing 3D coils. Its sibling, FAMUS, can be use to design permanent magnets.

[gacode](https://github.com/gafusion/gacode): collection of serial and HPC turbulence and transport codes, developed by the Theory Group at [General Atomics](https://www.ga.com/magnetic-fusion/) which researches magnetic fusion. An associated paper is [A high-accuracy Eulerian gyrokinetic solver for collisional plasmas](https://www.sciencedirect.com/science/article/abs/pii/S0021999116303400), by Jeff Candy et al., Journal of Computational Physics (2016).

[Galerkin Variational Equilibrium Code (GVEC)](https://github.com/gvec-group/gvec): generates 3D magnetohydrodynamic (MHD) equilibria. An associated paper is [Computing MHD equilibria of stellarators with a flexible coordinate frame](https://iopscience.iop.org/article/10.1088/1361-6587/adba11), by Florian Hindenlang et al., <i>Plasma Physics and Controlled Fusion</i> (2025).

[gkvp](https://github.com/GKV-developers/gkvp): Vlasov simulation code based on delta-f gyrokinetic equations in a local flux-tube geometry. The code has been developed for analyzing plasma turbulence in magnetized plasmas, such as magnetic fusion and magnetosphere.

[Guiding-center ORbit Integration with Local Linearization Approach (GORILLA)](https://github.com/itpplasma/GORILLA): computes guiding-center orbits for charged particles of given mass, charge and energy in toroidal fusion devices with three-dimensional field geometry. This guiding-center orbit code is designed to be used in scientific plasma physics simulations in the field of magnetic confinement fusion.

[Gyrokinetic Advanced Collision Moment Solver (gyacomo)](https://github.com/Antoinehoff/gyacomo): MPI code that solves the nonlinear gyrokinetic Boltzmann equation in the delta-f flux-tube limit with a moment-based approach derived from a Hermite-Laguerre velocity space representation. An associated paper is [Gyrokinetic moment-based simulations of the Dimits shift](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/gyrokinetic-momentbased-simulations-of-the-dimits-shift/8413B588DBE2DAAF5C8AD9D6EE1A1FB1), by A.C.D. Hoffmann et al., <i>Journal of Plasma Physics</i> (2023).

[HYPIC](https://github.com/DrMYWu/HYPIC): code associated with paper [HYPIC: A fast hybrid EM PIC-MCC code for ion cyclotron resonance energization in cylindrical coordinate system](https://www.sciencedirect.com/science/article/abs/pii/S0010465524001309), by Mingyang Wu et al., <i>Computer Physics Communications</i> (2024)

[I2MEX: ideal 2-d Magnetohydrodynamic Equilibrium on Xplasma](https://github.com/PrincetonUniversity/i2mex): by providing a standard equilibrium representation, allows stability codes to obtain metric information from a variety of equilibrium sources. These include GEQDSK (EFIT format), INP1/inp1.cdf (CHEASE), eqdsk.cdf (JSOLVER) as well as TRANSP run data stored on local file system or in the MDSPlus tree.

[KiNetic Orbit-averaging SOlver for Stellarators (KNOSOS)](https://github.com/joseluisvelasco/KNOSOS): calculates neoclassical transport in low-collisionality plasmas of three-dimensional magnetic confinement devices by solving the radially local drift-kinetic and quasineutrality equations, by José Luis Velasco. It relies on orbit-averaging to solve the drift-kinetic equation very fast. 

[KORC](https://github.com/ORNL-Fusion/KORC): Kinetic Orbit Runaway Code, from ORNL-Fusion. [PARVMEC](https://github.com/ORNL-Fusion/PARVMEC) is a 3D Equilibrium solver with nested flux surfaces, [LIBSTELL](https://github.com/ORNL-Fusion/LIBSTELL) is the main stellarator resource library, [DIV3D](https://github.com/ORNL-Fusion/DIV3D) is a field line followning and intersection code, [BOOZ_XFORM](https://github.com/ORNL-Fusion/BOOZ_XFORM) converts VMEC coordinates to Boozer coordinates, [MAKEGRID](https://github.com/ORNL-Fusion/MAKEGRID) precomputes vacuum fields, [V3RFUN](https://github.com/ORNL-Fusion/V3RFUN) computes magnetic diagnostic response functions, [SURFACE](https://github.com/ORNL-Fusion/SURFACE) computes vector potential at wall structures, and [DESCUR](https://github.com/ORNL-Fusion/DESCUR) uses a steepest descent algorithm to find a least squares approximation to an arbitrary 3-d space curve. [BMW](https://github.com/ORNL-Fusion/BMW) is a code for extending fields belond the VMEC domain in a manner that ensures divergence free fields. BMW does a Biot-Savart volume integration of of the equilibrium current density to obtain a continous vector potential everywhere on the mgrid grid. [PoinBabel](https://github.com/ORNL-Fusion/PoinBabel) generates Poincare sections using KORC methods and different field interpolation options. [Stellgap](https://github.com/ORNL-Fusion/Stellgap) calculates the shear Alfven gap structure for 3D configurations (stellarators, RFPs, 3D tokamaks). [AE3D](https://github.com/ORNL-Fusion/AE3D) calculates shear Alfven eigenmodes for 3D configurations (stellarators, RFPs, 3D tokamaks). [PENTA](https://github.com/ORNL-Fusion/PENTA) calculates the neoclassical parallel flows, radial particle and energy fluxes, and the radial electric field for a surface given the plasma profiles (n, T), surface geometry information (from VMEC) and the monoenergetic transport coefficients (from DKES). [p2f](https://github.com/ORNL-Fusion/p2f) computes a particle to distribution function.

[milca](https://github.com/itpplasma/milca): research code for plasma equilibrium, stability and kinetic models. Current work prioritizes drift-kinetic and neoclassical transport, plus axisymmetric and three-dimensional MHD equilibria and stability, by Christopher Albert. Current work prioritizes drift-kinetic and neoclassical transport, plus axisymmetric and three-dimensional MHD equilibria and stability.

[New Hampshire Dispersion relation Solver (NHDS)](https://github.com/danielver02/NHDS): solves the linear hot-plasma dispersion relation based on the Vlasov-Maxwell set of equations, by Daniel Verscharen

[Onion-Skin Modeling + EIRENE + DIVIMP for edge analysis (OEDGE)](https://github.com/ORNL-Fusion/OEDGE): OEDGE/DIVIMP/LIM plasma edge simulation codes for fusion reactor applications, from ORNL-Fusion

[PArticle Numerical Tool for non-Equilibrium Reacting Aerodynamics (PANTERA)](https://github.com/vonkarmaninstitute/pantera-pic-dsmc): software for the simulation of nonequilibrium gas and plasma flows based on the Direct Simulation Monte Carlo and Particle-in-Cell methods, parallelized for distributed memory machines, by Pietro Parodi et al.

[Plasma in a Linear Uniform Magnetized Environment (PLUME)](https://github.com/kgklein/PLUME): numerical code that solves the Vlasov-Maxwell dispersion relation in a hot magnetised plasma, by Kristopher Gregory Klein

[Quasilinear Electromagnetic Oscillations (QLEO)](https://github.com/pastfalk/QLEO): code based on the quasilinear kinetic equation which self-consistently describes how a given velocity distribution function of a homogeneous gyrotropic plasma evolves in time in the presence of an unstable spectrum of parallel propagating, electromagnetic linear eigenmodes, by Patrick Astfalk. The implemented formalism is based on the quasilinear kinetic equations given in, e.g., 'Methods in Nonlinear Plasma Theory' by R. C. Davidson (1972).

[RAYS](https://github.com/ORNL-Fusion/RAYS): plasma ray tracing code from ORNL-Fusion. The primary objective is to provide a starting point for discussion of what a modern ray tracing code, built on a green-field site might look like.

[Reactive Multifluid and Kinetic Transport in 1D (ReMKiT1D)](https://github.com/ukaea/ReMKiT1D): framework for building 1D multi-fluid models of the tokamak Scrape-Off Layer with support for kinetic electron effects and collisional-radiative modelling, by Stefan Mijin and Alfie Adhemar

[SCENE](https://github.com/PlasmaFAIR/SCENE): tokamak equilibrium solver which can generate equilibria in a variety of file formats, from PlasmaFAIR

[stella](https://github.com/stellaGK/stella): solves the gyrokinetic-Poisson system of equations in the local limit using an operator-split, implicit-explicit numerical scheme, by Denis St-Onge et al. It is capable of evolving electrostatic fluctuations with fully kinetic electrons and an arbitrary number of ion species in general magnetic geometry, including stellarators.

[Stellarator Fokker-Planck Iterative Neoclassical Conservative Solver (SFINCS)](https://github.com/landreman/sfincs): computes neoclassical effects in nonaxisymmetric or axisymmetric toroidal plasmas, such as stellarators and tokamaks, by Matt Landreman et al. The code solves a drift-kinetic equation for the distribution function of each species. 

[STELLOPT](https://github.com/PrincetonUniversity/STELLOPT): stellarator optimization code, from PrincetonUniversity. A stellarator is a plasma device that relies primarily on external magnets to confine a plasma.

[UEDGE](https://github.com/LLNL/UEDGE): 2D time-dependent fluid simulation code of plasma and neutrals in magnetic fusion devices, from Lawrence Livermore National Laboratory

[Zero-Dimensional Plasma Kinetics solver (ZDPlaskin)](https://github.com/Hemadityamalla/ZDPlaskin): module designed to follow the time evolution of the species densities and gas temperature in a non-thermal plasma with an arbitrarily complex chemistry

## Physics
[8bandkp-fdm](https://github.com/tiagocampo/8bandkp-fdm): implements 8band zinc-blende k·p-method using finite difference method, working for bulk and quantum-wells, by Tiago de Campos

[Acceleration by Laser and Dynamics of charged particles (ALaDyn)](https://github.com/ALaDyn/ALaDyn): particle-in-cell code firstly described in ALaDyn: A High-Accuracy PIC code for the Maxwell-Vlasov Equations by C. Benedetti et al., published on IEEE Transactions on Plasma Science, 36 4, 1790-1798 (2008) and then again in the update Charge preserving high order PIC schemes by P. Londrillo et al., published on Nucl. Instrum. Meth. A, 620 1, 28-35 (2010).

[Accurate Biot-Savart routines with Correct Asymptotic Behaviour (abscab-fortran)](https://github.com/jonathanschilling/abscab-fortran): computes the magnetic field and the magnetic vector potential of filamentary current carriers in the form of a circular loop and straight segments, by Jonathan Schilling. Arbitrary geometries of conductors can be approximated by a polygon along its contour and the connecting segments between the polygon vertices are modeled by straight segments.

[Anharmonic-lattice-dynamics (ALADYN)](https://github.com/KeivanS/Anharmonic-lattice-dynamics): lattice dynamics code that calculates thermodynamic and thermal transport properties of solid crystalline materials from data on their force and potential energy as a function of positions, using density functional theory or classical molecular dynamics as input data, by KeivanS et al.

[BDpack](https://github.com/amir-saadat/BDpack): GPU-enabled Brownian dynamics package for simulation of polymeric solutions, by Amir Saadat. An associated paper is [Computationally efficient algorithms for incorporation of hydrodynamic and excluded volume interactions in Brownian dynamics simulations: A comparative study of the Krylov subspace and Chebyshev based techniques](https://pubmed.ncbi.nlm.nih.gov/24832302/), A. Saadat and B. Khomami, J. Chem. Phys., 140, 184903 (2014).

[Biased-versus-unbiased-codes](https://github.com/jvrglr/Biased-versus-unbiased-codes): Python and Fortran codes used to generate plots in J. Aguilar, J.J. Ramasco, and R. Toral [Biased versus unbiased numerical methods for stochastic simulations: application to contagion processes](https://arxiv.org/abs/2305.02902)

[Bose-Einstein_Condensates](https://github.com/brito-leonardo/Bose-Einstein_Condensates): solve Bose-Einstein condensates problems and related algebraic problems in quantum mechanics, with Fortran 90 and Python 3 languages, by brito-leonardo

[Cartesian-coordinate Oblique-boundary Particles and Thermals In Cell (COPTIC)](https://github.com/ihutch/COPTIC):  moves particles in three dimensions of space and time (6 phase-space dimensions) and simultaneously calculates the self-consistent electrostatic potential in the presence of a neutralizing species governed by a thermal Boltzmann factor, or of a second particle species, by ihutch and chaako

[CDMFT-LANC-ED](https://github.com/QcmPlab/CDMFT-LANC-ED): Lanczos based solver for the Cluster Dynamical Mean-Field Theory using the N_up:N_dw implementation, from QcmPlab

[chunkmatc](https://github.com/zgimbutas/chunkmatc): high order layer potential evaluation library in R^2, solving the Laplace and Helmholtz equations, by Zydrunas Gimbutas 

[Clebsch-Gordan](https://github.com/JorgeG94/Clebsch-Gordan): simple program to calculate the Clebsch-Gordan coefficients, by Jorge Luis Gálvez Vallejo

[codata](https://github.com/MilanSkocic/codata): provides the codata constants 2010, 2014 and 2018, by Milan Skocic. The raw codata from http://physics.nist.gov/constants are parsed line by line where the columns name, value, uncertainty and unit are formatted to be conform to Fortran double precision. [pycodata](https://github.com/MilanSkocic/pycodata) is a Python wrapper.

[codyfortran](https://github.com/flackner/codyfortran): framework for simulating interacting quantum many-body systems, by Fabian Lackner. Designed to be flexible and versatile, it enables advanced simulations of fermionic, bosonic, and mixed quantum systems with customizable potential and interaction functions.

[CODE-GPSD-3D](https://github.com/mkmat/CODE-GPSD-3D): code associated with paper [Generalized geometric pore size distribution code GPSD-3D for periodic systems composed of monodisperse spheres](https://www.sciencedirect.com/science/article/pii/S0010465524001358), by Martin Kröger et al., <i>Computer Physics Communications</i> (2024)

[COLOSS](https://github.com/jinleiphys/COLOSS): program designed to address the scattering problem using a bound-state technique known as complex scaling, by Jin Lei. In this method, the oscillatory boundary conditions of the wave function are transformed into exponentially decaying ones, accommodating the long-range Coulomb interaction. Also [scatt2b](https://github.com/jinleiphys/scatt2b) to compute two body scattering problem in r-space, [fold](https://github.com/jinleiphys/fold), a single folding potential for A-9Be, and [inhomoR](https://github.com/jinleiphys/inhomoR), a code with Pierre Descouvemont to solve the inhomogeneous equations.

[Combined Optical and Maxwell-Bloch Equations (CoOMBE)](https://github.com/durham-qlm/CoOMBE): code associated with paper [CoOMBE: A suite of open-source programs for the integration of the optical Bloch equations and Maxwell-Bloch equations](https://www.sciencedirect.com/science/article/pii/S0010465524002972), by R. M. Potvliege and S. A. Wrathmall, <i>Computer Physics Communications</i> (2025)

[Computational Environment for Nuclear Structure (CENS)](https://github.com/ManyBodyPhysics/CENS): many-body codes developed by Morten Hjorth-Jensen and collaborators

[Constrained-Path-Quantum-Monte-Carlo](https://github.com/xiaobo-23/Constrained-Path-Quantum-Monte-Carlo): finite-temperature auxiliary-field quantum Monte Carlo (AFQMC) library with constrained-path formalism for controlling the fermionic sign problem in strongly correlated electron systems, by Bo Xiao

[CRYSTAL](https://github.com/srio/CRYSTAL): code for crystal diffraction in X-ray Oriented Programs (XOP) (perfect, bent, mosaic crystals in Bragg and Laue geometries), associated with paper [Simulation of X-ray diffraction profiles for bent anisotropic crystals](https://scripts.iucr.org/cgi-bin/paper?S1600576715002782), by M. Sanchez del Rio, N. Perez-Bocanegra, X. Shi, V. Honkimäki and L. Zhang, Journal of Applied Crystallography (2015). 48, 477-491

[d3q and thermal2](https://github.com/anharmonic/d3q): d3q computes fully ab-initio the anharmonic third-order dynamical matrix and the three-body force constants, and thermal2 manipulates 2-body and 3-body force constants to study vibrational properties of materials.

[DASH](https://github.com/ccdc-opensource/dash): versatile and interactive package for solving crystal structures from powder diffraction data, by Jason Christopher Cole et al. DASH solves structures by simulated annealing of structural models to indexed diffraction data and features a helpful wizard to guide the user through the entire structure solution process.

[DFermion](https://github.com/huangli712/DFermion): implements a dual fermion framework for general lattice model, together with the [iQIST](https://github.com/huangli712/iqist) package, by Li Huang

[dftatom: Routines for Radial Integration of Dirac, Schrödinger, and Poisson Equations](https://github.com/certik/dftatom): implements accurate and efficient radial Schrödinger and Dirac shooting-method solvers. Detailed description of methods, convergence and implementation is in the following article: Ondřej Čertík, John E. Pask, Jiří Vackář, dftatom: A robust and general Schrödinger and Dirac solver for atomic structure calculations, Computer Physics Communications, Volume 184, Issue 7, July 2013, Pages 1777-1791, ISSN 0010-4655, 10.1016/j.cpc.2013.02.014. Preprint: arXiv:1209.1752.

[DICEBOX](https://www-nds.iaea.org/dicebox/): OpenMP parallel version of [DICEBOX](https://www-nds.iaea.org/dicebox/) for capture on isolated resonances (energy-, spin- and parity-well defined initial state), by Stanislav Valenta and Jiri Kroll

[DielectricKit](https://github.com/wu2meng3/DielectricKit): high-performance computing toolkit to calculate and visualize polarizability and dielectric response function within the random-phase approximation, by Meng Wu.

[Driver-Database](https://github.com/QcmPlab/Driver-Database): collection of programs that solve problems using libraries from QcmPlab, including Dmft_ED for Exact Diagonalization based DMFT method, SlaveSpins for the Slave Spins method, and Lattice_ED for programs implementing lattice Exact Diagonalization

[Dr. Probe command-line tools (drprobe_clt)](https://github.com/ju-bar/drprobe_clt): CELSLC is a program to calculate object transmission functions to be used as phase gratings in a multislice algorithm for electron diffraction calculations. MSA is a program to calculate the diffraction of beam of probing electrons through a crystal. MSA is a program to calculate the diffraction of beam of probing electrons through a crystal.

[DSLEAP](https://github.com/Jonathan271828/DSLEAP): algorithms for determining lattice oscillations. [Reference](https://arxiv.org/abs/2101.06099): "Anharmonic lattice dynamics in large thermodynamic ensembles with machine-learning force fields: the breakdown of the phonon quasiparticle picture in CsPbBr3", by Jonathan Lahnsteiner and Menno Bokdam

[ebmb](https://github.com/janberges/ebmb): solve multiband Eliashberg equations of superconductivity, by Jan Berges

[EDRIXS](https://github.com/NSLS-II/edrixs): simulates RIXS spectra based on exact diagonalization (ED) for strongly correlated materials. Associated paper: [EDRIXS: An open source toolkit for simulating spectra of resonant inelastic x-ray scattering](https://www.sciencedirect.com/science/article/abs/pii/S0010465519301353), Y.L. Wang, G. Fabbris, M.P.M. Dean and G. Kotliar, Computer Physics Communications, 243, 151 (2019),

[electron-phonon Boltzmann transport (elphbolt)](https://github.com/nakib/elphbolt): Fortran 2018 code for solving the coupled electron and phonon Boltzmann transport equations (BTEs), by nakib. Using ab initio electron-phonon and phonon-phonon interactions and a fully wave vector and electron band/phonon branch resolved formulation of the BTEs, elphbolt can calculate the phonon and electronic thermal conductivities; electronic conductivity; phonon and electronic contributions to the thermopower; and effect of the mutual electron-phonon drag on the transport coefficients listed above.

[ElectroStatic Vlasov-Maxwell (ESVM)](https://github.com/michaeltouati/ESVM): 1D-1V Vlasov-Maxwell Fortran code parallelized using OpenMP and developed for an educational purpose as well as for testing linear finite volume numerical advection schemes such as the donor cell, the Lax-Wendroff, the beam warming or the Fromm method and non-linear ones such as the minmod, the superbee, the Van Leer, the MUSCL1 or the MUSCL2 method, by michaeltouati and nzeal

[ElVibRot-TnumTana](https://github.com/lauvergn/ElVibRot-TnumTana): general quantum dynamics code by lauvergn using curvilinear coordinates and a numerical kinetic energy operator to compute (i) Vibrational levels, intensities for floppy molecular system (ii) Wave-packet propagation with or without time dependent Hamiltonian (iii) Quantum gate and optimal control.

[EMUstack](https://github.com/bjornsturmberg/EMUstack): simulation package for calculating light propagation through multi-layered stacks of dispersive, lossy, nanostructured, optical media, by Bjorn Sturmberg. It implements a generalised scattering matrix method, which extends the physical intuition of thin film optics to complex structures.

[Equilipy](https://github.com/ORNL/Equilipy): Python package by Sunyong Kwon and Sam Reeve with Fortran backend that offers multicomponent multiphase equilibrium calculations based on the CALPHAD (CALculation of PHAse Diagram) approach. With a set of Gibbs energy description (Thermochemical database) and input conditions (Composition, temperature, pressure), equilibrium phase configureation, amount, composition, and thermochemical properties can be obtained.

[Esfahan Spin Simulation package (ESpinS)](https://github.com/nafiserb/ESpinS): Package for classical Monte-Carlo simulation of spin systems, by nafiserb. In ESpinS, the spin model hamiltonian of a spin system can be defined through the Heisenberg exchange, bi-quadratic, Dzyaloshinskii-Moriya, and single-ion interactions.

[Ether](https://github.com/mukkelian/Ether): based on the classical lattice model (Heisenberg, XYZ, etc.), Ether has been developed by Mukesh Kumar Sharma to study the thermodynamics of any crystal system by performing the basic Monte Carlo methods. Metropolis algorithm has been used to equate all the observables

[exocross](https://github.com/Trovemaster/exocross): Fortran 2003 code to generate molecular cross-sections using line lists in the ExoMol format, by Trovemaster

[Felix](https://github.com/WarwickMicroscopy/Felix): Bloch wave method diffraction pattern simulation software, from WarwickMicroscopy 

[FIDASIM: A Neutral Beam and Fast-ion Diagnostic Modeling Suite](https://github.com/D3DEnergetic/FIDASIM): code associated with [paper](https://infoscience.epfl.ch/record/279679?ln=en) "Progress in modelling fast-ion D-alpha spectra and neutral particle analyzer fluxes using FIDASIM", by Benedikt Geiger et al.

[Fingerprint](https://github.com/KrumaKruma/Fingerprint): computation of overlap matrix based fingerprints. The fingerprint vector contains the eigenvalues of the overlap matrix which is itself constructed from gaussian type orbitals.

[Flash-X-snia-stage](https://github.com/deanmtownsley/Flash-X-snia-stage): highly composable multiphysics software system that can be used to simulate physical phenomena in several scientific domains, by Dean Townsley et al. The Flash-X architecture has been redesigned to be compatible with increasingly heterogeneous hardware platforms.

[flex-general](https://github.com/johndeisz/flex-general): applies the Fluctuation Exchange Approximation (FLEX) to study superconductivity and magnetism in multiband tight-binding models, by John Deisz. [flex-stripes](https://github.com/johndeisz/flex-stripes) analyzes charge and magnetic stripe formation in one-band tight-binding models.

[FMM3D](https://github.com/flatironinstitute/FMM3D): compute N-body interactions governed by the Laplace and Helmholtz equations, to a specified precision, in three dimensions, on a multi-core shared-memory machine, from the Flatiron Institute

[fmm3dbie](https://github.com/fastalgorithms/fmm3dbie): FMM-accelerated boundary integral equation solvers that currently support high-order triangulation of smooth surfaces, from fastalgorithms

[Fortran Hierarchical Equations of Motion (FEOM)](https://github.com/ACHunt123/Feom): high-performance simulation package for open quantum system dynamics, implementing the Hierarchical Equations of Motion (HEOM), by ACHunt123. Built for speed and scalability, the core propagation engine is written in Fortran with highly optimized complex sparse matrix linear algebra, while providing a seamless Python frontend for automated environment setup, matrix generation, and execution.

[fort-fput](https://github.com/NotQuiteAwake/fort-fput): explores the [Fermi–Pasta–Ulam–Tsingou(FPUT) problem](https://en.wikipedia.org/wiki/Fermi%E2%80%93Pasta%E2%80%93Ulam%E2%80%93Tsingou_problem) in chaos theory by simulating a 1D chain with non-linear dynamics with symplectic integrators, by Jimmy Chen

[Fortran_Journey-Quantum-Mechanics](https://github.com/physarief78/FORTRAN_JOURNEY-Quantum-Mechanics): simulates quantum mechanics problems, such as the quantum harmonic oscillator (QHO), finite and infinite quantum well, and orbitals of the hydrogen atom, by Muhammad Arief Mulyana

[FortranRbSysVectors](https://github.com/ja72/FortranRbSysVectors): framework for solving systems of rigid bodies using vector mechanics, by John Alexiou. Also [RB_DiscreteMoserVeselov](https://github.com/ja72/RB_DiscreteMoserVeselov), implementing the Discrete Moser-Veselov (DMV) algorithms for the numerical solution of the equations of motion of the free rigid body, described in a 2006 [paper](https://iopscience.iop.org/article/10.1088/0305-4470/39/42/003) by Ernst Hairer and Gilles Vilmart.

[fortran_udunits2](https://github.com/mfvalin/fortran_udunits2): interface by mfvalin to the [libudunits2](https://www.unidata.ucar.edu/software/udunits/) C library from Unidata that provides for arithmetic manipulation of units and for conversion of numeric values between compatible units

[FourPhonon](https://github.com/FourPhonon/FourPhonon): extension module to ShengBTE for computing four-phonon scattering rates and thermal conductivity, by Zherui Han et al.

[fractal_optics_coreshell](https://github.com/storyofthewolf/fractal_optics_coreshell): code associated with the paper [Mean-field approximation of Mie scattering by fractal aggregates of identical spheres](https://opg.optica.org/ao/abstract.cfm?uri=ao-36-33-8791), by Robert Botet et al., <i>Applied Optics</i> (1997), modernized by Eric T. Wolf

[fresco](https://github.com/I-Thompson/fresco): scattering code for coupled-channels calculations, by I-Thompson. [Frescox](https://github.com/LLNL/Frescox) is an updated version.

[fundamental_constants](https://github.com/vmagnin/fundamental_constants): modules with the CODATA fundamental physical constants, generated by a Python script from the NIST website, by Vincent Magnin

[FuzzifiED_Fortran](https://github.com/FuzzifiED/FuzzifiED_Fortran): Fortran code in the Julia package [FuzzifiED](https://github.com/mankai-chow/FuzzifiED.jl) intended for exact diagonalisation (ED) calculations on fuzzy sphere, by Zheng Zhou et al.

[Generalized Spallation Model and Event Generator](https://github.com/lanl/generalized-spallation-model): composed of several sub-models, consisting primarily of the Standard and Modified Dubna Cascade Models (DCM), a Coalescence model, Preequilibrium model, and the GEM2 (Generalized Evaporation Model), being used for simulating compound Evaporation and fission, from Los Alamos National Laboratory.

[gensaw](https://github.com/mkmat/gensaw): code associated with paper [Efficient generation of self-avoiding, semiflexible rotational isomeric chain ensembles in bulk, in confined geometries, and on surfaces](https://www.sciencedirect.com/science/article/pii/S0010465521002885), by O. Weismantel et al., <i>Computer Physics Communications</i> (2022)

[GENEUS: General Non-Equilibrium Usadel Solver](https://github.com/jabirali/geneus): simulate general non-equilibrium superconductor/ferromagnet systems via the Usadel diffusion equation, by Jabir Ali Ouassou

[Green-Tea-](https://github.com/marcopala/Green-Tea-): Green's functions quantum transport solver based on ab-initio physical models, associated with paper [Unit cell restricted Bloch functions basis for first-principle transport models: Theory and application](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.045410), by M. G. Pala, P. Giannozzi, and D. Esseni, Phys. Rev. B 102, 2020

[GNI](https://github.com/ALRAKIK/GNI): Huckel matrix-based algorithm employed by this program computes the energy of a triangulene or a graphene nanoisland (GNI) by performing diagonalization, by Amer Alrakik

[Guided_Missile_Simulation](https://github.com/bgin/Guided_Missile_Simulation): Air-to-Air Missile Simulation written in modern Fortran, by bgin

[gz_heterostructure](https://github.com/GiacMazza/gz_heterostructure): dynamics in strongly correlated heterostructure, used for generating data published in the paper [Thermal dynamics and electronic temperature waves in layered correlated materials](https://www.nature.com/articles/s41467-021-27081-2), by Giacomo Mazza et al., Nature Communications (2021)

[he3lib](https://github.com/slazav/he3lib): provides constants and functions for various He3 properties, by Vladislav Zavjalov

[Heisenberg_code_sparse_csr_fortran](https://github.com/jjastrz14/Heisenberg_code_sparse_csr_fortran): Heisenberg spin models and entangleement entropy measurements, by Jakub Andrzej Jastrzebski and Maciej Bieniek

[honeycombinations](https://github.com/janberges/honeycombinations): simulates adsorbate structures on graphene via tight binding and Monte Carlo, by Jan Berges

[inverse-obstacle-scattering2d](https://github.com/flatironinstitute/inverse-obstacle-scattering2d): solves inverse obstacle scattering problems to recover the shape of the obstacle for sound soft, sound hard, and penetrable objects, by Manas Rachh and Travis Askham

[IrisFDTD-Academic](https://github.com/IrisFDTD/IrisFDTD-Academic): implements the Finite-Difference Time-Domain (FDTD) method. It is a "toy version" of the [IrisFDTD](https://github.com/IrisFDTD/IrisFDTD) program, a Maxwell’s equations solver in the field of computational electrodynamics for photonics and nanotechnology, by Sergio G Rodrigo.

[ISOTOPIA](https://github.com/arjankoning1/isotopia): software package for the prediction of radio-isotope production that uses cross sections from the IAEA medical isotope data library and the TENDL nuclear data library and calculates the radioactive yield as a function of irradiation time and other irradiation characteristics. An associated paper is [TENDL: Complete Nuclear Data Library for innovative Nuclear Science and Technology, Nuclear Data Sheets](https://www.sciencedirect.com/science/article/abs/pii/S009037521930002X), by Arjan Koning et al., Nuclear Data Sheets (2019).

[kmos](https://github.com/mhoffman/kmos): kMC on steroids: A vigorous attempt to make lattice kinetic Monte Carlo modelling easier, by mhoffman et al.

[Koko Optical Design Software (KODS)](https://github.com/dinosauria123/Koko): raytracing software for the design and analysis of optical imaging and illumination systems. Koko has evolved from the optics design program KDP-2 that was made open-source by its original developer James E. Klein.

[LibForQ-v1](https://github.com/jonasmaziero/LibForQ-v1): performs several numerical tasks one frequently needs when working in quantum information science, such as trace, partial trace, and partial transpose; entanglement, discord, and coherence quantifiers; Pauli group (PG), Generalized Gell Mann Matrices (GGMM), and Bloch vector and correlation matrix with GGMM, by Jonas Maziero

[libmbd](https://github.com/libmbd/libmbd): implements the many-body dispersion (MBD) method in several programming languages and frameworks. The Fortran implementation is the reference, most advanced implementation, with support for analytical gradients and distributed parallelism, and additional functionality beyond the MBD method itself. 

[libnegf](https://github.com/libnegf/libnegf): calculates Equilibrium and Non Equilibrium Green's Function in open systems and related quantities, within an efficient sparse iterative scheme. Associated paper: [Non-equilibrium Green's functions in density functional tight binding: method and applications](https://iopscience.iop.org/article/10.1088/1367-2630/10/6/065022/meta), by A Pecchia, G Penazzi, L Salvucci and A Di Carlo, 2008 New J. Phys. 10 065022

[libTNSP](https://github.com/Shaojun-Dong/libTNSP): code for paper [TNSPackage: A Fortran2003 library designed for tensor network state methods](https://www.sciencedirect.com/science/article/abs/pii/S001046551830078X), by Shaojun Dong et al., Computer Physics Communications, Volume 228, July 2018, Pages 163-177

[Linear Response Transport Centre (LinReTraCe)](https://github.com/LinReTraCe/LinReTraCe): package for the simulation of transport properties driven by carriers with finite lifetimes, associated with the paper [Prototypical many-body signatures in transport properties of semiconductors](https://arxiv.org/abs/2112.07604), by Matthias Pickem et al., Phys. Rev. B (2022)

[Los Alamos Crystal Cut (LCC)](https://github.com/lanl/LCC): simple crystal builder, an easy-to-use and easy-to-develop code to make crystal solid/shape and slabs from a crystal lattice, by Christian Negre

[libdlr](https://github.com/jasonkaye/libdlr): Fortran subroutines to build and work with the discrete Lehmann representation for single particle imaginary time Green's functions, as well as the stand-alone Python module pydlr implementing the same functionality, by Jason Kaye and Hugo U.R. Strand

[Linear Electromagnetic Oscillations in Plasmas with Arbitrary Rotationally-symmetric Distributions (LEOPARD)](https://github.com/pastfalk/LEOPARD): dispersion relation solver which can derive the frequencies and growth rates of electromagnetic waves with arbitrary propagation angle in homogeneous plasmas with an arbitrary number of particle species, by Patrick Astfalk. LEOPARD allows the computation of the (fully-kinetic) dielectric tensor components for both bi-Maxwellian or arbitrary gyrotropic velocity distributions. The implemented expressions for the dielectric tensor components are based on 'Kinetic Theory of Plasma Waves' by M. Brambilla (1998).

[LINVARIANT](https://github.com/PaulChern/LINVARIANT): universal model generator in the field of computational condensed matter physics, by Peng Chen et al. Using group theory, it mathematically models physical systems such as lattice, electron, spin and their coupling systems.

[MagTense](https://github.com/cmt-dtu-energy/MagTense): magnetostatic and a micromagnetism calculation framework, in Fortran with Matlab MEX and Python interfaces, by Kaspar Kirstein Nielsen et al.

[Maxwell Construction Solver](https://github.com/sorush-khajepor/MaxwellConstruction): finds the saturation pressure, vapor and liquid density at a saturation temperature (Tsat) for Van der Waals (VW), Peng-Robinson (PR), Redlich-Kwong (RK), Soave-Redlich-Kwong (SRK), Carnahan-Starling (CS). Associated paper: [Multipseudopotential interaction: A consistent study of cubic equations of state in lattice Boltzmann models](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.93.013303), by S. Khajepor and B. Chen, Physical Review E 93 (1), 013303 (2016)

[MC_GPU](https://github.com/evanoya/MC_GPU): GPU parallel Monte Carlo code for patchy particles with the model potential described in the paper [Programming patchy particles to form complex periodic structures](https://pubs.aip.org/aip/jcp/article-abstract/151/22/224506/198556/Programming-patchy-particles-to-form-complex), by D. Tracey et al., <i>The Journal of Chemical Physics</i> (2019)

[McPhase](https://github.com/mducle/mcphase): Mean-field monte-Carlo simulation program for magnetic PHASE diagrams and excitations, originally developed by Martin Rotter. McPhase uses the mean-field approximation to calculate magnetic structures and magnetic-field vs temperature phase diagrams from input files which specify the crystal structure of a magnetic material and the exchange interactions between the magnetic ions in this material.

[MDCM](https://github.com/MMunibas/MDCM): Machine learning code to fit Minimal Distributed Charge Models, by Mike Devereux et al.

[Methods-in-Computational-Physics](https://github.com/sureshparekh/Methods-in-Computational-Physics): codes for various methods used in computational physics, such as Monte Carlo, Verlet Algorithm, and Euler and Runge-Kutta algorithms for ordinary differential equations, by Suresh Parekh

[MolForge](https://github.com/LunghiGroup/MolForge): suite of codes using MPI for the simulation of quantum spin dynamics at the atomistic level, by Alessandro Lunghi. The codes are developed to readily interface with electronic structure codes and make it possible to predict spin decoherence and spin-phonon relaxation fully ab initio.

[molpop-cep](https://github.com/aasensio/molpop-cep): code for the exact solution of radiative transfer problems in multi-level atomic systems, by Andrés Asensio Ramos. The novel contribution of the code is that the radiative transfer equations is analytically integrated so that the final problem is reduced to the solution of a non- linear algebraic system of equations in the level populations.

[Monte-Carlo-Mixtures-of-Ellipsoids-Spherocylinders-Cylinders](https://github.com/LESC-Unicamp/Monte-Carlo-Mixtures-of-Ellipsoids-Spherocylinders-Cylinders): NVT/NPT-Monte Carlo algorithm designed to evaluate the thermodynamic behavior of mixtures of some hard convex bodies: ellipsoids of revolution, spherocylinders, and cylinders, by Nathan Barros de Souza and Luís Fernando Mercier Franco

[MP_tools](https://github.com/jkulda/MP_tools): fast generation of elastic and inelastic neutron and X-ray diffuse scattering intensity maps by non-uniform FFT, by Jiri Kulda

[NDO](https://github.com/Shaojun-Dong/NDO): code by Shaojun Dong to make computing Neural Density Operators (NDO) for quantum tomography straightforward, simple and fast

[Neural-Network-Quantum-States](https://github.com/acbbullock/Neural-Network-Quantum-States): machine learning demonstration of neural network quantum states, by acbbullock

[NuHamil-public](https://github.com/Takayuki-Miyagi/NuHamil-public): matrix elements of NN+3N interactions based on chiral effective field theory, by Takayuki Miyagi

[Numerical Electromagnics Code (NEC2)](https://github.com/yeti01/nec2): UNIX version of NEC2 Antenna Modeler adapted for use with modern computers.

[Numerical Reactive Gas-dynamics (NRG)](https://github.com/yakovenko-ivan/NRG): by Ivan Yakovenko

[Numerov](https://github.com/kuwahatakazuaki/Numerov): program that creates a wave function from a one-dimensional potential using the Numerov method, by kuwahatakazuaki

[octopus](https://github.com/octopus/octopus): ab initio virtual experimentation on electron/ion dynamics in external electromagnetic fields of arbitrary intensity, shape and frequency in a hopefully ever increasing range of system types, by M. A. L. Marques et al.

[OllinSphere-BiB](https://github.com/malcubi/OllinSphere-BiB): solves the Einstein evolution equations in spherical symmetry using a curvilinear version of the BSSN formulation for the 3+1 evolution equations, with different types of matter and different gauge conditions, by Miguel Alcubierre

[OpenCalphad](https://github.com/sundmanbo/opencalphad): thermodynamic software for calculation of multicomponent equilibria, property and phase diagrams and for database development, by Bo Sundman et al. It has a simple command line interface and an Application Software Interface (OCASI) for integration in simulation software. 

[Orbital-Dynamics](https://github.com/tomkimpson/Orbital-Dynamics): code for spin-orbital dynamics of spinning object on a curved spacetime, by Tom Kimpson

[pack3d](https://github.com/justin-c-burton/pack3d): makes mechanically stable packings of soft spheres in three dimensions, by Justin C. Burton. It places N spheres at random in a periodic cube at a chosen volume fraction, then takes them to the nearest minimum of the potential energy, using either FIRE (fast) or steepest descent (slow, but finds the inherent state of the random start).

[Parabolic two-band model Analyzer for Nonlinear electron Dynamics in Attosecond phenomena (PANDA)](https://github.com/shunsuke-sato/two_band_model): calculates electron dynamics and light-matter interactions, by Shunsuke A. Sato. It is based on a parabolic two-band model for electron structure and dynamics.

[Parallel Integral Discrete Ordinates Transport Solver (PIDOTS)](https://github.com/lanl/pidots): software application for studying an alternative iterative and parallel solution technique for linear, deterministic neutral-particle radiation transport, by Joe Zerr et al.

[particle_core](https://github.com/jannisteunissen/particle_core): collection of modules that make up the basic parts for a particle simulation, by Jannis Teunissen et al.

[PArticles and RAdiation MOnitor (Paramo)](https://github.com/altjerue/paramo): solves the Fokker-Planck equation and calculates synchrotron and inverse Compton emission, by Jesus M Rueda-Becerril

[paspro](https://github.com/paspro/Steam): library implementing the polynomials which compute the thermodynamic properties of steam on various boundary lines between regions according to the revised release on the IAPWS Industrial Formulation 1997 for the Thermodynamic Properties of Water and Steam ([IAPWS-IF97](http://iapws.org/relguide/IF97-Rev.html)), by Panos Asproulis

[PhaseChange](https://github.com/haghanire/PhaseChange): code associated with the paper [Phase-change modeling based on a novel conservative phase-field method](https://www.sciencedirect.com/science/article/abs/pii/S0021999121000036), by Reza Haghani-Hassan-Abadi et al., <i>Journal of Computational Physics</i> (2021)

[Phase Monte Carlo radiation transport (pMC)](https://github.com/lewisfish/pMC/): code by Lewis McMillan for paper [Imaging in thick samples, a phased Monte Carlo radiation transfer algorithm](https://www.spiedigitallibrary.org/journals/journal-of-biomedical-optics/volume-26/issue-09/096004/Imaging-in-thick-samples-a-phased-Monte-Carlo-radiation-transfer/10.1117/1.JBO.26.9.096004.full)

[Physical optics propagation through synchrotron radiation beamlines (PHASE)](https://github.com/flechsig/phase): tool for the optical design of synchrotron radiation beamlines, by Uwe Flechsig. It is based on analytic expressions for nonlinear transformation of beam coordinates across optical elements. Documented [here](https://www.helmholtz-berlin.de/forschung/oe/wi/undulators/arbeitsgebiete/phase_en.html)

[phtools](https://github.com/acammarat/phtools): pre- and post-processing tools for phonon-based calculations, by Antonio Cammarata. <b>Phonchar</b> Calculates the atomic character of phonon eigenvectors, <b>eigmap</b> calculates the map between different eigenvectors via scalar products, and <b>qpoints</b> extracts phonon eigenvectors and eigenvalues.

[py_FS](https://github.com/TheoWeinberger/py_FS): Python script for plotting Fermi surfaces in .bxsf format, calling the Fortran code Supercell K-space Extremal Area Finder (SKEAF), by Patrick Rourke

[PyGeTe](https://github.com/dquigley533/PyGeTe): implementation Fortran of the [Zipoli & Curioni many-body GeTe potential](https://iopscience.iop.org/article/10.1088/1367-2630/15/12/123006) optimised for Monte Carlo simulations in Python, by David Quigley

[PyHub](https://github.com/Quentin-Marecat/PyHub): easy-to-use, hybrid Python/Fortran package to solve efficiently the Fermi-Hubbard Model, by Quentin Marecat

[qdyn](https://github.com/PHOTOX/qdyn): program for N-dimensional numerical quantum propagation on a grid, by Jiri Janos, Jiri Suchan, and Petr Slavicek

[qmllib](https://github.com/qmlcode/qmllib): Python/Fortran toolkit for representation of molecules and solids for machine learning of properties of molecules and solids, by Anders Steen Christensen and Jimmy C. Kromann.

[Quantum Annealing Machine Emulator](https://github.com/camsenec/qa-emulator): quantum annealing simulation on SpinGlass model using Path Integral Monte Carlo method, by Tomoya Tanaka

[QuantumGeneralModule](https://github.com/l1Ha/QuantumGeneralModule): library for quantum dynamics, including discrete variable representation (DVR), split-operator and Krylov wavepacket propagation, quantum scattering, high-harmonic generation, nonadiabatic dynamics, and molecular rovibrational calculations, by Hao Li. Includes a companion Python analysis package and supports OpenMP and optional GPU acceleration.

[quasielasticbayes](https://github.com/mantidproject/quasielasticbayes): Python wrappers by Rob Applin et al. for Fortran routines that perform Bayesian analysis on quasi-elastic neutron-scattering data, originally by Devinder Sivia

[raytracer_3D](https://github.com/ceden/raytracer_3D): simulates the radiative energy transfer equation for internal gravity waves in 6 dimensions, by ceden

[RESONANCETABLES](https://github.com/arjankoning1/resonancetables): software package to unify databases for thermal cross sections, resonance integrals, MACS and other average resonance parameters, associated with the paper [A statistical analysis of evaluated neutron resonances with TARES for JEFF-3.3, JENDL-4.0, ENDF/B-VIII.0 and TENDL-2019](https://www.sciencedirect.com/science/article/abs/pii/S0090375219300705), by D. Rochman, A.J. Koning, and J.-Ch. Sublet, Nuclear Data Sheets (2020).

[SB](https://github.com/Dmitry-Skachkov/SB): code associated with paper [First-principles theory for Schottky barrier physics](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.104.045429), by Dmitry Skachkov et al., <i>Physical Review B</i> (2021)

[scadyn](https://github.com/jherrane/scadyn): code for scattering dynamics calculations, which utilizes a volume integral equation solution for the T-matrices of non-spherical scatterers, by Joonas Herranen. The main motivations for the development of this code are the study of grain alignment dynamics in interstellar environments and optical tweezers and traps.

[Scalable Ab-initio Light–Matter simulator for Optics and Nanoscience (SALMON)](https://github.com/SALMON-TDDFT/SALMON2): software based on first-principles time-dependent density functional theory to describe optical responses and electron dynamics in matters induced by light electromagnetic fields, by Shunsuke Yamada et al.

[semba-fdtd](https://github.com/salvaugres/semba-fdtd): parallel Finite-Difference Time-Domain (FDTD) simulator. An associated paper is Miguel Ruiz Cabello, Maksims Abalenkovs, Luis Diaz Angulo, Clemente Cobos Sanchez, Franco Moglie, Salvador Gonzalez Garcia, [Performance of parallel FDTD method for shared- and distributed-memory architectures: Application to bioelectromagnetics](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0238115), PLOS ONE 15(9): e0238115, 2020 https://doi.org/10.1371/journal.pone.0238115

[Semi-Lagrangian Library (SeLaLib)](https://github.com/selalib/selalib): modular library for kinetic and gyrokinetic simulations of plasmas in fusion energy devices

[SENSMG](https://github.com/jafavorite/SENSMG): Sensitivities of Neutron Reaction Rates, Reaction-Rate Ratios, Leakage, keff, and α Using PARTISN, by jafavorite

[shadow3](https://github.com/oasys-kit/shadow3): ray tracing code for modeling optical systems, targeted to synchrotron radiation beamlines, with unique features for designing X-ray optical systems. Associated paper: M. Sanchez del Rio, N. Canestrari, F. Jiang and F. Cerrina [SHADOW3: a new version of the synchrotron X-ray optics modelling package](https://pubmed.ncbi.nlm.nih.gov/21862849/), Journal of Synchrotron Radiation Volume 18, Part 5 (2011)

[ShengBTE](https://github.com/wxmwy/ShengBTE): solver for the Boltzmann transport equation for phonons, by Wu Li et al.

[SHG__Second_Harmonic_Generation](https://github.com/Mostafa-M-Rezaee/SHG__Second_Harmonic_Generation): addressing thermal effects in Second Harmonic Generation (SHG), by Mostafa Rezaee and Max Ghadri. Also contains a Fortran tutorial.

[signedMCRT](https://github.com/lewisfish/signedMCRT): use of signed distance fields in Monte Carlo Radiative Transfer, by Lewis McMillan. This allows modelling of smooth surfaces without the need to use triangle or similar meshes.

[simmsus](https://github.com/lcec-unb/simmsus): code that simulates the motion of a system of interacting particles, initially developed for studying the physics of magnetic spherical particles in suspensions in order to better understand the properties of magnetic fluids (ferrofluids), by Rafael Gabler Gontijo and Ciro Alegretti

[SIMulated PHONon topologY (simphony)](https://github.com/fballestermacia/simphony): adapts the Wannier orbital formalism to the calculation of topological properties of phonon systems, with emphasis on polar materials, i.e., in the case of Longitudinal Optical-Transverse Optical (LO-TO) splitting, by Francesc Ballester

[Single-particle IMage Processing Linux Engine (SIMPLE)](https://github.com/hael/SIMPLE): package for analysis of cryogenic transmission electron microscopy (cryo-EM) movies of single-particles (Single-Particle Analysis, SPA), by Hans Elmlund et al.

[SM-FMM](https://github.com/lanl/SM-FMM): solid mechanics fast multipole method based on elastic Green's function and accelerated using FFTs, by Miroslav Zecevic

[SNAP](https://github.com/lanl/SNAP): proxy application to model the performance of a modern discrete ordinates neutral particle transport application, from LANL

[Solid state Task Constructor (SsTC)](https://github.com/irukoa/SsTC): high-perfomance computing oriented library to create integration and sampling tasks in the BZ of a crystal for k-dependent functions, by Álvaro R. Puente-Uriona. [SsTC_driver](https://github.com/irukoa/SsTC_driver) is a backend for SsTC.

[SOURCES4D](https://github.com/lanl/SOURCES4D): code for computing neutron source rates and spectra from spontaneous fission (including delayed neutrons) and (alpha,n) reactions in homogeneous materials and (alpha,n) reactions in single-interface and two-interface geometries, by W. B. Wilson et al.

[sparse-ir-fortran](https://github.com/SpM-lab/sparse-ir-fortran): interface for sparse-ir, a library providing routines for constructing and working with the intermediate representation of correlation functions, by Hitoshi Mori et al.

[SPECTRA-PKA](https://github.com/fispact/SPECTRA-PKA): calculates the expected primary knock-on atom (PKA) spectra for a given target nuclide under neutron or charged particle irradiation, by Mark Gilbert and Michael Fleming. NJOY-processed recoil matrices must be provided as the input nuclear data for each nuclide and reaction channel of interest. 

[Spherical-Coordinate Implicit Derivatives time-dependent Schroedinger equation (SCID-TDSE)](https://github.com/MBI-Theory/scid-tdse): numerical solution of TDSE for a one-electron atom subject to a laser field, by Serguei Patchkovskii. TDSE is solved in spherical coordinates, with the laser field treated in the velocity-gauge dipole approximation.

[SSMF](https://github.com/JosePizarro3/SSMF): code for the Slave-Spin Mean-Field (SSMF) approach, a methodology based on solving the Hubbard-Kanamori model based on tight-bindings to obtain the orbital quasiparticle weights and occupations, by Jose M. Pizarro

[streamer_1d](https://github.com/jannisteunissen/streamer_1d): 1D discharge simulations with a particle-in-cell or fluid model, by Jannis Teunissen

[Symplectic Integration Methods for Particle Loss Estimation (SIMPLE)](https://github.com/itpplasma/SIMPLE): computes statistical losses of guiding-center orbits for particles of given mass, charge and energy from the volume of 3D magnetic configurations, by Christopher Albert et al. Orbits are traced via a symplectic integrator that guarantees conservation of invariants of motion within fixed bounds over long integration periods. 

[TALYS](https://github.com/arjankoning1/talys): code associated with paper [TALYS: modeling of nuclear reactions](https://link.springer.com/article/10.1140/epja/s10050-023-01034-3), by Arjan Koning, Stephane Hilaire and Stephane Goriely, European Journal of Physics A59 (2023)

[taurus_mix](https://github.com/project-taurus/taurus_mix): code to perform the configuration mixing of symmetry-projected reference states by solving the Hill-Wheeler-Griffin generalized eigenvalue equation, from project-taurus

[tbcode](https://github.com/srigas/tbcode): simulate the effects of impurities embedded in or adsorbed on superconducting hosts, by srigas

[TemkinPoetParallel](https://github.com/afrapic/TemkinPoetParallel): solves the scattering problem (electron-Hydrogen atom) in the Temkin-Poet model using MPI, by Ana Laura Frapiccini

[Temperature Dependent Effective Potentials (TDEP)](https://github.com/tdep-developers/tdep): tools to build accurate model Hamiltonians for finite temperature lattice dynamics from first principles, associated with a [paper](https://joss.theoj.org/papers/10.21105/joss.06150) by Florian Knoop et al. in the Journal of Open Source Software

[Themis](https://github.com/colombarifm/themis): statistical mechanics software designed to obtain the association thermodynamics of two structures (ions, molecules, crystals, nanoparticles, etc), by colombarifm. It generates a configurational partition function by systematically sampling the phase space using discrete grids to perform translations and rotations of one structure around another.

[Thomson](https://github.com/ALRAKIK/Thomson): solves the Thomson problem in Clifford tori for one, two and three dimension, by Amer Alrakik. The Thomson problem is a classic problem in physics and mathematics that deals with finding the minimum energy configuration of a collection of point charges (electrons) on the surface of a sphere. 

[THOx](https://github.com/MarioGomezRamos/THOx): Continuum Discretized Coupled-Channels code for two-body projectiles, with the possibility of including core and target excitations, from the Nuclear Theory Group of the University of Seville

[TimeDependentSchrodingerHydrogen](https://github.com/afrapic/TimeDependentSchrodingerHydrogen): solves the Time Dependent Schrodinger equation for hydrogen encapsulated in fullerene interacting with a laser field, by Ana Laura Frapiccini

[T-matrix for Electromagnetic Radiation with Multiple Scatterers (TERMS)](https://github.com/nano-optics/terms): simulates the near-field and far-field optical properties of collections of particles, by Dmitri Schebarchov et al. TERMS solves rigorously the Maxwell equations via the superposition T-matrix method, where incident and scattered fields are decomposed into a basis of multipolar electric and magnetic spherical waves.

[TransOpt](https://github.com/yangjio4849/TransOpt): enables VASP users to calculate electrical transport properties (Seebeck coefficients, electrical conductivities, and electronic thermal conductivities) by using the momentum matrix method or the derivative method as adopted in BoltzTrap, by yangjio4849. Also [TTEP](https://github.com/yangjio4849/TTEP), a code for efficient calculation of the thermal transport from the constant electron-phonon coupling approximation

[Treecode-Accelerated Boundary Integral Poisson-Boltzmann (TABI-PB) solver](https://github.com/gengwh/TABI-PB): employs a well-conditioned boundary integral formulation for the electrostatic potential and its normal derivative on the molecular surface. Associated paper: J. Chen and W. Geng, [On preconditioning the treecode-accelerated boundary integral (TABI) Poisson-Boltzmann solver](https://www.sciencedirect.com/science/article/pii/S0021999118304728), J. Comput. Phys., 373, 750-762 (2018).

[turbogap](https://github.com/mcaroba/turbogap): efficiently and accurately builds many-body atomic descriptors and carry out other related computations employed in machine-learning approaches to atomistic modeling, such as to run molecular dynamics simulations, by mcaroba

[UncertRadio](https://github.com/OpenBfS/UncertRadio): software for determining characteristic limits in accordance to [ISO 11929](https://www.iso.org/standard/69581.html) for radioactivity measurements, by Florian Ober and Marco Lechner

[Universal Fieldline Tracer (UFiT)](https://github.com/Valentin-Aslanyan/UFiT): traces magnetic field lines in a range of magnetic geometries, by Val Aslanyan

[unrestricted_hartree_fock](https://github.com/xiaobo-23/unrestricted_hartree_fock): unrestricted Hartree-Fock solutions to the Hubbard model at finite-temperature in a grand canonical ensemble, by xiaobo-23

[Unstructured Mesh Transport (UMT)](https://github.com/LLNL/UMT): LLNL ASC proxy application (mini-app) that solves a thermal radiative transport equation using discrete ordinates (Sn). It utilizes an upstream corner balance method to compute the solution to the Boltzmann transport equation on unstructured spatial grids.

[Uppsala Atomistic Spin Dynamics software (UppASD)](https://github.com/UppASD/UppASD): simulation suite to study magnetization dynamics by means of the atomistic version of the Landau-Lifshitz-Gilbert (LLG) equation, by Anders Bergman et al. Related book: [Atomistic Spin Dynamics: Foundations and Applications](https://global.oup.com/academic/product/atomistic-spin-dynamics-9780198788669?cc=us&lang=en&)

[v2qgt](https://github.com/yutqian/v2qgt): provides an efficient tool for calculating the quantum geometric tensor (QGT) directly from DFT calculations, by yutqian. The code is based on VASPBERRY but includes important fixes and enhancements and extends functionality to support both 2D and 3D materials.

[VASPBERRY](https://github.com/Infant83/VASPBERRY): Berry curvature and Chern number calculations with the output (WAVECAR) of VASP code, by Hyun-Jung Kim. VASPBERRY is written for the post-processing purpose of the VASP outputs, i.e., WAVECAR the Bloch wavefunction information.

[vdist-solver-fortran](https://github.com/Nkzono99/vdist-solver-fortran): velocity distribution function solver for Python, calling Fortran, using Liouville's theorem, by Nkzono99

[VicsekSimulation](https://github.com/santinoacco/VicsekSimulation): Fortran & Python based simulation of a self-propelled particles system

[vmf90](https://github.com/pdebuyl/vmf90): software for the numerical resolution of the Vlasov equation for mean-field systems, currently the Hamiltonian Mean-Field model and the Colson-Bonifacio model for the free electron laser. An associated paper is [The vmf90 program for the numerical resolution of the Vlasov equation for mean-field systems](https://www.sciencedirect.com/science/article/abs/pii/S0010465514000848), by Pierre de Buyl, <i>Computer Physics Communications</i> (2014).

[wannchi](https://github.com/ccao/wannchi): calculates susceptibility using Wannier functions, by Chao Cao et al. RPA and self-energy correction is currently under internal tests.

[WannierTools](https://github.com/quanshengwu/wannier_tools): package for novel topological materials, by QuanSheng Wu et al.

[WFTEM3D](https://github.com/Dr-Li-Fei/WFTEM3D): 3D finite-difference transient electromagnetic modeling software. An associated paper is [3D finite-difference transient electromagnetic modeling with a whole-space initial field](https://pubs.geoscienceworld.org/seg/geophysics/article-abstract/88/3/F15/622160/3D-finite-difference-transient-electromagnetic), by Fei Li and Jiulong Cheng, <i>Geophysics</i> (2023).

[wignerSymbols](https://github.com/joeydumont/wignerSymbols): C++ library to compute the Wigner 3j- and 6j- symbols with Fortran backend, by Joey Dumont et al. A related paper is [Recursive evaluation of 3j and 6j coefficients](https://www.sciencedirect.com/science/article/abs/pii/0010465576900588), by K. Schulten and R.G. Gordon, Computer Physics Communications (1976).

[w2dynamics](https://github.com/w2dynamics/w2dynamics): continuous-time hybridization-expansion Monte Carlo code for calculating n-particle Green's functions of the Anderson impurity model and within dynamical mean-field theory, by Markus Wallerberger et al.

[X-ray-induced Thermal And Nonthermal Transitions (XTANT-3)](https://github.com/N-Medvedev/XTANT-3): An associated paper is [Electron-phonon coupling in metals at high electronic temperatures](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.064302), by N. Medvedev and I. Milov, Phys. Rev. B. (2020)

[Zoa Optical Analysis](https://github.com/jnez137/zoa): cross-platform optical design and analysis tool, by jnez13. It is built on [KDP-2](http://www.ecalculations.com/)  with the primary change being to migrate the UI from using a commercial GUI toolset to gtk4 via the gtk-fortran language binding, so that it can be built and run using open source software.

## Quantum Chemistry and Electronic Structure
[abinit](https://github.com/abinit/abinit): atomic-scale simulation software suite

[Abinitio DGA](https://github.com/AbinitioDGA/ADGA): implementation of a DGA approach for electronic structure calculations of materials, by Matthias Pickem. It allows the inclusion of non-local correlations beyond DMFT and the calculation of momentum-dependent susceptibilities.

[A Fortran Electronic Structure Programme (AFESP)](https://github.com/brianz98/A-Fortran-Electronic-Structure-Programme): project based on the [Crawford Group's C++ Programming Tutorial in Chemistry](https://github.com/CrawfordGroup/ProgrammingProjects), but written in Fortran, by Kirk Pearce et al. The end goal of this project will be performing HF, MP2, CCSD, and CCSD(T), as per the original tutorial, but with additional support for multicore processors (modern CPUs, GPUs).

[amdkiit](https://github.com/AMDKIIT/amdkiit): density functional theory program package based on plane-wave basis sets for performing ab initio molecular dynamics at higher rungs of density functionals, by Paramita Ghosh et al.

[APOST3D](https://github.com/mgimferrer/APOST3D): chemical concepts from wave function analysis. An associated paper is [Overlap populations, bond orders and valences for 'fuzzy' atoms](https://www.sciencedirect.com/science/article/abs/pii/S0009261403020220), by I. Mayer and P. Salvador, Chemical Physics Letters (2004).

[Atomic Energy NETwork (aenet)](https://github.com/atomisticnet/aenet): collection of tools for the construction and application of atomic interaction potentials based on artificial neural networks (ANN), by Nongnuch Artrith and Alexander Urban. The ænet code allows the accurate interpolation of structural energies, e.g., from electronic structure calculations, using ANNs. [ænet-PyTorch](https://github.com/atomisticnet/aenet-PyTorch) is an extension of that code to allow GPU-support for the training process of ænet, substituting the train.x training step.

[Atoms and Molecules with Quantum Monte Carlo (Amolqc)](https://github.com/luechow-group/Amolqc): electronic structure calculations with quantum Monte Carlo (QMC), from Lüchow Group. The code features strong multideterminant and optimization capabilities.

[atomistica](https://github.com/Atomistica/atomistica): library of interatomic potentials, including empirical potentials and non-orthogonal tight-binding. It is designed to be plugged into different simulation environments.

[bands4vasp](https://github.com/QuantumMaterialsModelling/bands4vasp): post processing package for the analysis of unfolded eigenstates in VASP, and much more: band structures, 2D and 3D Fermi surfaces, Fermi vectors and spectral functions, by David Dirnberger and Michele Reticcioli

[bandup](https://github.com/band-unfolding/bandup): Band Unfolding code for Plane-wave based calculations

[BDD](https://github.com/schuurman-group/BDD): tools for the construction of vibronic coupling Hamiltonians using block diagonalisation diabatisation, by
schuurman-group. Also [General Reference Configuration Interaction package (GRACI)](https://github.com/schuurman-group/graci), [chebytools](https://github.com/schuurman-group/chebytools) for spectrum simulation using Chebyshev order-domain autocorrelation functions, and [csf2det](https://github.com/schuurman-group/csf2det), a program to convert configuration interaction (CI) wavefunctions in configuration state function (CSF) to determinant basis.

[beyond-rpa](https://github.com/modrzejewski/beyond-rpa): correlated, nonperturbative electronic structure calculations based on diagrammatic techniques: the random-phase approximation and related higher-level theories. An associated paper is [Random Phase Approximation Applied to Many-Body Noncovalent Systems](https://pubs.acs.org/doi/abs/10.1021/acs.jctc.9b00979), by Marcin Modrzejewski et al., Journal of Chemical Theory and Computation (2019).

[Behler-Parrinello neural NETwork potential (BPNET)](https://github.com/cometscome/BPNET): implementation of machine learning potential construction, using modern Fortran for high-performance computation and Julia (under development) for flexible model training, by Yuki Nagai

[b-spline-two-e](https://github.com/edvinolo/b-spline-two-e): computes matrix elements for non-relativistic, two-electron atoms using B-spline orbitals, by Edvin Olofsson

[bsprvse](https://github.com/banana-bred/bsprvse): solves the (ro)vibrational Schödinger Equation with a basis of B-splines, optionally with a complex absorbing potential, by banana-bred

[bzint](https://github.com/tiberlab/bzint): simple library for the analytic evaluation of integrals of the delta and Heavyside functions in a simplicial tesselation of the Brillouin zone, by Matthias Auf der Maur. An associated paper is "Analytic quadratic integration over the two dimensional Brillouin zone", by G. Wiesenekker et al., <i>J. Phys. C: Solid State Phys.</i> (1988).

[cct3](https://github.com/piecuch-group/cct3): plugin to [PSI4](https://psicode.org/) capable of executing a number of closed- and open-shell coupled-cluster (CC) calculations with up to triply excited (T3) clusters, by J. Emiliano Deustua et al.

[CDMFT-MOTT-ZEROS](https://github.com/lcrippa/CDMFT-MOTT-ZEROS): Lanczos based solver for the Cluster Dynamical Mean-Field Theory, as used for the numerical calculations in the paper [Mott insulators with boundary zeros](https://www.nature.com/articles/s41467-023-42773-7), by Niklas Wagner et al., Nature Communications (2023)

[cis_nto](https://github.com/marin-sapunar/cis_nto): calculates overlap matrices between sets of wave functions calculated at different geometries, using different atomic basis sets or different electronic structure methods. An associated paper is [Efficient update of determinants for many-electron wave function overlaps](https://www.sciencedirect.com/science/article/abs/pii/S0010465520302459), by P. Alonso-Jordá et al., Comput. Phys. Commun. (2021).

[CONQUEST](https://github.com/OrderN/CONQUEST-release): density functional theory (DFT) code designed for large-scale calculations, with excellent parallelisation, by David Bowler et al. It gives a consistent, exact diagonalisation approach for systems from 1 to 10,000+ atoms, and brings the possibility of linear scaling calculations on over 1,000,000 atoms.

[Cornell-Holland Ab-initio Materials Package (CHAMP)](https://github.com/QMC-Cornell/CHAMP): quantum Monte Carlo suite of programs for electronic structure calculations on a variety of systems (atoms, molecules, clusters, solids and nanostructures) principally by Cyrus Umrigar, Claudia Filippi, Julien Toulouse et al.

[cp2k](https://github.com/cp2k/cp2k): quantum chemistry and solid state physics software package that can perform atomistic simulations of solid state, liquid, molecular, periodic, material, crystal, and biological systems

[DAMQT](https://github.com/anmolecule/DAMQT): cross platform GUI-enabled package for fast and efficient analysis of molecular electron density, electrostatic potential, molecular orbitals and much more, by Jaime Fernández Rico et al.

[ddX](https://github.com/ACoM-Computational-Mathematics/ddX): package for continuum solvation models based on the domain decomposition paradigm. It contains a common interface for the three different methods ddCOSMO, ddPCM and ddLPB for the numerical solution to the COSMO, PCM and LPB solvation models, by mnottoli et al.

[dftbplus](https://github.com/dftbplus/dftbplus): DFTB+ general package for performing fast atomistic simulations

[dftd4](https://github.com/dftd4/dftd4): Generally Applicable Atomic-Charge Dependent London Dispersion Correction

[dirac_caspt2](https://github.com/RQC-HU/dirac_caspt2): performs the second order multi-configuration perturbation calculation using the IVO/CASCI/CASPT2 or IVO/RASCI/RASPT2 method with 1- and 2-electron integrals obtained from the [DIRAC](http://diracprogram.org/doku.php) calculation, by Kohei Noda et al.

[Dissociative Recombination and Photo-Ionization (DRIP)](https://github.com/banana-bred/DRIP): code used to study dissociative recombination, but the framework upon which it is based allows for the calculation of RVE/PI cross sections and reaction rate coefficients, by banana-bred

[DyNaMol](https://github.com/spindynamics/DyNaMol): simulation package for the simulation of magnetic materials developed at the French Alternative Energies and Atomic Energy Commission. DyNaMol is designed to provide a community standard tool for ab initio simulations of magnetic materials with high performance and an easy-to-use interface.

[ecalj — a package for the first-principles electronic structure calculations](https://github.com/tkotani/ecalj): quasiparticle self-consistent GW method in the PMT method (LAPW+LMTO+Lo), by tkotani and nim-hrkn

[EDIpack](https://github.com/QcmPlab/EDIpack): Lanczos-based solver for generic quantum impurity models exploiting distributed memory MPI parallelisation, from QcmPlab. Related is [EDlattice](https://github.com/QcmPlab/EDlattice), a parallel Exact Diagonalization algorithm for interacting electrons on a lattice.

[EDMFTF](https://github.com/ru-ccmt/EDMFTF): code for DFT+Embedded Dynamical Mean Field Theory. An associated paper is [Dynamical mean-field theory within the full-potential methods: Electronic structure of CeIrIn5, CeCoIn5, and CeRhIn5](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.81.195107), by Kristjan Haule et al., Phys. Rev. B (2010).

[ELectronic Structure Infrastructure (elsi)](https://github.com/ElectronicStructureLibrary/elsi-interface): provides and enhances scalable, open-source software library solutions for electronic structure calculations in materials science, condensed matter physics, chemistry, and many other fields. ELSI focuses on methods that solve or circumvent eigenvalue problems in electronic structure theory. The ELSI infrastructure should also be useful for other challenging eigenvalue problems.

[Electronic Structure to k(T,P) (EStokTP)](https://github.com/EStokTP/EStokTP): generates rate constants relying on calls to external codes to perform electronic structure calculations and master equation simulations, by Carlo Cavallotti et al.

[EMPM_MPI](https://github.com/knappf/EMPM_MPI): codes for TDA, 2 and 3 -phonon diagonalization of nuclear Hamiltonian within Equation-of-motion Phonon Method, by knappf

[EMPM_MPI_NO](https://github.com/knappf/EMPM_MPI_NO): codes for TDA, 2 and 3 -phonon diagonalization of nuclear Hamiltonian within Equation-of-motion Phonon Method, by knappf. Natural orbital basis version.

[Environ](https://github.com/environ-developers/Environ): computational library aimed at introducing environment effects into atomistic first-principles simulations, in particular for applications in surface science and materials design

[exciting](https://github.com/exciting/exciting): all-electron full-potential computer package for first-principles calculations, based on (linearized) augmented planewave + local orbital [(L)APW+lo] methods, by Stephan Sagmeister. This family of basis sets is known as the most precise numerical scheme to solve the Kohn-Sham equations of density-functional theory (DFT), reaching up to micro-Hartree precision.

[eXternal OPTimizer for quantum chemistry (XOPT)](https://github.com/hokru/xopt): robust optimizer for quantum chemical and semi-empirical method that is suitable for large and complex molecules, by Holger Kruse

[feff10](https://github.com/times-software/feff10): ab initio multiple-scattering code for calculations of excitation spectra and electronic structure, from times-software. It is based on a real space Green's function approach that includes a screened core-hole, inelastic losses and self-energy shifts, and Debye-Waller factors.

[Finite Element Solvers for Atomic Structure Calculations (featom)](https://github.com/atomic-solvers/featom): library implementing accurate and efficient radial Schrödinger and Dirac finite element solvers, by Ondřej Čertík, Rohit Goswami, and Isuru Fernando. The formulation admits general potentials and meshes: uniform, exponential, or other.

[Full-potential Linearized Augmented Plane Wave code (FLEUR)](https://github.com/JuDFTteam/FLEUR): FLAPW (full-potential linearized augmented planewave) code, based on density-functional theory, from JuDFTteam. The FLAPW-Method is an all-electron method which within density functional theory is universally applicable to all atoms of the periodic table and to systems with compact as well as open structures.

[fold2Bloch](https://github.com/rubel75/fold2Bloch-Wien2k): unfolding of first-principle electronic band structure obtained with WIEN2k DFT-(L)APW code, by Anton Bokhanchuk et al.

[ffr-PWDFT](https://github.com/f-fathurrahman/ffr-PWDFT): poor man's program in simple Fortran 90 to carry out electronic structure calculations based on plane wave basis set and pseudopotential, by Fadjar Fathurrahman

[ffr-LFDFT](https://github.com/f-fathurrahman/ffr-LFDFT): solves electronic structure problems based on density functional theory (DFT) and Kohn-Sham equations using Lagrange basis functions, by Fadjar Fathurrahman

[FLOSIC2020](https://github.com/FLOSIC/PublicRelease_2020): performs self-interaction corrected (SIC) density functional approximation calculations, by Duyen Nguyen et al. Fermi Löwdin orbital implementation of Perdew-Zunger SIC scheme is used in the software.

[FretLab](https://github.com/pgrobasillobre/FretLab): high-performance computational tool designed to compute electronic energy transfer (EET) rates, by Pablo Grobas Illobre

[GAMMCOR](https://github.com/pernalk/GAMMCOR): [electron correlation and molecular interaction calculations](https://trex-coe.eu/sites/default/files/Webinar_Feb2023/TREX%20Code%20-%20GAMMCOR_Kasia%20Pernal.pdf), by K. Pernal et al.

[gammcor-integrals](https://github.com/modrzejewski/gammcor-integrals): molecular integrals library by Marcin Modrzejewski and Michał Hapka for the Gammcor code

[General Contraction Code (GeCCo-public)](https://github.com/ak-ustutt/GeCCo-public): implements the internally contracted multireference theory, by Andreas Koehn et al. In addition, it also provides arbitrary order coupled-cluster calculations (for closed-shell cases) and explicitly correlated methods.

[General Quantum Chemistry Properties Grabber (gpg)](https://github.com/lukaswittmann/gpg): obtains a wide range of properties, including molecular geometries, electronic energies, dipole moments, vibrational frequencies, from the output files of popular quantum chemistry software packages, including ORCA, Qchem and Turbomole, by Lukas Wittmann

[Geometrical Counter-Poise Correction (gcp)](https://github.com/grimme-lab/gcp): an associated paper is [A geometrical correction for the inter- and intra-molecular basis set superposition error in Hartree-Fock and density functional theory calculations for large systems](https://pubs.aip.org/aip/jcp/article-abstract/136/15/154101/941628/A-geometrical-correction-for-the-inter-and-intra), by Holger Kruse and Stefan Grimme, Journal of Chemical Physics (2012)

[gfn0](https://github.com/pprcht/gfn0): stand-alone implementation of the GFN0-xTB method, described in preprint [A Robust Non-Self-Consistent Tight-Binding Quantum Chemistry Method for large Molecules](https://chemrxiv.org/engage/chemrxiv/article-details/60c742abbdbb890c7ba3851a) (2019), by Philipp Pracht, Eike Caldeweyher, Sebastian Ehlert, and Stefan Grimme 

[H2-PolarizabilityMatrixElements](https://github.com/ankit7540/H2-PolarizabilityMatrixElements): Fortran and Python code associated with paper "Polarizability tensor invariants of H2, HD, and D2", by Raj, A., Hamaguchi, H., and Witek, H. A., Journal of Chemical Physics 148, 104308 (2018)

[HANDE](https://github.com/hande-qmc/hande): efficient, highly parallel code for stochastic quantum chemistry. It can be used both as a standalone program or (optionally) as a library from an existing quantum chemistry code.

[hartree-fock](https://github.com/lukaswittmann/hartree-fock): simple implementation of the Hartree-Fock algorithm, by Lukas Wittmann. STO-nG basis sets are used, which are generated from Slater exponents given in the input file. Some parts like the input reader and straightforward functions were taken from Marvin Friede's [hartree-fock](https://github.com/marvinfriede/hartree-fock) implementation. 

[Hefei Order-N Packages for Ab initio Simulations (HONPAS)](https://github.com/xmqin/HONPAS): ab-initio electronic structure calculation software package for linear scaling first-principles density functional theory (DFT) calculations of large-scale systems with standard norm-conserving pseudopotentials and numerical atomic orbitals (NAOs) under the periodic boundary conditions, by xmqin

[HF-INTEGRALS](https://github.com/CloudChemScientific/HF-INTEGRALS): integration of Gaussian Type Orbitals (GTO) for Hartree-Fock Calculation, using co-arrays, from CloudChemScientific. The integral package was originally obtained from [NWChem](https://github.com/nwchemgit/nwchem)

[hfsolver](https://github.com/certik/hfsolver): Hartree Fock solver by certik

[HFSzaboOstlund](https://github.com/JorgeG94/HFSzaboOstlund): Hartree-Fock program as shown by Szabo and Ostlund in their book [Modern Quantum Chemistry](https://store.doverpublications.com/0486691861.html)

[HoneyTools](https://github.com/QcmPlab/HoneyTools) modules by Gabriele Bellomia to easily deal with nontrivial honeycomb structures in real-space: generate the coordinates, compute all the neighbor-shells, get direct access to logical masks for nearest and next-nearest neighbors (nth-order can be easily computed from the shell table), hence readily build tight-binding hamiltonians, or any other lattice quantity requiring real-space geometrical information.

[huckster](https://github.com/clavigne/huckster): extended Huckel theory calculator, by Cyrille Lavigne

[Humble Interface for Vasp outputEditing (HIVE4-tools)](https://github.com/DannyVanpoucke/HIVE4-tools): Post-processing tool-set for ab-intio calculations obtained with [VASP](https://www.vasp.at/), by Danny Vanpoucke

[Interacting Quantum Impurity Solver Toolkit (iQIST)](https://github.com/huangli712/iQIST): package for studying strongly correlated electron systems, by huangli712 et al. It contains several hybridization expansion continuous-time quantum Monte Carlo impurity solvers and some auxiliary scripts.

[JuKKR](https://github.com/JuDFTteam/JuKKR): full-potential Korringa-Kohn-Rostoker Green function code, by Philipp Rüßmann et al. The most important features of the Jülich KKR codes include the possibility to perform relativistic calculations, predict scattering effects, and treat finite-sized clusters or very large systems.

[LBNL-AMO-MCTDHF](https://github.com/LBNL-AMO-MCTDHF/V1): suite of codes for Multiconfiguration Time-Dependent Hartree-Fock applied to ultrafast laser dynamics of atoms and molecules. It calculates nonadiabatic electronic and nuclear wave functions for the nonrelativistic Schrödinger equation.

[libconeangle](https://github.com/kjelljorner/libconeangle): library for calculating exact ligand cone angles according to the paper Bilbrey, J. A.; Kazez, A. H.; Locklin, J.; Allen, W. D. [Exact Ligand Cone Angles.](https://onlinelibrary.wiley.com/doi/abs/10.1002/jcc.23217) Journal of Computational Chemistry 2013, 34 (14), 1189–1197.

[metalquicha](https://github.com/JorgeG94/metalquicha): quantum chemistry backend with a focus on using the [pic](https://github.com/JorgeG94/pic) library and its derivatives: [pic-mpi](https://github.com/JorgeG94/pic-mpi) and [pic-blas](https://github.com/JorgeG94/pic-blas) which are Fortran-based implementations of commonly used routines such as sorting algorithms, array handling, strings, loggers, timers, etc., by Jorge Luis Gálvez Vallejo

[Merced Quantum Chemistry Package (mqcPack)](https://github.com/MQCPack/mqcPack): objects and procedures to streamline develoments of quantum chemical methodologies, by Lee M. Thompson et al. MQC is built using object-orientated Fortran

[Molecular Orbital KIT (MOKIT)](https://github.com/1234zou/MOKIT): utilities and modules to transfer MOs among various quantum chemistry software packages, by jxzou. In addition, the automr program in MOKIT can set up and run common multi-reference calculations in a block-box way.

[Molecular Orbital PACkage (MOPAC)](https://github.com/openmopac/MOPAC): general-purpose semiempirical molecular orbital package for the study of solid state and molecular structures and reactions.  The semiempirical Hamiltonians MNDO, AM1, PM3, PM6, RM1, MNDO-d, and PM7 are used in the electronic part of the calculation to obtain molecular orbitals, the heat of formation and its derivative with respect to molecular geometry.

[molgw](https://github.com/bruneval/molgw): accurate many-body perturbation theory calculations of the electronic structure of molecules, by bruneval

[Multiwfn_compile](https://github.com/liuyujie714/Multiwfn_compile): code associated with paper [A comprehensive electron wavefunction analysis toolbox for chemists, Multiwfn](https://pubs.aip.org/aip/jcp/article-abstract/161/8/082503/3309709/A-comprehensive-electron-wavefunction-analysis), by Tian Lu, <i>Journal of Chemical Physics</i> (2024)

[MuST](https://github.com/mstsuite/MuST): Multiple Scattering Theory code for first principles calculations, from mstsuite. Ab initio electronic structure calculation software package, with petascale and beyond computing capability, for the first principles study of quantum phenomena in disordered materials.

[NanoGW](https://github.com/PARSEC-real-space-code/NanoGW): implements a Lanczos-based method to accelerate full-frequency GW calculations. Associated paper: [Optical excitations in organic molecules, clusters, and defects studied by first-principles Green's function methods](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.73.205334), by Murilo L. Tiago and James R. Chelikowsky, Phys. Rev. B (2006).

[NECI](https://github.com/ghb24/NECI_STABLE): implements the Full Configuration Interaction Quantum Monte Carlo (FCIQMC) algorithm, a method based on a stochastic application of the Hamiltonian matrix on a sparse sampling of the wave function. The program utilizes a very powerful parallelization and scales efficiently to more than 24 000 central processing unit cores.

[nio](https://github.com/HratchianGroup/nio): program for carrying out natural ionization orbital analysis, by Hrant P. Hratchian and Andrew Bovill

[nonadiabatic statistical theory (NAST) package](https://github.com/svarganov/NAST): predicts kinetics of spin-dependent processes, including intersystem crossings, spin-forbidden reactions, and spin crossovers, by Sergey Varganov. The NAST package can calculate the probabilities and rates of transitions between the electronic states of different spin multiplicities. 

[NWChem](https://github.com/nwchemgit/nwchem): Open Source High-Performance Computational Chemistry

[Object Oriented GRASP](https://github.com/cffischer/Object-Oriented-GRASP): general relativistic atomic structure software organized as the processing of objects that is both more readable and manages memory more efficiently, by Charlotte Fischer. Written in Fortran 2008 or later, it relies extensively on parameterized user-defined data types for defining objects and linked lists for managing memory of lists whose size cannot be determined in advance.

[omm-bundle](https://github.com/ElectronicStructureLibrary/omm-bundle): library implementing the orbital minimization method for solving the Kohn-Sham equation as a generalized eigenvalue problem, by Fabiano Corsetti et al.

[OneDMin](https://github.com/Auto-Mech/OneDMin): calculates Lennard-Jones interaction parameters from intermolecular potentials via 1D minimizations. An associated paper is [Lennard–Jones parameters for combustion and chemical kinetics modeling from full-dimensional intermolecular potentials](https://www.sciencedirect.com/science/article/abs/pii/S0010218013002988), by Ahren W. Jasper and James A. Miller, <i>Combustion and Flame</i> (2014)

[openLOWDIN](https://github.com/efposadac/openLOWDIN): quantum chemistry code designed to perform calculations on multi-species systems using the MultiComponent Molecular Orbital method. Associated paper: R. Flores-Moreno et al., [LOWDIN: The any particle molecular orbital code](https://onlinelibrary.wiley.com/doi/10.1002/qua.24500). Int. J. Quantum Chem. (2014).

[OpenMMPol](https://github.com/Molecolab-Pisa/OpenMMPol): library to interface quantum chemical software with atomistic polarizable embedding, by Mattia Bondanza et al. With OpenMMPol any quantum mechanical method that is able to provide the electrostatic potential, field, and field gradient for a given electronic density could be coupled to polarizable embedding with [AMOEBA](https://pubs.acs.org/doi/10.1021/jp910674d) (and other force fields).

[OpenMolcas](https://github.com/Molcas/OpenMolcas): quantum chemistry software package developed by scientists and intended to be used by scientists. It includes programs to apply many different electronic structure methods to chemical systems, but its key feature is the multiconfigurational approach, with methods like CASSCF and CASPT2.

[Open Quantum Platform (OpenQP)](https://github.com/Open-Quantum-Platform/openqp): quantum chemical platform featuring cutting-edge capabilities like [Mixed-Reference Spin-Flip (MRSF)-TDDFT](https://pubs.acs.org/doi/10.1021/acs.jpclett.3c02296), by Cheol Ho Choi et al.

[Optados](https://github.com/optados-developers/optados): calculates core-electron and low-loss electron energy loss spectra (EELS) and optical spectra along with total-, projected- and joint-density of electronic states (DOS) from single-particle eigenenergies and dipole transition coefficients.

[Orthogonalized Linear Combination of Atomic Orbitals (olcao)](https://github.com/UMKC-CPG/olcao): all-electron density functional theory (DFT) based method that uses local atomic orbitals in the basis expansion, associated with book [Electronic Structure Methods for Complex Materials: The orthogonalized linear combination of atomic orbitals](https://academic.oup.com/book/34699), by Wai-Yim Ching, Paul Rulis, Oxford University Press (2012)

[peacemaker](https://github.com/awvwgk/peacemaker): quantum cluster equilibrium theory for applying statistical mechanics to quantum-chemically optimized clusters, forked by Sebastian Ehlert

[periodic-io](https://github.com/moritzgubler/periodic-io): library to read and write most of the atomic file formats and convert between formats, by Moritz Gubler. Supported file formats are .ascii, .in (FHI-AIMS), .xyz, .cif, .gen (DFTB), .qe (QUANTUM-ESPRESSO), and .vasp POSCAR (vasp).

[periodic-NBO](https://github.com/jrschmidt2/periodic-NBO): This projection code is capable of representing any plane-wave bands output by VASP into any user specified Gaussian type orbital basis set. Such an AO representation is required for the subsequent NBO analysis. The code is set up to then output all information necessary for periodic NBO analysis using the code of JRS and BDD.

[peslib](https://github.com/SingletC/peslib): Python interface for some of the potential energy surfaces from [POTLIB](https://www.sciencedirect.com/science/article/abs/pii/S0010465523002825)

[Phonnier](https://github.com/fballestermacia/phonnier): adapts the Wannier Orbital formalism to the calculation of topological properties of Phonon systems, with emphasis on polar materials, i.e., in the case of LO-TO splitting, by Francesc Ballester

[Plane Wave Density Functional Theory (PWDFT)](https://github.com/ebylaska/PWDFT): PW-DFT development for [NWChemEx](https://www.exascaleproject.org/research-project/nwchemex/), by Eric Bylaska et al.

[polymer](https://github.com/sohirata/polymer): Gaussian-basis-set ab initio molecular-orbital and density-functional methods for molecules and crystals of one-, two-, or three-dimensional periodicity, by So Hirata

[PROGRESS](https://github.com/lanl/qmd-progress): Parallel, Rapid O(N) and Graph-based Recursive Electronic Structure Solver, from lanl

[pseudopotential](https://github.com/jlm785/pseudopotential): modernized atomic configuration and pseudopotential generation code, associated with the paper [Efficient pseudopotentials for plane-wave calculations](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.43.1993), by Norm Troullier and José Luís Martins, <i>Physical Review B</i> (1991). Also [cpw2000](https://github.com/jlm785/cpw2000), a density functional theory pseudopotential plane-wave code.

[Pseudopotential Algorithm of Real-Space Electronic Structure Calculation (PARSEC)](https://github.com/PARSEC-real-space-code/PARSEC): solves the Kohn-Sham equations by expressing electron wave-functions directly in real space, without the use of explicit basis sets, by Anil Damle and Zhao Tang. An associated paper is [Numerical methods for electronic structure calculations of materials](https://epubs.siam.org/doi/abs/10.1137/060651653), by Y. Saad et al., SIAM Review (2010).

[pynfam](https://github.com/mld1812/pynfam): Python package by mld1812 with functions, classes, and methods for running large-scale beta decay calculations with the Fortran codes [HFBTHO](https://www.fuw.edu.pl/~dobaczew/hfbtho16w/hfbtho16w.html) (Hartree-Fock-Bogoliubov using The Transformed Harmonic Oscillator Basis) and pnfam

[qc2-teaching](https://github.com/grimme-lab/qc2-teaching): resources used for teaching the course quantum chemistry 2 (WP4) at the university of Bonn, including Fortran and Linux tutorials, from grimme-lab

[q-e](https://github.com/QEF/q-e): Quantum ESPRESSO suite of codes (ESPRESSO: opEn-Source Package for Research in Electronic Structure, Simulation, and Optimization)

[qe-gipaw](https://github.com/dceresoli/qe-gipaw): GIPAW code for Quantum-Espresso, by dceresoli

[qe-gpu](https://github.com/fspiga/qe-gpu): GPU-accelerated Quantum ESPRESSO using CUDA Fortran, by Filippo Spiga

[qfitlib](https://github.com/cstein/qfitlib): API intended to be used to fit partial atomic charges to a molecular electrostatic potential (MEP or molecular ESP) that is evaluated on a grid, by Casper Steinmann et al. The charges can be determined using constraints on the total charge and the total permanent dipole moment.

[Quantum chemistry Utility for Benchmark Evaluation (QUBE)](https://github.com/lukaswittmann/qube): extracts energies from the output files of quantum chemistry calculations for large benchmark sets, by Lukas Wittmann. It utilizes reference energies for statistical evaluation and comparison of the results obtained from the benchmark sets.

[QuantumModelLib](https://github.com/lauvergn/QuantumModelLib): enables one to use potentials extracted from the literature, by David Lauvergnat et al. It has the following features: one or several degrees of freedom; one or several electronic states; for each electronic state, the energy, gradient and hessian can be obtained in the diabatic or adiabatic representations

[Quantum Package 2.2](https://github.com/QuantumPackage/qp2): programming environment for quantum chemistry specially designed for wave function methods. Its main goal is the development of determinant-driven selected configuration interaction (sCI) methods and multi-reference second-order perturbation theory (PT2).

[QuAcK](https://github.com/pfloos/QuAcK): performs i) various types of GW calculations (G0W0, evGW, qsGW, etc). ii) ensemble DFT calculations (under progress). QuAcK also include a very slow integral package called IntPak which does compute many types of different integrals. By pfloos.

[qvSZP](https://github.com/grimme-lab/qvSZP): tool for setting up an [ORCA](https://www.faccts.de/orca/) calculation using the atom-in-molecule adaptive q-vSZP basis set. An associated paper is [An atom-in-molecule adaptive polarized valence single-ζ atomic orbital basis for electronic structure calculations Available to Purchase](https://pubs.aip.org/aip/jcp/article-abstract/159/16/164108/2918302/An-atom-in-molecule-adaptive-polarized-valence), by Marcel Müller et al., <i>Journal of Chemical Physics</i> (2023).

[RelEPro](https://github.com/zorkzou/RelEPro): utility program to calculate one-electron properties based on the eXact 2-Component (X2C) all-electron quasi-relativistic Hamiltonian and its local approximations, by Wenli Zou.

[rslmtoasa](https://github.com/rslmtoasa/rslmtoasa): ab initio code based on Linear Muffin-tin Orbitals within the Atomic Sphere Approximation. Instead of solving the eigenvalue problem by diagonalization, RS-LMTO-ASA uses the recursion method (Chebyshev or Haydock) to calculate the local density of states in real-space.

[RUQT](https://github.com/HoyLab-Rowan/RUQT): performs Landauer NEGF calculations using advanced electronic structure methods particularly parametric 2-RDM (NEGF-RDM) and multi-configuration pair density functional theory (NEGF-PDFT), from HoyLab-Rowan

[ShirleyForQE](https://github.com/subhayanrc/ShirleyForQE): distribution of the Quantum ESPRESSO suite of codes (ESPRESSO: opEn-Source Package for Research in Electronic Structure, Simulation, and Optimization).

[SHRED](https://github.com/lanl/SHRED): density functional theory for extreme conditions, by Alexander J. White and Ondrej Certik. It is designed to tackle numerically difficult problems for large-scale disordered systems and/or high-temperature (dense plasmas) calculations. 

[SkProgs](https://github.com/dftbplus/skprogs): generates Slater-Koster files for the Density Functional Based Tight Binding method (DFTB-method), by Bálint Aradi et al.

[smash](https://github.com/cmsi/smash): Massively parallel software for quantum chemistry calculations, from cmsi

[soap_turbo](https://github.com/libAtoms/soap_turbo): code associated with paper Miguel A. Caro. "Optimizing many-body atomic descriptors for enhanced computational performance of machine learning based interatomic potentials". Phys. Rev. B 100, 024112 (2019).

[SPHF](https://github.com/cffischer/SPHF): B-spline version of a Hartree-Fock program, by Charlotte Fischer

[spinProjection](https://github.com/hphratchian/spinProjection): carries out spin-projection for unrestricted Hartree-Fock theory, by Hrant P. Hratchian. Other codes are [spinContaminationChecker](https://github.com/hphratchian/spinContaminationChecker) to carry out spin contamination checks, analysis, and related models and [nio](https://github.com/hphratchian/nio) for Natural Ionization Orbital analysis

[standalone_noft](https://github.com/marm314/standalone_noft): stand-alone version of the [DoNOF](https://github.com/marm314/standalone_noft) code for running Reduced Density Matrix Functional Theory (RDMFT) and Natural Orbital Functional Theory (NOFT) calculations, by M. Rodriguez-Mayorga

[STB](https://github.com/MRedies/STB): Simple Tight-binding, by MRedies

[Superconducting-Toolkit (sctk)](https://github.com/mitsuaki1987/sctk): first-principles program package based on density functional theory for superconductors (SCDFT), associated with the paper [Benchmark of density functional theory for superconductors in elemental materials](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.101.134511), by Mitsuaki Kawamura et al., <i>Physical Review B</i> (2020).

[superdyson](https://github.com/MBI-Theory/superdyson): property evaluation for general configuration interaction (CI) expansions, from MBI-Theory. All the quantum chemistry data are taken from GAMESS-US.

[TBKOSTER](https://github.com/spindynamics/TBKOSTER): simulation package for the simulation of magnetic materials developed at the French Alternative Energies and Atomic Energy Commission, designed to provide a community standard tool for ab initio simulations of magnetic materials with high performance and an easy-to-use interface. An associated paper is [Spin dynamics from a constrained magnetic tight-binding model](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.103.235436), by Ramon Cardias et al., <i>Physical Review B</i> (2021).

[terco](https://github.com/JorgeG94/terco): do-concurrent-driven electron repulsion integral (ERI) evaluation library for GPUs, by Jorge Luis Gálvez Vallejo

[Thomas Relativistic Electronic Structure Calculation (TRESC)](https://github.com/Dirac4pi/TRESC): computes the electronic structure of non-periodic system in adiabatic approximation, solving static 2-component DKH2 electronic Hamiltonian of a given molecular, by Liu Kunyu

[thunder-master](https://github.com/thunder-dft/thunder-master): code for the packages used in the FIREBALL suite of programs. An associated paper is [A web-deployed interface for performing ab initio molecular dynamics, optimization, and electronic structure in Fireball](https://www.sciencedirect.com/science/article/abs/pii/S0010465508003354), by J. Brandon Keith et al., Computer Physics Communications (2009).

[Tight-binding parameter FITting package (TBFIT) for Slater-Koster method](https://github.com/Infant83/TBFIT): program for numerical tight-binding parameter fitting mainly based on Slater-Koster scheme and tight-binding calculations for the electronic band structures of given atomic and electronic configurations with a simple input interfaces, by Hyun-Jung Kim. Basically TBFIT fits Slater-Koster parameters including scaling factors to your target first-principles band structure.

[turborvb](https://github.com/sissaschool/turborvb): package for ab initio Quantum Monte Carlo (QMC) simulations of both molecular and bulk electronic systems, originally developed by Sandro Sorella and Michele Casula

[uptight](https://github.com/tiberlab/uptight): versatile empirical tight-binding library. An associated paper is [Transferable tight-binding model for strained group IV and III-V materials and heterostructures](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.94.045311), by Y. Tan et al., <i>Physical Review B</i> (2016)

[utils4VASP](https://github.com/Trebonius91/utils4VASP): scripts and programs that can be used to set up, manage and evaluate VASP calcuations, by Julien Steffen and Andreas Mölkner. It was initially designed to support calculations of liquid surface catalysts, but the scripts and programs should be general enough to use them for arbitrary VASP calculations of surface or bulk systems.

[VALENCE](https://github.com/VALENCE-software/VALENCE): Massively Parallel Implementation of Variational Subspace Valence Bond, by Graham D. Fletcher et al.

[VASPsol](https://github.com/henniggroup/VASPsol): solvation model for the plane wave density functional theory (DFT) code [VASP](https://www.vasp.at/). An associated paper is [Implicit solvation model for density-functional study of nanocrystal surfaces and reaction pathways](https://pubs.aip.org/aip/jcp/article-abstract/140/8/084106/1003843/Implicit-solvation-model-for-density-functional) by K. Mathew et al., J. Chem. Phys. (2014). A currently developed version, also in Fortran, is [VASPsol++](https://github.com/VASPsol/VASPsol).

[wannier90](https://github.com/wannier-developers/wannier90): Maximally-Localised Generalised Wannier Functions Code

[WannInt](https://github.com/irukoa/WannInt): library of utilities for Wannier interpolation, meant to serve as a building block for codes that compute the resolution of quantum mechanical operators in the Brillouin zone of a crystal, by Álvaro R. Puente-Uriona

[WFNSYM](https://github.com/abelcarreras/WFNSYM): calculates continuous symmetry measures (CSM) of the electronic wave function of molecules, by Abel Carreras and ‪Efrem Bernuz

[WignerD](https://github.com/banana-bred/WignerD): routines to calculate the Wigner D-matrix and d-matrix. An associated paper is [High-precision evaluation of Wigner's (d) matrix by exact diagonalization](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.92.043307), by X. M. Feng et al., <i>Physical Review E</i> (2015).

[Without Empty STates (WEST)](https://github.com/west-code-development/West): massively parallel software for large scale electronic structure calculations within many-body perturbation theory, by Marco Govoni et al.

[x2dhf](https://github.com/susilehtola/x2dhf): finds virtually exact solutions of the Hartree-Fock and density functional theory equations for diatomic molecules and atoms, by Susi Lehtola and Jacek Kobus The lowest energy eigenstates of a given irreducible representation and spin can be obtained.

[Yet Another Many-Body cOde (YAMBO)](https://github.com/yambo-code/yambo): implements Many-Body Perturbation Theory (MBPT) methods (such as GW and BSE) and Time-Dependent Density Functional Theory (TDDFT), which allows for accurate prediction of fundamental properties as band gaps of semiconductors, band alignments, defect quasi-particle energies, optics and out-of-equilibrium properties of materials, by Davide Sangalli et al.

## Random Number Generation
[amiller-random](https://github.com/Beliavsky/amiller-random): uniform and non-uniform random number generators by Alan Miller, packaged by Beliavsky. Included are L'Ecuyer Taus88 combined Tausworthe generator, L'Ecuyer LFSR113 generator, L'Ecuyer LFSR258 64-bit generator, Marsaglia-Bray polar normal generator, Zipf/Zeta random variates, and generators of gamma, chi-square, exponential, Weibull, beta, t, multivariate normal, Poisson, binomial, negative-binomial, von Mises and Cauchy deviates, plus random permutations.

[dSFMT_F03_interface](https://github.com/jsspencer/dSFMT_F03_interface): interface by James Spencer to [dSFMT](https://github.com/MersenneTwister-Lab/dSFMT) (double precision SIMD-oriented Fast Mersenne Twister) pseudo-random number generator by Mutsuo Saito and Makoto Matsumoto

[Knuth-FLRNG](https://github.com/marcoxa/Knuth-FLRNG): Fibonacci Lagged integer and double precision RNGs from Section 3.6 of Volume 2 of TAOCP (Semi-numerical Algorithms); slightly reformatted and changed by Marco Antoniotti from the versions downloadable from the [code section of TAOCP site](https://www-cs-faculty.stanford.edu/~knuth/programs.html#rng)

[FortRAND](https://github.com/llamm-de/fortrand): lightweight random sampling library written in modern Fortran, by Lukas Lamm. It provides a simple interface to the build in Fortran pseudo-random number generator for the generation of uniformly distributed random numbers. In addition, it also provides algorithms for sampling numbers from various other distributions.

[fortran_rng](https://github.com/VinceNeede/fortran_rng): implements the xoshiro256, SplitMix64, and pcg32 random number generators, by Vincenzo Bisogno

[fortran-splitmix64](https://github.com/DSCF-1224/fortran-splitmix64): [splitmix64 RNG](https://rosettacode.org/wiki/Pseudo-random_numbers/Splitmix64) in Fortran 2008, by DSCF-1224

[fortran-xorshift-64-star](https://github.com/Jonas-Finkler/fortran-xorshift-64-star): xorshift64* random number generator for uniform and normal variates, by Jonas-Finkler

[Latin Hypercube Sampling (LHS)](https://github.com/NREL/lhs): generates multivariate samples of statistical distributions, from Sandia National Laboratories. Its ability to use either Latin hypercube sampling or pure Monte Carlo sampling with both random and restricted pairing methods has made it an important part of uncertainty analyses in areas ranging from probabilistic risk assessment (PRA) to complex simulation modeling.

[LEcuyer-RNG-Fortran90](https://github.com/p-serna/LEcuyer-RNG-Fortran90): pseudo-random number generator, more precisely, a combined multiple recursive generator (CMRG), MRG32k3a, proposed by L'Ecuyer "Good parameters and implementations for combined multiple recursive random number generators". Operations Research. 1999 Feb;47(1):159-64, by p-serna. This algorithm is well suited for parallel computing as it can initialize many long streams and substreams, with a total period length of 2191 and it passes diehard tests.

[melg-64-fortran](https://github.com/DSCF-1224/melg-64-fortran): code by DSCF_1224 for the algorithm of the paper [Implementing 64-bit maximally equidistributed F2-linear generators with Mersenne prime period](https://dl.acm.org/doi/10.1145/3159444), by Shin Harase and Takamitsu Kimoto, <i>ACM Transactions on Mathematical Software</i> (2018)

[mersenne-twister-fortran](https://github.com/jacobwilliams/mersenne-twister-fortran): Mersenne Twister pseudorandom number generator, by Jacob Williams

[M_random](https://github.com/urbanjost/M_random): module of pseudo random procedures, by urbanjost

[mtprng](https://github.com/pdebuyl/mtprng): Mersenne Twister RNG, by Pierre de Buyl, based on code by Scott Robert Ladd

[normal-deviates](https://github.com/patti-favaron/normal-deviates): generates normal univariate and multivariate deviates, by Patrizia Favaron, using an improved Ziggurat method by Jurgen A. Doornik and the Cholesky decomposition

[pcg-fortran](https://github.com/DSCF-1224/pcg-fortran): [PCG](https://www.pcg-random.org/) is a family of simple fast space-efficient statistically good algorithms for random number generation. Unlike many general-purpose RNGs, they are also hard to predict. This implementation is by DSCF_1224.

[pointsets](https://github.com/arjenmarkus/pointsets): modules to construct points in N-dimensional space, such as methods to visit grid points in N-dimensional space, generate points in N-dimensional space based on Latin hypercube samping, generate regularly spaced and pseudo-random points in N-dimensional space, generate quasi-random points in Euclidean N-dimensional space, unit circle, disk, sphere or ball, and return an array of integers in a random order, by Arjen Markus

[pseudo_RNG_modules](https://github.com/pointedsphere/pseudo_RNG_modules): pseudo-random number generator modules in Fortran, with option to compile as Python modules and some basic randomness tests in Python, from pointedsphere

[randomField](https://github.com/cottereau/randomField): generation of random fields with prescribed first-order marginal distribution and correlation structure over structured grids or non-structured point arrays, by cottereau

[rngff](https://github.com/Archaeologic-Inc/rngff): unified abstract interface for an object-oriented random number generator and a collection of implementations using various algorithms, by Brad Richardson

[rfng](https://github.com/JeffIrwin/rfng): module for Mersenne twister (MT) pseudo-random number generation, by Jeff Irwin

[rndgen-fortran](https://github.com/wcota/rndgen-fortran): module for the [KISS](https://en.wikipedia.org/wiki/KISS_(algorithm)) random number generator that allows the use of multiple independent random number generators at the same time, by Wesley Cota, based on a code by Thomas Vojta. Module `rndgenPL_mod`, adapted from code by Silvio C. Ferreira, extends the generator to an integer power-law distribution.

[rng_fortran](https://github.com/jannisteunissen/rng_fortran): generates random integers, uniform, normal, and Poisson variates, and random points on a circle or sphere, using the xoroshiro128plus generator, by Jannis Teunissen

[sobseq](https://github.com/DaanVanVugt/sobseq): generates points in Sobol series, in a continuous or strided (2^n) manner, by Daan van Vugt and Koen Beljaars. The Sobol sequence is a low-discrepancy sequence that can be used for more efficient (Quasi-)Monte-Carlo integration.

[xoshiro-fortran](https://github.com/DSCF-1224/xoshiro-fortran): implementation of xoshiro/xoroshiro in Fortran 2008, by DSCF-1224

## Reactor Physics
[Fast reactor fuel behaviour code (FRED)](https://github.com/advanced-nuclear-systems/fred): uses the SUNDIALS library for numerical modelling of base irradiation of a fast reactor fuel pin, accounting for fuel and clad heat transfer, fuel and clad stress-strain conditions, fuel and clad thermal expansion and creep, fuel swelling and fission gas release, evolution of inner gas pressure and composition as well as evolution of fuel-clad gap conductance, by kmikityuk

[Ground Source Cooled Reactor (GSCR)](https://github.com/lancekim/GSCR): code from Kim, Lance K., Rainer Jungwirth, Guido Renda, Erik Wolfart, and Giacomo G. M. Cojazzi. “Potential Signatures and the Means of Detecting a Hypothetical Ground Source Cooled Nuclear Reactor.” Science & Global Security 24, no. 2 (2016): 92–113.

[KOMODO](https://github.com/imronuke/KOMODO): nuclear reactor simulator that solves both static and transient neutron diffusion equation for one, two or three dimensional reactor problems in Cartesian geometry, from imronuke. Currently, by default, KOMODO uses Semi-Analytic Nodal Method (SANM) to spatially discretise the neutron diffusion equation.

[MISA-SCD](https://github.com/MISA-SCD/misa-scd): parallel stochastic cluster dynamics simulation software for reactor structural material, by Chendandan

[NJOY2016](https://github.com/njoy/NJOY2016): modular computer code designed to read evaluated data in ENDF format, transform the data in various ways, and output the results as libraries designed to be used in various applications. Each module performs a well defined processing task.

[PointKinetics](https://github.com/KarolLuszczek/PointKinetics): point-kinetics calculation of the nuclear reactor cores, by KarolLuszczek

[PREPRO 2021](https://github.com/IAEA-NDS/PREPRO): collection of 18 module codes which are designed to convert ENDF/B formatted evaluated data from the originally distributed ENDF-6 format to formats in which the data can be used in application codes, by Georg Schnabel et al.

[ReactorHeatTransfer](https://github.com/rwalden1993/ReactorHeatTransfer): time-dependent heat transfer Fortran code used to model a 4 loop Westinghouse PWR primary coolant loop, by rwalden1993

[Simple Neutron-Transport Equation Solver (SNES)](https://github.com/msleigh/snes): 1D discrete-ordinates neutron transport code, with diamond-difference and linear-discontinuous variants, by Michael Sleigh

[Stochastic Calculator Of Neutron transport Equation (SCONE)](https://github.com/CambridgeNuclear/SCONE): object-oriented Monte Carlo particle transport code for reactor physics, from CambridgeNuclear. It is intended as an accessible environment for graduate students to test and develop their ideas before contributing them to more established codes suitable for design calculations.

[trimon](https://github.com/rabieomar92/trimon): 3D Monte Carlo Code for TRIGA Mk-II Reactor Core Calculation, by rabieomar92

## Regular Expressions
[forgex](https://github.com/ShinobuAmasaki/forgex): regular expression engine using a deterministic finite automaton ([DFA](https://en.wikipedia.org/wiki/Deterministic_finite_automaton)) approach, by Shinobu Amasaki. It provides `.in.` and `.match.` operators to detect if a pattern is contained in or exactly matches a string.

[fortran_pcre](https://github.com/ZedThree/fortran_pcre): Fortran wrapper around the C PCRE regular expression library

[fortran-pcre2](https://github.com/interkosmos/fortran-pcre2): Fortran 2018 ISO_C_BINDING interfaces to Perl-compatible Regular Expressions 2 (PCRE2), by interkosmos

[fortran-regex](https://github.com/perazz/fortran-regex): port by Federico Perini of the [tiny-regex-c](https://github.com/kokke/tiny-regex-c) library for regular expressions. It is based on the original C implementation, but the API is modelled in Fortran style, which is similar to the intrinsic index function.

[fortran-regex](https://github.com/jeyemhex/fortran-regex): Fortran 2003 implementation of regular expressions, by Edward Higgins

[fortran_wrapper_for_regex_functions](https://github.com/borderite/fortran_wrapper_for_regex_functions): call POSIX regex functions, such as regcomp, regexec, regerror, and regfree, in the C libraries, by borderite

[Fregex](https://github.com/14NGiestas/fregex): Perl Compatible Regular Expressions (PCRE) wrapper for Fortran by Ian Giestas Pauli

[M_match](https://github.com/urbanjost/M_match): basic implementation in Fortran of a subset of regular expressions as described in "Software Tools" by Kernighan and Plauger, 1976.

[M_regex](https://github.com/urbanjost/M_regex): Fortran interface by urbanjost to the POSIX 1003.2 regular expression library using ISO_C_BINDING

[mod_pcreposix](https://github.com/tranqv/mod_pcreposix): module for working (in Unix) with the Perl compatible regular expressions, by tranqv

## Root Finding
[amiller-polynomial-zeros](https://github.com/Beliavsky/amiller-polynomial-zeros): Aberth polynomial-root algorithm of Dario A. Bini, adapted to the quadruple-precision interfaces used by Alan Miller, packaged by Beliavsky

[avw](https://github.com/jaurentz/avw): polynomial root finders based on fast companion matrix eigensolvers, associated with the paper [Fast computation of zeros of polynomials via factorization of the companion matrix](https://epubs.siam.org/doi/abs/10.1137/120865392), by Jared L. Aurentz, Raf Vandebril and David S. Watkins, SIAM Journal on Scientific Computing (2013)

[FORTRAN-Roots](https://github.com/bryand4140/FORTRAN-Roots): subroutines to find the roots of a single-valued function within a bounded interval, using a combination of Brent's method, the secant method, and interpolation, and to find the real and complex roots of an nth-degree polynomial, by Bryan Durham

[GetRootsF](https://github.com/physicsfan/GetRootsF): routines for finding the roots of linear/non-linear equations, with or without derivative information, by Andrew Senchuk

[gf_solver](https://github.com/gfell/gf_solver): finds the zeros of a function using the basic Newton method and switches to hybrid Newton-bisection if the max number of iterations is exceeded, by gfell

[gssFortran](https://github.com/huijunchen9260/gssFortran): tests using class(*) to bring an arbitrary objective function into the algorithm and compare its efficiency with directly coding golden section search for a specific optimization, by Hui-Jun Chen

[polyroots-fortran](https://github.com/jacobwilliams/polyroots-fortran): modern Fortran library for finding the roots of polynomials, by Jacob Williams

[roots-fortran](https://github.com/jacobwilliams/roots-fortran): library for finding the roots of continuous scalar functions of a single real variable, by Jacob Wiliams

## Sorting
[Fortran-Code-Snippits](https://github.com/Aussie-Pete/Fortran-Code-Snippits): codes for sorting and searching, including the Boyer–Moore string-search algorithm, by Peter Kelly

[fortran-iterative-quicksort](https://github.com/mustafa-ayyub/fortran-iterative-quicksort): generic, pure, memory-safe Quicksort implementation for embedded systems, by Mustafa Ayyub. It works on `integer` and `real` arrays.

[Fortran-parallel-sort](https://github.com/cphyc/Fortran-parallel-sort): Fortran library to perform parallel sorts, by cphyc and OCsteve

[Fortran-QuickSort](https://github.com/Beliavsky/Fortran-QuickSort): quicksort via pure procedures, by Beliavsky, adapting code of Alan Miller

[fortran-search-and-sort](https://github.com/jacobwilliams/fortran-search-and-sort): Searching and sorting with modern Fortran, by Jacob Williams

[fortran-timsort](https://github.com/suzuyuyuyu/fortran-timsort): hybrid sorting algorithm derived from merge sort and insertion sort, by Yuta Suzuki. Also [fortran-introsort](https://github.com/suzuyuyuyu/fortran-introsort), a hybrid of quick, heap, and insertion sort, and [fortran-mergesort](https://github.com/suzuyuyuyu/fortran-mergesort).

[fsort](https://github.com/snljty/fsort): uses three different sorting methods to maximize speed within memory constraints, based on the size of the array, by Mingda Zhang

[heapsort](https://github.com/sag2021/heapsort): heap sort, by Stuart A. Gilchrist. The subroutine returns a sorted vector and a vector that maps positions in the sorted vector back to the original.

[M_sort](https://github.com/urbanjost/M_sort): collection of Fortran procedures that do simple sorts, by urbanjost

[orderpack](https://github.com/urbanjost/orderpack): clone by urbanjost of [Orderpack 2.0](http://www.fortran-2000.com/rank/) from Michel Olagnon that has been restructured so as to be useable as an fpm package. It provides order and unconditional, unique, and partial ranking, sorting, and permutation.

[stringsort](https://github.com/jacobwilliams/stringsort): sorting routines for strings, by Jacob Williams

## Special Functions
[amosf90](https://github.com/Euler-37/amosf90): module for [AMOS](https://www.netlib.org/amos/), a package for Bessel functions of a complex argument and nonnegative order, by Euler-37

[appell](https://github.com/cran/appell): R package with Fortran code to compute [Appell's F1 hypergeometric function](https://reference.wolfram.com/language/ref/AppellF1.html)

[Bessel_Cmplx](https://github.com/mofrehzaghloul/Bessel_Cmplx): routines for computing Bessel and modified Bessel functions of complex argument and real order, by Mofreh Zaghloul and Steven G. Johnson. The package evaluates I_nu(z): modified Bessel function of the first kind, J_nu(z): Bessel function of the first kind, K_nu(z): modified Bessel function of the second kind, and Y_nu(z): Bessel function of the second kind.

[BesselEval](https://github.com/JamesCBremerJr/BesselEval): rapidly evaluates of Bessel functions J_nu and Y_nu of the first and seconds kinds of nonnegative real orders and positive real arguments, based on precomputed expansions, with the algorithm described in a preprint, [An algorithm for the numerical evaluation of Bessel function real orders and arguments](https://arxiv.org/abs/1705.07820), by James Bremer

[Bessel-Hankel](https://github.com/TcheL/Bessel-Hankel): examples of the Hankel transformation and calculations of Bessel functions of the 1st kind and 2nd kind, their derivatives of the 1st order and 2nd order, and their zeros, by Tche Liu

[Dirichlet-L-functions](https://github.com/Alexey-Kuznetsov-math/Dirichlet-L-functions): code for computing some Dirichlet L-functions (and their derivatives) in the complex plane, as well as quadrature coefficients for computing these Dirichlet L-functions in high-precision, by Alexey Kuznetsov

[ellipFor](https://github.com/seantrim/ellipFor): evaluates Legendre elliptic integrals and Jacobi elliptic functions for generalized input parameters, by Sean Trim

[elliptic_k_using_agm_fortran](https://github.com/DSCF-1224/elliptic_k_using_agm_fortran): library for computing the complete elliptic integral of the first kind using Arithmetic–Geometric Mean (AGM), by DSCF_1224

[Error_Fns_Dawson_Intgrl_Cmplx](https://github.com/mofrehzaghloul/Error_Fns_Dawson_Intgrl_Cmplx): efficient multi-precision and multi-accuracy calculation of the error Functions (w(z) , erfcx(z), erf⁡(z), erfc(z), erfi(z)) and Dawson Integral, Daw(z), with complex arguments, by Mofreh Zaghloul. Also [Erfcx](https://github.com/mofrehzaghloul/Erfcx), multiple precision computations of the scaled complementary error function of a real variable, up to 30-31 SD, and [Dawson](https://github.com/mofrehzaghloul/Dawson), multiple precision computations of Dawson integral of a real variable up to 30-31 SD, and [Voigt](https://github.com/mofrehzaghloul/Voigt), a subroutine to calculate the Voigt function (real part of the Faddeyeva function) to accuracy in the order of 10^-6.

[fortran-bessels](https://github.com/perazz/fortran-bessels): Fortran port (stub) of the Bessels.jl repository, by Federico Perini et al.

[FORTVSH](https://github.com/justinelfritz/FORTVSH): library for Legendre polynomials and derivatives, scalar spherical harmonics (SSH) and angular derivatives, vector spherical harmonics (VSH) and angular derivatives, Clebsch-Gordan and Wigner 3j coefficients, and Gauss-Legendre quadrature support, by J.G. Elfritz

[Fresnel_Integrals](https://github.com/mofrehzaghloul/Fresnel_Integrals): multiple-precision (single, double and quad) highly accurate computations of Fresnel’s sine and cosine integrals S(z) and C(z) for real (z=x) and complex (z=x+iy) arguments, by Mofreh Zaghloul. The present algorithms can calculate S(x) and C(x) up to 28 significant digits in the range xϵ[0,〖10〗^6] and S(z) and C(z) to the same accuracy with |arg z|<π/2.

[gamma_f77](https://github.com/ckormanyos/gamma_f77): implements the real-valued Gamma function in quadruple-precision, by Christopher Kormanyos

[Jacobi Theta functions for Fortran](https://github.com/fremling/jacobi-theta-function-fortran): by Mikael Fremling

[legendre_polynomial_closed_form_fortran](https://github.com/DSCF-1224/legendre_polynomial_closed_form_fortran): evaluates the Legendre polynomials Pn(x) directly from their closed-form coefficients, by DSCF_1224. Each coefficient is an exact integer over a common denominator of 2^n, computed via Python's math.comb when the .fypp source is expanded to Fortran by Fypp. 

[libcoul90](https://github.com/banana-bred/libcoul90): calculates real-valued Coulomb and Bessel functions for real-valued arguments, with code by A. R. Barnett updated by banana-bred

[libcoulcc](https://github.com/banana-bred/libcoulcc): calculates complex-valued Coulomb and Bessel functions for real-valued arguments, by banana-bred. An associated paper is [COULCC: A continued-fraction algorithm for Coulomb functions of complex order with complex arguments](https://github.com/banana-bred/libcoulcc), by I.J. Thompson and A.R. Barnett, <i>Computer Physics Communications</i> (1985).

[Mittag Leffler function and its derivative](https://github.com/tranqv/Mittag-Leffler-function-and-its-derivative): translated from the Matlab code of Robert Garrappa

[Riemann_zeta-and-Gamma](https://github.com/Alexey-Kuznetsov-math/Riemann_zeta-and-Gamma): code for computing Riemann zeta and log Gamma functions (and their derivatives) in the complex plane, by Alexey Kuznetsov

[s2hat](https://github.com/B3Dcmb/s2hat): C and Fortran for spherical harmonics operations, by B3Dcmb

[SHTOOLS](https://github.com/SHTOOLS/SHTOOLS): library with Python interface that can be used for spherical harmonic transforms, multitaper spectral analyses, expansions of gridded data into Slepian basis functions, and standard operations on global gravitational and magnetic field data, by Mark Wieczorek

[sht_py](https://github.com/hottahd/sht_py): spherical harmonic expansion routine in Python+Fortran, by Hideyuki Hotta

[specfun](https://github.com/jacobwilliams/specfun): modernization by Jacob Williams of [specfun.f](https://github.com/scipy/scipy/blob/main/scipy/special/specfun/specfun.f) from SciPy from the book [Computation of Special Functions](https://www.amazon.com/Computation-Special-Functions-Shanjie-Zhang/dp/0471119636), by Shanjie Zhang and Jianming Jin, Wiley (1996).

[specfunc-fullerton](https://github.com/arjenmarkus/specfunc-fullerton): library for evaluating special mathematical function, based on the [fn](http://www.netlib.org/fn/index.html) library of Wayne Fullerton, modernised by Arjen Markus. It has Airy functions, modified Bessel functions, beta functions, exponential and logarithmic integrals, gamma functions, inverse cosine and cosine hyperbolic integrals, miscellaneous functions, and Pochhammer symbols

[special_functions](https://github.com/ameli/special_functions): Cython and Python API for some Fortran and C libraries of special functions, by Siavash Ameli

[spherical_bessel_fortran](https://github.com/jlm785/spherical_bessel_fortran): calculates the spherical Bessel function of first kind j_n(x) Formulas 10.1.2, 10.1.19 and 10.1.59 of Abramowitz and Stegun, SphericalBesselJ[n,x] of Mathematica, by José Luís Martins

## Statistics
[200+ R packages with Fortran code](https://github.com/cran?q=&type=&language=fortran&sort=): R is a free software environment for statistical computing and graphics

[acepack](https://github.com/vubiostat/acepack): R package with Fortran code modified by Thomas Lumley and Shawn Garbett for two nonparametric methods for multiple regression transform selection -- Alternative Conditional Expectations (ACE), from the paper [Estimating Optimal Transformations for Multiple Regression and Correlation](https://www.tandfonline.com/doi/abs/10.1080/01621459.1985.10478157), by Leo Breiman & Jerome H. Friedman, and Additivity Variance Stabilization (AVAS), from the paper [Estimating Transformations for Regression via Additivity and Variance Stabilization](https://www.jstor.org/stable/2288855), by Robert Tibshirani

[Adaptive Mixture ICA (AMICA) with shared components](https://github.com/japalmer29/amica): code associated with [paper](https://sccn.ucsd.edu/~jason/amica_a.pdf) "AMICA: An Adaptive Mixture of Independent Component Analyzers with Shared Components" Jason A. Palmer, Ken Kreutz-Delgado, and Scott Makeig

[amber](https://github.com/octoflar/amber): evaluate multivariate Bernstein polynomials for multivariate polynomial regression using de Casteljau's algorithm, by R. Quast

[amiller-statistics](https://github.com/Beliavsky/amiller-statistics): statistical routines by Alan Miller, packaged by Beliavsky. It includes updating weighted linear least squares, best-subset and sequential subset-selection helpers, grouped-binomial logistic regression, nonnegative least squares after an LSQ reduction, ridge/regularized regression, online mean and sum-of-squares update/downdate/replace, exponentially weighted mean and variance, median selection without a full sort, and a gamma shape maximum-likelihood helper.

[asurv](https://github.com/rsnemmen/asurv): suite of statistical methods for the analysis of censored data; i.e. data which are known to lie above or below some limit, by rsnemmen

[Bayesian Correlation Testing (BCT)](https://github.com/jomulder/BCT): code associated with the paper [Bayes factor testing of equality and order constraints on measures of association in social research](https://www.tandfonline.com/doi/full/10.1080/02664763.2021.1992360), by Joris Mulder and John P. T. M. Gelissen, Journal of Applied Statistics (2023)

[Bayesian Inference for Factor Modeling (BayesFM)](https://github.com/cran/BayesFM): R package with a collection of procedures to perform Bayesian analysis on a variety of factor models, calling Fortran 2003 code, by Rémi Piatek. It includes random number generators for uniform and non-uniform distributions.

[Bayesian Modeling (BaM)](https://github.com/BaM-tools/BaM): framework aimed at estimating a model using a Bayesian approach and using it for prediction, with a particular focus on uncertainty quantification, by Ben Renard and Emeline Perret

[bayesR](https://github.com/syntheke/bayesR): Bayesian hierarchical model for complex trait analysis, associated with [paper](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1004969) "Simultaneous Discovery, Estimation and Prediction Analysis of Complex Traits Using a Bayesian Mixture Model", by Gerhard Moser et al.

[BayesRCO](https://github.com/fmollandin/BayesRCO): complex trait prediction with Bayesian hierarchical models using genome-wide genetic variation grouped into potentially overlapping annotation categories based on prior biological information (e.g., functional annotations, candidate gene lists, known causal variants), by Fanny Mollandin and Andrea Rau.

[BFpack](https://github.com/jomulder/BFpack) R package with Fortran code for for flexible Bayes factor testing of hypotheses on key parameters in commonly used statistical models in applied research, by Joris Mulder.

[BMSL](https://github.com/benRenard/BMSL): mathematical and statistical libraries, geared toward environmental / hydrological applications, by Ben Renard. 

[bsamGP](https://github.com/cran/bsamGP): R package with Fortran code for Bayesian Spectral Analysis Models using Gaussian Process Priors, by Seongil Jo et al.

[Bunch-Gay-Welsch Statistical Estimation (BGW)](https://github.com/cran/bgw): R package with Fortran code that exploits the special structure of statistical estimation problems within a trust-region-based optimization approach to produce an estimation algorithm that is much more effective than the usual practice of using optimization methods and codes originally developed for general optimization. It implements a function that performs maximum likelihood estimation (MLE) for a user-provided model object that computes probabilities (a.k.a. probability densities).

[cdaSQR](https://github.com/KarimOualkacha/cdaSQR): generalized coordinate descent (GCD) algorithm for computing the solution path of the penalized quantile regression, by KarimOualkacha

[Chains for Optimization and Probabilistic Analysis (copa)](https://github.com/thomasbiekoetter/copa): lightweight and modular library for Markov Chain Monte Carlo (MCMC) sampling and probabilistic analysis, by Thomas Biekötter. It provides parallel and serial ensemble samplers with convenient tools for storing and analyzing Markov chains. copa implements a parallel ensemble MCMC sampler based on the Affine Invariant Ensemble Sampler algorithm introduced by [Goodman & Weare (2010)](https://msp.org/camcos/2010/5-1/camcos-v5-n1-p04-p.pdf) — Communications in Applied Mathematics and Computational Science, 5(1), 65–80. [pycopa](https://github.com/thomasbiekoetter/pycopa) is a Python wrapper.

[CohensdpLibrary](https://github.com/dcousin3/CohensdpLibrary): R package with Fortran code to compute the Cohen d_p and its confidence intervals in any experimental design, by Denis Cousineau

[curvefit](https://github.com/jchristopherson/curvefit): library for fitting functions to sets of data, by jchristopherson

[ecgmm_fortran](https://github.com/minzastro/ecgmm_fortran): Error-Corrected Gaussian Mixture Model algorithm, by Alexey Mints. Based on the paper Hao, J., Koester, B. P., Mckay, T. a., Rykoff, E. S., Rozo, E., Evrard, A., Annis, J., et al. (2009). [Precision Measurements of the Cluster Red Sequence Using an Error-Corrected Gaussian Mixture Model](https://iopscience.iop.org/article/10.1088/0004-637X/702/1/745). The Astrophysical Journal, 702(1), 745–758.

[Elementary Data Analysis Toolkit (EDAT)](https://github.com/koseiohara/EDAT): functions for strings and to compute the correlation, covariance, variance, mean, sum (using accurate pairwise summation), subroutines for I/O, and a module of math constants from math.h, by Kosei Ohara

[em-fortranbox](https://github.com/elmarmertens/em-fortranbox): econometrics modules by Elmar Mertens

[Ensemble Data Assimilation Modules (EnsDAM)](https://github.com/brankart/ensdam): modules that can be useful to ensemble data assimilation systems, by Jean-Michel Brankart. Includes code to compute and update statisics, locate and interpolate points, and sample from uniform and nonuniform distirubtions.

[FAS](https://github.com/jstriaukas/FAS): R package with Fortran code implementing inference methods for high-dimensional inference on sparse regression coefficients. Associated preprint: [Tuning-free testing of factor regression against factor-augmented sparse alternatives](https://arxiv.org/abs/2307.13364) (2023), by Jad Beyhum and Jonas Striaukas. Also [bootml](https://github.com/jstriaukas/bootml) implements the tuning-free bootstrap for testing factor regression against factor-augmented sparse alternatives.

[fastspline](https://github.com/jamesorr/fastspline): fast smoothing spline routine in Fortran 90 usable in Python, by James Orr. Associated paper: [A fast compact algorithm for cubic spline smoothing](https://www.sciencedirect.com/science/article/abs/pii/S0167947308005045), by Howard L. Weinert, Computational Statistics & Data Analysis (2009).

[ferre](https://github.com/callendeprieto/ferre): matches models to data, taking a set of observations and identifying the model parameters that best reproduce the data, in a chi-squared sense, by callendeprieto and holtzmanjon

[fitpack](https://github.com/perazz/fitpack): modern Fortran translation by Federico Perini of the [FITPACK](http://www.netlib.org/dierckx) package for curve and surface fitting by Paul Dierckx

[Fitter_MC](https://github.com/ndd21/Fitter_MC): general-purpose bootstrap Monte Carlo utility for fitting a model to a set of (x,y,err_y) data and obtaining both fitted parameter values with error bars and properties expressed in terms of those parameters with error bars, by Neil Drummond

[FJsample](https://github.com/RJaBi/FJsample): jackknife resampling, with Python bindings, by Ryan Bignell

[Fortran](https://github.com/nevillejackson/Fortran): programs and subroutine libraries useful in statistical analysis and quantitative genetics. Some are by Neville Jackson and others are collected from the public domain.

[fortran-gmm-EM](https://github.com/Jonas-Finkler/fortran-gmm-EM): extremely efficient implementation of the expectation maximization (EM) algorithm for Gaussian mixtures in Fortran, by Jonas-Finkler

[FORtran library for Computational Environmental Systems (FORCES)](https://github.com/mhm-ufz/FORCES): codes for optimization, linear and nonparametric regression, random number generation, numerical integration, and other topics

[fortran-metrics](https://github.com/tkdhss111/fortran-metrics): simple forecasting metrics calculator (mean error, MAE, MAPE, RMSE) that auto skips N/A data and accepts both scalar or vector data, by Hisashi Takeda.

[fortran-variable-transformation](https://github.com/tkdhss111/fortran-variable-transformation): functions to perform the Yeo-Johnson and Box-Cox variable transformations, with Golden Section Search used for maximum likelihood estimation of the paramters, by Hisashi Takeda

[fortvine](https://github.com/Bluerrror/fortvine): vine copulas: 111 pair-copula families with exact parameter scores, vine selection, densities, Rosenblatt transforms and simulation, by Shahab Aldin Shojaeezadeh. There is a typed Fortran API (fortvine_api), a C ABI, and thin Python and R packages that call the same compiled Fortran library — every density, fit and simulation runs in Fortran whichever language is used.

[frailtypack](https://github.com/cran/frailtypack): R package with Fortran code for shared, joint (generalized) frailty models and for surrogate endpoints, by Virginie Rondeau et al.

[fsklearn](https://github.com/zhoutengye/fsklearn): simple module for machine learning in Fortran using scikit-learn, by Zhouteng Ye. The module can be used to do training and prediction in Fortran, the training part uses scikit-learn library by calling Python from Fortran, and the prediction part, as it may be called frequently by a Fortran code, is written in Fortran 2003.

[Fortran Statistics and Machine Learning Library (fsml)](https://github.com/sebastian-mutz/fsml): scientific toolkit consisting of common statistical and machine learning procedures, including basic statistics (e.g., mean, variance, correlation), common statistical tests (e.g., t-test, Kolmogorov-Smirnov), linear parametric methods and models (e.g., principal component analysis, discriminant analysis, Bayesian classifier), and non-linear statistical and machine learning procedures (e.g., k-means clustering), by Sebastian G. Mutz

[fstats](https://github.com/jchristopherson/fstats): modern statistical library containing routines for computing basic statistical properties, hypothesis testing, regression, special functions, and even experimental design, by Jason Christopherson

[Functional Single Index Model (FSIM)](https://github.com/sbaek306/FSIM): codes for simulations and real data analysis, which appears in the manuscript entitled, "Functional Single Index Model" by Jiang, F., Baek, S., Cao, J., and Ma, Y.

[gausscov](https://github.com/cran/gausscov): R package by Laurie Davies calling Fortran for the Gaussian covariate method for variable selection

[gcvspline](https://github.com/charlesll/gcvspline): Python wrapper by Charles Le Losq of Fortran code from the paper [A Fortran package for generalized, cross-validatory spline smoothing and differentiation](https://www.sciencedirect.com/science/article/abs/pii/0141119586900987), by Herman J. Woltring, Advances in Engineering Software (1986). There is also Alan Miller's update of the [TOMS 642 code](https://dl.acm.org/doi/abs/10.1145/6497.214322) of M. F. Hutchinson to fit a cubic spline to noisy data using generalized cross-validation.

[get_moments](https://github.com/danieljprice/get_moments): maximum entropy based reconstruction of a function from its moments, by Daniel Price

[glmnet_matlab](https://github.com/lachioma/glmnet_matlab): code for generalized linear and similar models via penalized maximum likelihood with Matlab wrappers

[Grid Projected Kernel Density Estimation (gpkde)](https://github.com/upc-ghs/gpkde): performs Grid Projected Kernel Density Estimation (GPKDE) of a discrete dataset in one, two or three dimensional domains and is parallelized with the OpenMP library, from upc-ghs. It works as a standalone program by reading an input simulation file, which configures the loading of a source file with data points and additional parameters for defining the reconstruction grid and the optimization for bandwidth selection.

[gslib2.0: Geostatistical Software Library](https://github.com/exepulveda/gslib2.0): aims to create a modern version of the original GSLIB source code, by exepulveda

[HPCSeriesCore](https://github.com/hpcseries/HPCSeriesCore): CPU-optimized statistical computing library for massive datasets (10M+ records), by Samkelo Jiyane. Provides 2-100x speedup over NumPy/Pandas through SIMD vectorization (AVX2/AVX-512/NEON), OpenMP parallelization, and cache-optimized algorithms.

[inference](https://github.com/tloredo/inference): Python modules for statistical inference, including the Parametric Inference Engine (PIE), with underlying Fortran code, by Tom Loredo

[islasso](https://github.com/cran/islasso): R package with underlying Fortran code applying the induced smoothing (IS) idea to lasso regularization models to allow estimation and inference on the model coefficients (currently hypothesis testing only), by Gianluca Sottile. Linear, logistic, Poisson and gamma regressions with several link functions are implemented.

[KronLinInv](https://github.com/inverseproblem/KronLinInv): Kronecker-product-based linear inversion of geophysical (or other kinds of) data under Gaussian and separability assumptions. The code computes the posterior mean model and the posterior covariance matrix (or subsets of it) in an efficient manner (parallel algorithm) taking into account 3-D correlations both in the model parameters and in the observed data.

[leaps](https://github.com/cran/leaps): R package performing an exhaustive search for the best subsets of a given set of potential regressors, using a branch-and-bound algorithm, and also performing searches using a number of less time-consuming techniques. It is based on FORTRAN 77 code by Alan Miller which is
described in more detail in his book [Subset Selection in Regression](https://www.routledge.com/Subset-Selection-in-Regression/Miller/p/book/9780367396220). Miller's [site](https://jblevins.org/mirror/amiller/) has Fortran 90 code for subset selection.

[libdierckx](https://github.com/DaanVanVugt/libdierckx): collection of FORTRAN programs for curve and surface fitting with splines and tensor product splines. Features included are automatic knot selection, error smoothing and data reduction.

[lib_probability_distributions](https://github.com/barisbarisgithub/lib_probability_distributions): high-performance, C-API compatible library for discrete and continuous probability distributions, by Barış Barış. Features overflow-safe logarithmic core computing and graceful runtime error handling.

[lib_statistics](https://github.com/sebastiandyrda/lib_statistics): code for logistic regression, by Alan Miller, packaged for FPM by Sebastian Dyrda

[mclust](https://github.com/cran/mclust): R package with Fortran code -- Gaussian finite mixture models fitted via EM algorithm for model-based clustering, classification, and density estimation, including Bayesian regularization, dimension reduction for visualization, and resampling-based inference, by Chris Fraley et al.

[MCMC f90 library](https://github.com/mjlaine/mcmcf90): do Markov chain Monte Carlo simulation from a posterior distribution of unknown model parameters defined by a likelihood function and prior, by mjlaine. Also [MOdel ESTimation (Modest)](https://github.com/mjlaine/modest), a program package for parameter estimation of mechanistic mathematical models as well as for experimental design.

[M_datapac](https://github.com/urbanjost/M_datapac): NIST [DATAPAC](https://www.nist.gov/itl/sed/datapac) package modularized and made available as an fpm(1) package, by urbanjost, original code by James Filliben. There are routines for computing various probability functions.

[Missing Value Imputation](https://github.com/SnTa2019/Missing-Value-Imputation): code for [Imputation via Clusterwise Linear Regression](http://napsu.karmitsa.fi/iviaclr/) by Napsu Karmitsa

[mix](https://github.com/cran/mix): R package with Fortran code for estimation/multiple imputation for mixed categorical and continuous data, by Joseph L. Schafer and Brian Ripley

[Monitor](https://github.com/Hirlam/Monitor): the verification package in HARMONIE is designed to be a self-contained stand alone package dealing with pre-extracted model and observational data. The package calculates several standard verification scores.

[MultiNest](https://github.com/rjw57/MultiNest): Bayesian inference tool which calculates the evidence and explores the parameter space which may contain multiple posterior modes and pronounced (curving) degeneracies in moderately high dimensions, by Farhan Feroz and Mike Hobson 

[Multi-Reader Multi-Case Analysis of Variance: MRMCaov](https://github.com/brian-j-smith/MRMCaov):  R package with underlying Fortran code for statistical comparison of diagnostic tests - such as those based on medical imaging - for which ratings have been obtained from multiple readers and on multiple cases, by Brian J. Smith

[Multivariate Data Analysis Software in Fortran (and C)](https://mda-sw.github.io/) by Fionn Murtagh 

[nested_fit](https://github.com/martinit18/nested_fit): analysis based on the Bayesian statistics for the computation of, for a given set of data and chosen model, the complete probability distribution for each parameter and the Bayesian evidence. It is written in Fortran with some Python complementary routines for visualizing the output results and for doing automatic analyses of series of data. Associated paper: M. Trassinelli, [The Nested_fit Data Analysis Program](https://www.mdpi.com/2504-3900/33/1/14), Proceedings 33, 14 (2019)

[non-neg_matrix_factorization](https://github.com/PetchMa/non-neg_matrix_factorization): Non-Negative Matrix Factorization Algorithm used for kmeans-clustering algorithm as a means of dimensionality reduction, by Peter Ma

[npregfast](https://github.com/sestelo/npregfast): R package with Fortran code for obtaining nonparametric estimates of regression models with or without factor-by-curve interactions using local polynomial kernel smoothers or splines, by Marta Sestelo

[NScluster](https://github.com/cran/NScluster): R package with Fortran code for simulation and estimation of the Neyman-Scott type spatial cluster models. An associated paper is [Parameter Estimation and Model Selection for Neyman-Scott Point Processes](https://onlinelibrary.wiley.com/doi/10.1002/bimj.200610339), by Ushio Tanaka et al., <i>Biometrical Journal</i> (2008).

[odrpack95](https://github.com/HugoMVale/odrpack95): collection of subprograms modernized by HugoMVale for fitting a model to data with bound constraints on the model parameters, designed primarily for instances when the explanatory as well as the response variables have significant errors. An associated paper is [Algorithm 869: ODRPACK95: A weighted orthogonal distance regression code with bound constraints](https://dl.acm.org/doi/abs/10.1145/1268776.1268782), by Jason W. Zwolak et al., ACM Transactions on Mathematical Software (2007).

[Optimal Subset CArdinality Regression models (oscar)](https://github.com/Syksy/oscar): R package with underlying Fortran code by T. D. Laajala

[ParaMonte](https://github.com/cdslaborg/paramonte): Plain Powerful Parallel Monte Carlo and MCMC Library for Python, MATLAB, Fortran, C++, C, from cdslaborg

[peaks](https://github.com/jchristopherson/peaks): peak detection library meant to locate peaks and valleys in a signal, by Jason Christopherson. This library works on both smooth data and on noisy data where other routines, especially those that rely upon derivatives, have difficulties.

[pod_using_fortran](https://github.com/miu-meson/pod_using_fortran): extracts Proper Orthogonal Decomposition (POD) modes, by Andrés Castillo-Castellanos, based on a code [Empirical Orthogonal Function (EOF) software/Principal Component Analysis (PCA) software](https://cirrus.ucsd.edu/~pierce/eof/eofs.html) by David W. Pierce

[PolyChordLite](https://github.com/PolyChord/PolyChordLite): public version of PolyChord, next generation data technology which has the ability to more fully explore a complex, challenging data landscape

[polyfit](https://github.com/plopezrios/polyfit): toolbox for performing and manipulating polynomial fits to data with statistical uncertainties, by Pablo López Ríos. It uses Monte Carlo resampling to obtain uncertainties on quantities of interest, such as values and derivatives of the fit function, intersections between fits to different datasets, etc. 

[pygslib](https://github.com/opengeostat/pygslib): GSLIB (Geostatistical Software LIBrary) Fortran code wrapped into python

[pymc2](https://github.com/pymc-devs/pymc2): Python module with Fortran code that implements Bayesian statistical models and fitting algorithms, including Markov chain Monte Carlo, by Chris Fonnesbeck et al. Its flexibility and extensibility make it applicable to a large suite of problems. 

[quantregpy](https://github.com/quantregpy/quantregpy): code for quantile regression by Roger Koenker with a Python interface. The R package is [here](https://github.com/cran/quantreg)

[RefbasedMI](https://github.com/UCL/RefbasedMI): R package with Fortran code for Reference-based multiple imputation for sensitivity analysis of longitudinal trials with protocol deviation, by KMcgrathUCL et al.

[RegressionPooledDilution](https://github.com/mswarasi/RegressionPooledDilution): R and FORTRAN programs associated with the article, “Group testing regression models with dilution submodels”, by mswarasi

[Regression via Nonsmooth Optimization](https://github.com/SnTa2019/Regression-via-Nonsmooth-Optimization): optimization based regression algorithms introduced by Sona Taheri and co-authors

[robust](https://github.com/valentint/robust): R package with Fortran code for robust covariance estimation (scatter and location), linear regression, generalized linear models, and Gamma, Weibull, and lognormal parameter estimation, by Jeff Wang et al.

[rpact.as251](https://github.com/rpact-com/rpact.as251): R package that integrates Charles Dunnett's AS 251 FORTRAN 77 algorithm from the paper [Multivariate Normal Probability Integrals with Product Correlation Structure](https://academic.oup.com/jrsssc/article/38/3/564/6985491), <i>Journal of the Royal Statistical Society Series C: Applied Statistics</i> (1989) 

[rrcov](https://github.com/valentint/rrcov): R package with Fortran and C code providing scalable robust estimators with high breakdown point and covering a large number of robustified multivariate analysis methods, starting with robust estimators for the multivariate location and covariance matrix (MCD, MVE, S, MM, SD), the deterministic versions of MCD, S and MM estimates and regularized versions (MRCD) for high dimensions, by Valentin Todorov 

[sampleSTAT](https://github.com/haniibrahim/sampleSTAT): command-line application to determine sampling distributions, by Hani Andreas Ibrahim. It goes a lot further than arithmetic mean and standard deviation.

[Skyborn](https://github.com/QianyeSu/Skyborn): ultra-fast spatial trend calculation and climate index regression analysis for atmospheric data, by Qianye Su

[SLICE](https://github.com/ericlindsey/slice): efficient N-Dimensional Monte Carlo inversion algorithm, by ericlindsey

[SmoothHazard](https://github.com/tagteam/SmoothHazard): R package with Fortran code for smooth hazard models for interval-censored data with applications to survival and illness-death models, by Thomas Alexander Gerds et al.

[SparseReg](https://github.com/Hua-Zhou/SparseReg): Matlab toolbox for sparse regression calling Fortran code, by Hua-Zhou Hua Zhou and Brian Gaines

[Spatial Locally Weighted Regression](https://github.com/XiaosuTong/Spaloess): enhancements to the loess implementation that comes with base R, by XiaosuTong. Most of computation in FORTRAN are kept as same in loess function except the distance calculation.

[splpak](https://github.com/jacobwilliams/splpak): routines for fitting (least squares) a multidimensional cubic spline to arbitrarily located data. It also contains routines for evaluating this spline (or its partial derivatives) at any point. This is a modernization by Jacob Williams of the double precision SPLPAK files from NCL.

[statislib](https://github.com/Jim-215-Fisher/statislib): library for statistical distributions, by Jim-215-Fisher. The library includes various distributions' random number generators, probability density function or probability mass function, and cumulative distribution function.

[StatLib](https://github.com/jacobwilliams/StatLib): codes from the journal Applied Statistics, mostly in Fortran 77 or earlier standards. Alan Miller's translations of some of them to Fortran 90 are [here](https://jblevins.org/mirror/amiller/#apstat).

[statTools](https://github.com/AstroFloyd/statTools): command-line tools for simple statistics, by AstroFloyd

[STooDs](https://github.com/STooDs-tools/STooDs): framework to build and estimate probabilistic models for data varying in space, time or other dimensions, by Ben Renard

[System of Sequential Assimilation Modules (sesam)](https://github.com/brankart/sesam): perform the various basic operations that are required in sequential data assimilation systems. These operations include square root or ensemble observational updates (with global or local parameterization of the forecast error statistics), adaptive statistical parameterizations, anamorphosis transformations, or the computation of truncated Gaussian estimators.

[treat](https://github.com/plopezrios/treat): tail-regression estimator analysis toolbox to analyze samples distributed according to heavy-tailed distributions of known tail indices, by plopezrios

[tweedie](https://github.com/PeterKDunn/tweedie): R code for Tweedie density calculations, including Fortran 77, by Peter K. Dunn

[wvdecomp](https://github.com/avikhlinin/wvdecomp): wavelet decomposition algorithm, by Alexey Vikhlinin. A write-up describes its use to restore images with Gaussian or Poisson noise.

[XA_GRM](https://github.com/mommy003/XA_GRM): estimates the genomic relationship matrix (GRM) in combined population using ancestry-specific allele frequency and ancestry-specific genetic architecture. Associated paper: Momin, M. M., Shin, J., Lee, S., Truong, B., Benyamin, B., & Lee, S. H. (2021). [A novel method for an unbiased estimate of cross-ancestry genetic correlation using individual-level data](https://www.nature.com/articles/s41467-023-36281-x). Nature communications, 2023. 14(722).

## Strings
[bstrith](https://github.com/degawa/bstrith): provides procedures for arithmetic operations on binary numbers in strings, by Tomohiro Degawa

[CaseConverter](https://github.com/koseiohara/CaseConverter): module to convert strings between lowercase and uppercase, by Kosei Ohara

[corvus-regex-ecma262-fortran](https://github.com/corvus-dotnet/corvus-regex-ecma262-fortran): ECMA-262 (JavaScript) regular expressions for Fortran: a binding to the corvus-regex-ecma262 C library through ISO_C_BINDING, over UTF-8 and UTF-16, for fpm and CMake, by Matthew Adams

[enclose](https://github.com/degawa/enclose): procedures for enclosing a string in brackets, by Tomohiro Degawa

[FortCharConv](https://github.com/Niranama/FortCharConv): converts character strings to numbers, by Niranama. The conversions between string and floating-point (real) number are based on various binary-decimal conversion algorithms including Dragonbox, Ryu, Schubfach, Clinger and Eisel-Lemire.

[fortran202x_split](https://github.com/milancurcic/fortran202x_split): Fortran implementation of the Fortran 202X split intrinsic subroutine, by Milan Curcic and Sebastian Ehlert

[fortran-ascii](https://github.com/ivan-pi/fortran-ascii): functions which operate on ASCII characters, by Ivan Pribec, aiming to reproduce the functionality found in <ctype.h> header of the C standard library or std.ascii namespace from the D runtime library.

[fortran-fast-float](https://github.com/perazz/fortran-fast-float): port by Federico Perini of the [Eisel-Lemire fast float parsing algorithm](https://github.com/fastfloat/fast_float), via the C99 single-header port [ffc.h](https://github.com/kolemannix/ffc.h). It parses ASCII decimal strings into `real32`, `real64`, `int32`, and `int64` values with exact rounding, typically 4-10x faster than `read(str, *)`. Parses ASCII decimal strings into real32, real64, int32, and int64 values with exact rounding, typically 4-10x faster than read(str, *).

[fortran-nlp-kernels](https://github.com/suwesh/fortran-nlp-kernels): provides a Python API for exact word-shingle Jaccard search and exact dense-vector search while executing the computational kernels in compiled Fortran, OpenMP, and OpenBLAS code, by Suwesh Sah

[fortran-shlex](https://github.com/perazz/fortran-shlex): port by Federico Perini of Python's [shlex](https://docs.python.org/3/library/shlex.html) shell-like lexer. The interface comes with two functions, `split` which parses a command-like string and returns an array of allocatable character strings; and `shlex` that performs the same, but returns a list of `type(shlex_token)` tokens.

[fortran-strings](https://github.com/eengl/fortran-strings): library and module which contains functions for common string manipulations, by eengl

[Fortran-String-to-Real](https://github.com/Carltoffel/Fortran-String-to-Real): converts strings to reals without using an internal read, by Carltoffel. [Fortran-String-to-Num](https://github.com/jalvesz/Fortran-String-to-Num) is a fork by jalvesz that aims for further improvements on the ASCII to numerical data conversion.

[fortran-string-utf-8](https://github.com/guntherwillems/fortran-string-utf-8): module to convert a native character string to an array of UTF-8 characters that behaves as a UTF-8 string, by Gunther Willems

[Fortran Tokenizer](https://github.com/14NGiestas/fortran-tokenizer): basic tokenizer that allows users to easily customize its behavior by defining a function that receives a `character(*), intent(in) :: token` and returns `.true.` if the string received by the function is a valid token, by Ian Giestas Pauli

[Forts](https://github.com/canulasunal/Forts): provides basic string manipulation capabilities -- `replace`, `startswith`, `endswith`, `copy`, by Can Ulas Unal

[fString](https://github.com/dpettas/fString): contains methods to add strings to values or split the context of a string of more than one substrings or even extract specific values using the pattern method, by Dionisis Pettas. The main idea comes from Python and how uses its strings.

[fsys](https://github.com/jchristopherson/fsys): library by Jason Christopherson containing system operations and supporting types: `string`, similar to the `iso_varying_string`, but with a few differences and a few additional operations, and `string_builder`, a type that allows concatenating strings while minimizing memory reallocation operations, that behaves similarily to the .NET `StringBuilder` class

[iso_varying_string](https://github.com/everythingfunctional/iso_varying_string): implementation of the ISO_VARYING_STRING module as defined in the ISO standard, by Brad Richardson

[M_io](https://github.com/urbanjost/M_io): collection of procedures that create a simple interface for common I/O tasks not conveniently done with intrinsic I/O procedures, by urbanjost

[M_overload](https://github.com/urbanjost/M_overload): overloads of standard operators and intrinsic procedures, including // to concatenate any two intrinsic types into a stringby urbanjost, a format operator to convert a variable to a string, `int` and `real` for string and logical arguments, `merge` for strings of different lengths, == and /= for logical variables, by urbanjost

[M_strings](https://github.com/urbanjost/M_strings): modules for processing strings. Routines for parsing, tokenizing, changing case, substituting new strings for substrings, locating strings with simple wildcard expressions, removing tabs and line terminators and other string manipulations are included

[parff](https://github.com/everythingfunctional/parff): functional style parser combinator library, by Brad Richardson and Patrick Raynaud. By using a library like this, it is possible to implement parsers for complex formats by composing independent little pieces. 

[regex_f](https://github.com/sgeard/regex_f): wrapper by sgeard of the regex engine in Tcl by Henry Spencer

[ryu_fortran](https://github.com/St-Maxwell/ryu_fortran): Ryu algorithm which converts floating point numbers to decimal strings, by St Maxwell. It is more effective than internal file approach. This implementation is based on the Scala version of Ryu.

[scanner](https://github.com/freevryheid/scanner): text scanner for parsing, by Andre Smit

[strff](https://github.com/everythingfunctional/strff): library of string functions, by Brad Richardson

[StringiFor](https://github.com/szaghi/StringiFor): Strings Fortran Manipulator with steroids, by szaghi

[stringmod](https://github.com/tcanich/stringmod): Fortran 2008 module by Tom Canich providing string manipulation functions: strtok, ntoken, to_upper, to_lower, rev

[stringParseMods](https://github.com/stewmasterj/stringParseMods): routines for easy string parsing and for geometric domains, by Ross J. Stewart

[strith](https://github.com/degawa/strith): converts a variable representing a long integer into a string by performing arithmetic operations on numbers in strings, by Tomohiro Degawa

[utf8f](https://github.com/yymmt742/utf8f): set of functions useful for handling utf-8 strings, such as `len`, `codepoint`, `width`, `category`, and `easta_property`, by yymmt742

[utf8-f](https://github.com/St-Maxwell/utf8-f): UTF-8 manipulation, by St-Maxwell. The underlying data in a utf8_string object is a deferred-length string of <br>`character(len=:, kind=c_char)` type.

## Time Series
[ACFbyFFT](https://github.com/lingtikong/ACFbyFFT): evaluates the auto(cross)-correlation of data in one or more columns of a file, by using the fftw 3.1.2 libraries, by lingtikong

[burg_method_fortran](https://github.com/vzbrodov/burg_method_fortran): library for Burg autoregressive modelling and Maximum Entropy Method (MEM) spectral estimation of complex-valued time series, by vzbrodov

[Butterworth-Filter](https://github.com/YoushanLiu/Butterworth-Filter): arbitrary-order Butterworth IIR Filter Zero-phase forward and reverse digital IIR filtering, by Youshan Liu

[BVARmml](https://github.com/dingshutong/BVARmml): variable selection in Bayesian VAR models via marginalization of marginal likelihood, by dingshutong

[CWT](https://github.com/khaors/CWT): calculates the Continuous Wavelet Transform of a signal using the Morlet and Mexican Hat mother wavelets, by Oscar Garcia-Cabrejo

[dynamics](https://github.com/jchristopherson/dynamics): library of routines for the analysis of dynamic systems, by Jason Christopherson. It can compute linear frequency response functions for LTI systems, perform modal analysis of an LTI system, compute the frequency response of nonlinear systems in such a manner as to expose nonlinear behaviors such as jump phenomenon, and fit transfer functions to experimental data.

[EnKF_analysis](https://github.com/geirev/EnKF_analysis): EnKF (Ensemble Kalman Filter) analysis routines in Fortran 90, by Geir Evensen. Stochastic and SQRT formulations with subspace inversion. There is a related [book](https://enkf.nersc.no/).

[Exponentes-de-Lyapunov](https://github.com/Cygnus000/Exponentes-de-Lyapunov): code by Cygnus000 for the algorithm of the paper [Lyapunov Characteristic Exponents for smooth dynamical systems and for hamiltonian systems; a method for computing all of them.](https://link.springer.com/article/10.1007/BF02128236), by Giancarlo Benettin et al., Meccanica (1980)

[FortranCWT](https://github.com/WangYun1995/FortranCWT): fast implementation of the Continuous Wavelet Transform of the 1D signals, by WangYun1995

[fortsa](https://github.com/zoziha/fortsa): univariate time series analysis and ARIMA modeling package, by zoziha

[fortress](https://github.com/eph/fortress): tools for Bayesian estimation of time series models, by eph

[Fortran90-Gaussian-Mixture-ARMA-GARCH](https://github.com/saveriocolla90/Fortran90-Gaussian-Mixture-ARMA-GARCH): implements a Gaussian Mixture ARMA-GARCH model to fit a generic time series with zero mean and gaussian distributed standard deviations, by saveriocolla90

[GARCH](https://github.com/Beliavsky/GARCH): simulation and estimation of ARCH and GARCH processes, used to model the time-varying standard deviation (volatility) of asset returns, with conditional distributions such as the normal, Laplace, and Student t, by Beliavsky

[markov_fortran-](https://github.com/barisbarisgithub/markov_fortran-): modern, functional-first, higher-order (N-th degree) Markov Chain library with native ISO_C_BINDING support, by Barış Barış. Designed for high performance and seamless integration with Python, C++, and Rust.

[midasmlpy](https://github.com/jstriaukas/midasmlpy): Python package with Fortran code implementing estimation and prediction methods for high-dimensional mixed-frequency (MIDAS) time-series and panel data in regression models. An associated paper is [Machine learning time series regressions with an application to nowcasting](https://www.tandfonline.com/doi/full/10.1080/07350015.2021.1899933), by Babii, A., Ghysels, E., & Striaukas, J., Journal of Business & Economic Statistics (2022). There are also [R](https://github.com/jstriaukas/midasml) and [Matlab](https://github.com/jstriaukas/midasml_mat) versions.

[KFAS: R Package for Exponential Family State Space Models](https://github.com/helske/KFAS): provides tools for modelling exponential family state space models such as structural time series, ARIMA models, generalized linear models and generalized linear mixed models, by Jouni Helske et al., with underlying Fortran 95 code

[nsmarkov-fortran](https://github.com/gfell/nsmarkov-fortran): subroutines to construct Markov chain approximations of (non-stationary) AR(1) processes as described in the paper [Markov-Chain Approximations for Life-Cycle Models"](https://www.sciencedirect.com/science/article/abs/pii/S1094202519301565) by Giulio Fella, Giovanni Gallipoli and Jutong Pan, <i>Review of Economic Dynamics</i> (2019)

[Parallel Data Assimilation Framework (PDAF)](https://github.com/PDAF/PDAF): unified framework for data assimilation with the aim to reduce development effort for data assimilation while providing high computational efficiency, by Lars Nerger et al.

[python-bls](https://github.com/dfm/python-bls): Python bindings for the original Fortran implementation of the Box Least Squares (BLS) algorithm from the paper [A box-fitting algorithm in the search for periodic transits](https://www.aanda.org/articles/aa/full/2002/31/aa2422/aa2422.right.html), by G. Kovacs et al., Astronomy & Astrophysics (2002)

[REDFIT-X](https://github.com/kristinbjorg/REDFIT-X-Cross-spectral-analysis-of-unevenly-spaced-paleoclimate-time-series): cross-spectral analysis of unevenly spaced paleoclimate time series, by kristinbjorg et al.

[sacbook](https://github.com/ghfbsd/sacbook): online analysis methods provided in [The Seismic Analysis Code: A Primer and User's Guide](https://www.cambridge.org/us/academic/subjects/earth-and-environmental-science/solid-earth-geophysics/seismic-analysis-code-primer-and-users-guide?format=HB&isbn=9781107045453) by George Helffrich, James Wookey, and Ian Bastow

[setpar](https://github.com/wan9c9/setpar): code by wan9c9 related to the paper "Self-excited Threshold Poisson Autoregression Model"

[SIGNAL](https://github.com/i-a-morozov/SIGNAL): frequency estimation, quasiperiodic decomposition and chaos indicators, by i-a-morozov

[signal_subspace](https://github.com/scivision/signal_subspace): 1-D and ensemble signal subspace analysis with methods such as Esprit and RootMusic in Fortran, C, and Python, from scivision, based in part upon the [Spectral Analysis Lib public domain code](https://github.com/vincentchoqueuse/spectral_analysis_project). The core subspace code is written in Fortran 2008 and is called from other languages (Python, C).

[SLICOT System Identification Toolbox](https://github.com/SLICOT/SLICOT-SystemIdentification): includes SLICOT-based MATLAB and Fortran tools for linear and Wiener-type, time-invariant discrete-time multivariable systems. Subspace-based approaches MOESP - Multivariable Output-Error state SPace identification, N4SID - Numerical algorithms for Subspace State Space System IDentification, and their combination, are used to identify linear systems, and to initialize the parameters of the linear part of a Wiener system. See also [SLICOT Basic Systems and Control Toolbox](https://github.com/SLICOT/SLICOT-BasicControl) and [SLICOT Library](https://github.com/SLICOT/SLICOT-Reference).

[spectrum](https://github.com/jchristopherson/spectrum): library containing signal analysis routines with a focus towards spectral routines, by Jason Christopherson

[system_dynamics](https://github.com/quimbp/system_dynamics): code for simulation of dynamical systems and data assimilation, by Joaquim Ballabrera

[tidybench](https://github.com/sweichwald/tidybench): TIme series DiscoverY has four algorithms for causal structure learning for time series: SLARAC (Subsampled Linear Auto-Regression Absolute Coefficients), QRBS (Quantiles of Ridge regressed Bootstrap Samples), LASAR (LASso Auto-Regression), and SELVAR (Selective auto-regressive model), by sweichwald

[time-series](https://github.com/Beliavsky/time-series): time series analysis algorithms translated from R packages, covering both univariate and multivariate models, linear and nonlinear models, and models of both the conditional mean and conditional variance (GARCH), by Beliavsky

[timeseries](https://github.com/rhandberg/timeseries): fast, optimized tools for working with times series data, using OpenMP for parallelisation, by Rasmus Handberg. Calculates weighted frequency power spectra of un-evenly sampled data, filter and extracts frequencies.

[Timeslab](https://github.com/Beliavsky/Timeslab): Fortran 77 time series package by H. Joseph Newton to accompany his book "Timeslab: A Time Series Analysis Laboratory" (1988)

[Time-Weighted Dynamic Time Warping (twdtw)](https://github.com/vwmaus/twdtw): R package with Fortran code for quantifying time series similarity, applicable to multi-dimensional time series of various resolutions. Associated paper: Maus, V., Camara, G., Appel, M., & Pebesma, E. (2019). [dtwSat: Time-Weighted Dynamic Time Warping for Satellite Image Time Series Analysis in R](https://www.jstatsoft.org/article/view/v088i05). Journal of Statistical Software, 88(5), 1-31.

[Tisean](https://github.com/gazeek/Tisean): analysis of time series with methods based on the theory of nonlinear deterministic dynamical systems, or chaos theory, by Rainer Hegger et al.

[TOMS Algorithm 675](https://github.com/ivan-pi/TOMS-Algorithm-675): subroutines for computing the square root covariance filter and square root information filter in dense or Hessenberg forms, by ivan-pi

[Time Series Analysis with State Space Model (TSSS)](https://github.com/cran/TSSS): R package with underlying Fortran code, used in the book [Introduction to Time Series Modeling with Applications in R, 2nd ed.](https://www.routledge.com/Introduction-to-Time-Series-Modeling-with-Applications-in-R/Kitagawa/p/book/9780367187330), by Genshiro Kitagawa

[urca](https://github.com/cran/urca): R package with Fortran subroutines to estimate critical values and P values for unit root and cointegration tests, by James G. MacKinnon

[vector_fit](https://github.com/chrissmartt/vector_fit): code by Chris Smartt for the [vector fitting](https://www.sintef.no/projectweb/vectorfitting/) algorithm of the paper [Rational approximation of frequency domain responses by vector fitting](https://ieeexplore.ieee.org/document/772353), by  B. Gustavsen and A. Semlyen, IEEE Trans. Power Delivery, vol. 14, no. 3, pp. 1052-1061, (1999) 

[wavelets](https://github.com/chris-torrence/wavelets): Torrence & Compo Wavelet Analysis Software

[wavepack](https://github.com/zoziha/wavepack): computes the wavelet transform of a time series, and significance levels, by zoziha

[x13binary](https://github.com/x13org/x13binary): R package with Fortran code for the X-13ARIMA-SEATS Seasonal Adjustment Program of the U.S. Census Bureau. Fits models in which the mean function of the time
series (or its logs) is described by a linear combination of regressors, and the covariance structure of the series is that of an ARIMA process, with built-in regressors for directly estimating various flow and stock trading day effects and holiday effects.

## Unclassified
[betti-decomposition](https://github.com/antonio-leitao/betti-decomposition): Betti Decomposition of simplicial complexes, by António Leitão

[clotran](https://github.com/jborden/clotran): Clojure, hosted on Fortran, by James Borden. It runs Rich Hickey's actual clojure/core.clj, vendored from clojure/clojure at the clojure-1.12.6 release, with every class written in clotran's name -- a mechanical rewrite, upstream/derive. 

[Consolidated Fire and Smoke Transport (CFAST)](https://github.com/firemodels/cfast): two-zone fire model that predicts the thermal environment caused by a fire within a compartmented structure, from firemodels

[DAGLIB](https://github.com/jacobwilliams/daglib): modern Fortran module for creating and manipulating directed acyclic graphs (DAGs), by Jacob Williams and Damian Rouson. It includes a toposort feature, and also the ability to generate files in the GraphViz "dot" notation.

[DistTab](https://github.com/NickAbel/DistTab): library being developed for use with combustion codes that use spray flame lookup tables, by NickAbel

[dwnominate](https://github.com/wmay/dwnominate): provides a simplified R interface by Will May to the DW-NOMINATE roll call scaling program, based on Fortran code of Keith Poole. DW-NOMINATE (Dynamic Weighted NOMINAl Three-step Estimation) estimates dynamic models of legislator ideology using roll call votes, and can efficiently estimate static ideology models across multiple legislative sessions.

[fds](https://github.com/firemodels/fds): Fire Dynamics Simulator (FDS) is a large-eddy simulation (LES) code for low-speed flows, from firemodels, with an emphasis on smoke and heat transport from fires.

[finbound](https://github.com/Nkzono99/finbound): internal boundary processing library, by Nkzono99

[FortranBot](https://github.com/foxtran/FortranBot): simple Telegram bot for generating LaTeX pictures in private messages and inline mode, by foxtran

[Fortran---CGAL-polyhedra](https://github.com/LadaF/Fortran---CGAL-polyhedra): bindings to the CGAL library to query to find whether a point is inside of a polyhedron and their distance, by Vladimír Fuka

[graphlib](https://github.com/grofz/graphlib): library providing graph data structures and algorithms, by Zdenek Grof

[graphstruc](https://github.com/nedtaylor/graphstruc): library that provides an implementation of graph structures in the form of a derived type, by Ned Thaddeus Taylor

[RADCAL](https://github.com/firemodels/radcal): library of subroutines for calculating radiative properties of gaseous species and soot, from firemodels. It computes the spectral properties of the radiation participating species at discrete values of the spectrum (expressed either in wavenumber or in wavelength) and temperature, and returns two alternative mean absorption coefficients for each spectral band.

[retrocomputing](https://github.com/hughcoleman/retrocomputing): exploring IBM 704 FORTRAN, by Hugh Coleman. [PyFortran](https://github.com/mdoege/PyFortran) is a Python interpreter for early FORTRAN, i.e. to run programs written for FORTRAN on the IBM 704 and FORTRAN / GOTRAN for the IBM 1620 or FORTRANSIT on the IBM 650, by mdoege

[strengthcalc](https://github.com/piotrbajdek/strengthcalc): strengthcalc employs mathematical formulae from Mayhew et al. (1992) and Wathen (1994) to estimate the maximum weight one can lift in a single repetition of a physical exercise (known as 1RM: one repetition maximum), by Piotr Bajdek

## Unit Testing
[f90tw](https://github.com/loudove/f90tw): provides Fortran wrappers for a limited subset of the Boost and Google test frameworks functionality, by loudove. At the same time, it offers a rather simple mechanism for setting up and managing test suites in Fortran projects. 

[ForDebug](https://github.com/gha3mi/fordebug): library designed for debugging Fortran code, especially within pure procedures, by Seyed Ali Ghasemi

[fort_test](https://github.com/archermarx/fort_test): very lightweight testing framework that supports basic assertions and running of test sets, by Thomas Marks

[fortran-testanything](https://github.com/dennisdjensen/fortran-testanything): test library supporting the Test Anything Protocol (TAP) inspired by Perl's Test::More module, by dennisdjensen

[fortran_tester](https://github.com/pdebuyl/fortran_tester): provides routines to check equality or closeness between variables and count the errors, by Pierre de Buyl

[fortran_test_helper](https://github.com/jchristopherson/fortran_test_helper): library to provide assistance to testing, by Jason Christopherson

[ForUnitTest](https://github.com/gha3mi/forunittest): simple, object-oriented unit testing framework, by Seyed Ali Ghasemi.

[fortran-unit-test](https://github.com/dongli/fortran-unit-test): unit test library in Fortran to encourage scientific programmer to write tests, by dongli

[Fortran-Unit-Test](https://github.com/richmorrison/Fortran-Unit-Test): shows how to link Fortran code with C/C++ and a testing framework such as Google Test, by Rich Morrison

[Fortran Unit Test Library](https://github.com/zhenkunl/Fortran_UnitTest): pure Fortran library using Object-Oriented Programming (OOP), by zhenkunl. It is strongly inspired by [Zofu](https://github.com/acroucher/zofu), and its output format is derived from [fortran-unit-test](https://github.com/dongli/fortran-unit-test). 

[Fortran Unit Test Framework (FortUTF)](https://github.com/artemis-beta/FortUTF): unit test framework written purely in Fortran to be compatible with as many projects as possible, by Kristian Zarębski

[Fortran Unit Testing Objects (Fortuno)](https://github.com/aradi/fortuno): flexible and extensible Fortran unit testing framework for testing serial, MPI-parallelized and coarray-parallelized applications, by Bálint Aradi

[ftest](https://github.com/ladislavmeri/ftest): minimalistic unit testing, by Ladislav Méri

[FUnit](https://github.com/andreypudov/funit): lightweight library for writing, administering, and running unit tests in Fortran, by Andrey Pudov. It is an instance of the xUnit architecture and provides Fortran programmers a basic testing functionality with a flexible variety of user interfaces.

[FyTest — Instant Fortran unit testing](https://github.com/aradi/fytest): lightweight unit testing framework for Fortran, by Bálint Aradi. Thanks to its header-only design, it can be easily bundled with any Fortran project without creating extra dependencies. 

[julienne](https://github.com/BerkeleyLab/julienne): compiler-portable, unit-testing framework for modern Fortran, including accelerated coarray Fortran software, by Katherine Rasmussen and Damian Rouson

[M_framework](https://github.com/urbanjost/M_framework): aggregate of Fortran modules useful for creating terminal messages, comparing expected values to results, writing logfiles and playback journals and performing unit tests for Fortran, by urbanjost

[par-funnel](https://github.com/degawa/par-funnel): unit test parameterizer using namelist, by Tomohiro Degawa. Par-funnel is not a unit test framework but is intended to be used with other unit test frameworks.

[pFUnit](https://github.com/Goddard-Fortran-Ecosystem/pFUnit): unit testing framework enabling JUnit-like testing of serial and MPI-parallel software written in Fortran, from Goddard-Fortran-Ecosystem. Limited support for OpenMP is also provided in the form of managing exceptions in a thread-safe manner.

[ricemath-fortranio](https://github.com/ricemath/ricemath-fortranio): library for tolerance-based comparison of numerical outputs, recording and replaying procedure calls, and accessing `format`, `namelist` and unformatted binary files from other languages, by Kevin J. Rice

[tap](https://github.com/gzahl/tap): minimal producer implementation of the "Test Anything Protocol" (TAP) in Fortran 90, from gzahl

[test-drive](https://github.com/fortran-lang/test-drive): lightweight, procedural unit testing framework based on nothing but standard Fortran, by Sebastian Ehlert and Jeremie Vandenplas. Integration with meson, cmake and Fortran package manager (fpm) is available.

[testdrive_util](https://github.com/degawa/testdrive_util): provides procedures to improve the convenience of [test-drive](https://github.com/fortran-lang/test-drive), by Tomohiro Degawa

[Testing Or ASsertion Toolkit (TOAST)](https://github.com/thomasms/toast): unit testing library by thomasms and Bob Apthorpe

[Veggies](https://github.com/everythingfunctional/veggies): unit testing framework written using functional programming principles, with the ability to test parallel code, by Brad Richardson et al. As many of its procedures as possible are marked with the pure keyword, while still allowing the framework to test impure code. 

[XFunit](https://github.com/ffadrique/XFunit): object oriented framework to implement unit testing in Fortran 2018, by Fran Martinez Fadrique. Unit testing with XFunit is structured in suites and units. A test suite typically define all test to be implemented for a Fortran module.

## Web Programming
[ForOpenAI](https://github.com/gha3mi/foropenai): library to access the OpenAI API, by Seyed Ali Ghasemi

[ForCompile](https://github.com/gha3mi/forcompile): library to access the Compiler Explorer API, by Seyed Ali Ghasemi

[Fortran + Apache + BSD + sqlite (FABS)](https://github.com/bceverly/FABS): web framework that leverages Fortran for the middle-tier, by bceverly. The client is a standard HTML5/CSS3/Javascript that talks to a REST API that is exposed by the Fotran middle-tier code via an Apache content filter using CGI.

[fortran-machine](https://github.com/mapmeld/fortran-machine): MVC web stack written in Fortran 90, by Nick Doiron et al.

[github-org-analyzer](https://github.com/rajkumardongre/github-org-analyzer): procedures to analyze GitHub organizations and retrieve valuable information about their repositories, by Rajkumar Dongre. By leveraging the power of the http-client package, this analyzer fetches data from the GitHub API to generate insightful reports.

[http-client](https://github.com/fortran-lang/http-client): HTTP client library, by Rajkumar Dongre and Milan Curcic

## XML
[fox](https://github.com/andreww/fox): XML library by andreww et al.

[FoXy](https://github.com/Fortran-FOSS-Programmers/FoXy): XML parser, from Fortran-FOSS-Programmers

[xml-fortran](https://github.com/paulromano/xml-fortran): parser for XML-files by paulromano, based on Arjen Markus' project

[xmlf90](https://github.com/rscircus/xmlf90): XML Fortran 90 Library by rscircus et al.































































