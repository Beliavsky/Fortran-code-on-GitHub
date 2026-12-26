## Climate and Weather

* [Global Atmosphere and Climate Models](#global-atmosphere-and-climate-models) (13)
* [Regional and Mesoscale Weather Models](#regional-and-mesoscale-weather-models) (7)
* [Large-Eddy Simulation, Clouds, and Microphysics](#large-eddy-simulation-clouds-and-microphysics) (9)
* [Radiation Schemes](#radiation-schemes) (7)
* [Land Surface Models](#land-surface-models) (3)
* [Model Infrastructure and Coupling](#model-infrastructure-and-coupling) (5)
* [Weather Data Formats and Processing](#weather-data-formats-and-processing) (14)
* [Diagnostics, Analysis, and Downscaling](#diagnostics-analysis-and-downscaling) (10)
* [Machine Learning for Weather and Climate](#machine-learning-for-weather-and-climate) (3)
* [Fire Danger and Climate Impacts](#fire-danger-and-climate-impacts) (4)
* [Educational and Toy Models](#educational-and-toy-models) (4)
* [Ocean, Waves, and Storm Surge](#ocean-waves-and-storm-surge) (5)

### Global Atmosphere and Climate Models

[E3SM](https://github.com/E3SM-Project/E3SM): Energy Exascale Earth System Model source code, by E3SM-Project

[fv3gfs](https://github.com/NOAA-EMC/fv3gfs): Finite­ Volume Cubed-Sphere dynamical core (FV3) Global Forecasting System (GFS), from NOAA-EMC

[GFDL_atmos_cubed_sphere](https://github.com/NOAA-GFDL/GFDL_atmos_cubed_sphere): GFDL atmos_cubed_sphere dynamical core code, from NOAA-GFDL

[Global Environmental Multiscale Model (GEM)](https://github.com/ECCC-ASTD-MRD/gem): integrated forecasting and data assimilation system developed by the Atmospheric Numerical Prediction Research Section, Meteorological Research Division, of Environment and Climate Change Canada.

[Global-Regional Integrated Forecast System (GRIST)](https://github.com/GRIST-Dev/GRIST): atmospheric model framework system that aims at the development of global-regional and weather-climate integration. An associated paper is [Intercomparison of two model climates simulated by a unified weather-climate model system (GRIST), part II: Madden–Julian oscillation](https://link.springer.com/article/10.1007/s00382-024-07527-1), by Zhen Fu et al., <i>Climate Dynamics</i> (2025).

[LMDZE](https://github.com/lguez/LMDZE): simplified version of the [LMDZ](http://lmdz.lmd.jussieu.fr/) atmospheric general circulation model, by Lionel Guez. It has evolved aiming at clarity and robustness of the source code, taking advantage of modern features of the Fortran language.

[MITgcm](https://github.com/MITgcm/MITgcm): A numerical model designed for study of the atmosphere, ocean, and climate, MITgcm’s (General Circulation Model) flexible non-hydrostatic formulation enables it to efficiently simulate fluid phenomena over a wide range of scales; its adjoint capabilities enable it to be applied to sensitivity questions and to parameter and state estimation problems.

[Model for Prediction Across Scales (MPAS)](https://github.com/MPAS-Dev/MPAS-Model): develops atmosphere, ocean, and other earth-system simulation components for use in climate, regional climate, and weather studies. The primary development partners are the climate modeling group at Los Alamos National Laboratory (COSIM) and the National Center for Atmospheric Research.

[Model of an idealized Moist Atmosphere (MiMA)](https://github.com/mjucker/MiMA): intermediate-complexity General Circulation Model with interactive water vapor and full radiation. It is published in M Jucker and EP Gerber, 2017: [Untangling the annual cycle of the tropical tropopause layer with an idealized moist model](https://journals.ametsoc.org/view/journals/clim/30/18/jcli-d-17-0127.1.xml), Journal of Climate 30, 7339-7358.

[scream](https://github.com/E3SM-Project/scream): global atmosphere model targeted towards 3 km ("cloud resolving") resolution. It is part of the Energy Exascale Earth System Model (E3SM)

[speedy.f90](https://github.com/samhatfield/speedy.f90): intermediate complexity atmospheric general circulation model written in modern Fortran, by Sam Hatfield and Leo Saffin It is based on [SPEEDY](http://users.ictp.it/~kucharsk/speedy-net.html), developed by Fred Kucharski, Franco Molteni and Martin P. King.

[Unified Forecast System (UFS) weather model](https://github.com/ufs-community/ufs-weather-model): weather model is used in several of the UFS applications, including the medium-range weather application and the short-range weather application.

[wavetrisk_hydrostatic](https://github.com/kevlahan/wavetrisk_hydrostatic): dynamically adaptive wavelet-based experimental climate model that provides global three-dimensional atmosphere or ocean models, by kevlahan and Thomas Dubos. It solves the multilayer shallow water equations with Lagrangian vertical coordinates in Boussinesq form using a mimetic method similar to that of [DYNAMICO](https://github.com/terrayl/Dynamico).


### Regional and Mesoscale Weather Models

[High-resolution Intermediate Complexity Atmospheric Research model (HICAR)](https://github.com/HICAR-Model/HICAR): variant of the Intermediate Complexity Atmospheric Research (ICAR) model developed for sub-kilometer resolutions. Associated preprint: Reynolds, D. S., et al., [The High-resolution Intermediate Complexity Atmospheric Research (HICAR v1.0) Model Enables Fast Dynamic Downscaling to the Hectometer Scale](https://gmd.copernicus.org/preprints/gmd-2023-16/gmd-2023-16.pdf), Geosci. Model Dev. (2023) in review

[Hurricane Analysis and Forecast System (HAFS)](https://github.com/hafs-community/HAFS): Unified Forecast System (UFS) hurricane application, an FV3 (Finite­ Volume Cubed-Sphere Dynamical Core) based multi-scale model and data assimilation system capable of providing tropical cyclone (TC, including hurricane and typhoon) analyses and forecasts of the inner core structure

[icar](https://github.com/NCAR/icar): Intermediate Complexity Atmospheric Research Model (ICAR), from NCAR, a simplified atmospheric model designed primarily for climate downscaling, atmospheric sensitivity tests, and hopefully educational uses

[RegCM](https://github.com/ictp-esp/RegCM): Regional Climate Model system RegCM, originally developed at the National Center for Atmospheric Research (NCAR), is maintained in the Earth System Physics (ESP) section of the ICTP.

[Regional Atmospheric Modeling System (RAMS)](https://github.com/RAMSmodel/RAMS): highly versatile numerical code
developed by several groups over the years, including the scientists at Colorado State University, the ASTER division of Mission Research Corporation, and ATMET. RAMS is used for
simulating and forecasting meteorological phenomena. 

[Scalable Computing for Advanced Library and Environment (SCALE)](https://github.com/scale-met/scale): basic library for weather and climate model of the earth and planets aimed to be widely used in various models. The SCALE library is developed with co-design by researchers of computational science and computer science.

[WRF](https://github.com/wrf-model/WRF): Weather Research and Forecasting (WRF) model


### Large-Eddy Simulation, Clouds, and Microphysics

[bin-microphysics-model](https://github.com/UoM-maul1609/bin-microphysics-model): bin-microphysics cloud model used in research and teaching, by Paul J. Connolly, who has other projects for cloud physics

[Cloud Layers Unified By Binormals (clubb_release)](https://github.com/larson-group/clubb_release): single-column atmospheric model, with associated preprint [CLUBB-SILHS: A parameterization of subgrid variability in the atmosphere](https://arxiv.org/pdf/1711.03675.pdf), by Vincent E. Larson

[Cloud Model 1 (CM1)](https://github.com/NCAR/CM1): three-dimensional, non-hydrostatic, non-linear, time-dependent numerical model designed for idealized studies of atmospheric phenomena, by David Ahijevych and George H. Bryan

[Dutch Atmospheric Large Eddy Simulation (DALES)](https://github.com/dalesteam/dales): An associated paper is [Large-Eddy Simulation Comparison of Neutral Flow Over a Canopy: Sensitivities to Physical and Numerical Conditions, and Similarity to Other Representations](https://link.springer.com/article/10.1007/s10546-016-0182-5), by H.G. Ouwersloot et al., <i>Boundary-Layer Meteorology</i> (2017)

[dwarf-p-cloudsc](https://github.com/ecmwf-ifs/dwarf-p-cloudsc): standalone mini-app of the ECMWF cloud microphysics parameterization, by Michael Lange, Willem Deconinck, and Balthasar Reuter

[HexKloud](https://github.com/louiswicker/HexKloud): Joe Klemp's toy cloud model modified by NSSL scientists

[System for Atmospheric Modeling (SAM_SRCv6.11)](https://github.com/KuangLab-Harvard/SAM_SRCv6.11): evolved from the Large-Eddy Simulation (LES) model, from KuangLab-Harvard. Documented [here](https://harvardwiki.atlassian.net/wiki/spaces/climatemodeling/pages/54006192/SAM).

[UCLALES-SALSA](https://github.com/UCLALES-SALSA/UCLALES-SALSA): large-eddy model coupled with a detailed sectional microphysics module for aerosol, clouds and precipitation, by Juha Tonttila et al.

[urban Dutch Atmospheric Large Eddy Simulation (u-dales)](https://github.com/uDALES/u-dales): large-eddy simulation (LES) model for urban environments. LES is an approach to turbulence modelling used in computational fluid dynamics to simulate turbulent flows over a wide range of spatial and temporal scales.


### Radiation Schemes

[Cloud-J](https://github.com/geoschem/Cloud-J): multi-scattering eight-stream radiative transfer model for solar radiation based on [Fast-J](https://www.ess.uci.edu/group/prather/scholar_software), originally developed by Michael J. Prather (UCI)

[dinsol-v1.0-linux](https://github.com/Emerson-D-Oliveira/dinsol-v1.0-linux): simulates the incoming solar radiation at the top of the atmosphere following the Milankovitch cycles theory, by Emerson Damasceno Oliveira. The tool is ideal for preparing the boundary conditions of climate models, beyond being a helpful tool for educational purposes.

[ecrad](https://github.com/ecmwf/ecrad): offline version of a radiation scheme suitable for use in atmospheric weather and climate models, from ecmwf

[ExoRT](https://github.com/storyofthewolf/ExoRT): reasonably flexible two-stream radiative transfer code designed for use with 3D climate models, by Eric T. Wolf. In this software, contained are builds for a 1-D offline version, and for directly interfacing with CESM/CAM4.

[PrecisionSpec-Analyzer](https://github.com/Razumovskyy/PrecisionSpec-Analyzer), a high-precision tool for atmospheric absorption calculations over narrow spectral ranges, focusing on detailed spectroscopic analysis using HITRAN and HITEMP data with standard and custom line shapes for terrestrial atmospheric studies, by Mikhail Razumovskiy

[RTE+RRTMGP](https://github.com/earth-system-radiation/rte-rrtmgp) computes radiative fluxes in planetary atmospheres, from earth-system-radiation. RTE+RRTMGP is described in a paper in Journal of Advances in Modeling Earth Systems.

[SPARTACUS-Surface - Canopy radiation scheme](https://github.com/ecmwf/spartacus-surface): computes radiative transfer in complex 3D surface canopies, such as forests and cities, by Robin Hogan and VakankGrang. It makes use of the "SPARTACUS" technique, originally developed for clouds. 


### Land Surface Models

[CTSM](https://github.com/ESCOMP/CTSM): Community Terrestrial Systems Model (includes the Community Land Model of CESM), from ESCOMP

[Noah-OWP-Modular](https://github.com/NOAA-OWP/noah-owp-modular): extended, refactored version of the [Noah-MP](https://github.com/NCAR/noahmp/) land surface model, by K. Jennings et al. In order to ease readability, adaptability, and interoperability, the model has been broken out into a series of modules and data types that represent various components of model information and parameters as well as the energy and water balances.

[NoahMP](https://github.com/ESMWG/NoahMP): Noah with multiparameterization options (NoahMP) land surface model, from ESMWG


### Model Infrastructure and Coupling

[Climate Modelling and Diagnostics Toolkit (climt)](https://github.com/CliMT/climt): Python based library which provides a modular and intuitive approach to writing numerical models of the climate system. climt provides state-of-the art components and an easy-to-use interface to allow writing research quality models without modifying the underlying Fortran code.

[FMS](https://github.com/NOAA-GFDL/FMS): Flexible Modeling System (FMS), from NOAA-GFDL, is a software environment that supports the efficient development, construction, execution, and scientific interpretation of atmospheric, oceanic, and climate system models

[Model Coupling Toolkit (MCT)](https://github.com/MCSclimate/MCT): toolkit to support the construction of highly portable and extensible high-performance couplers for distributed memory parallel coupled models, by Robert Jacob et al.

[multio](https://github.com/ecmwf/multio): package developed by ECMWF that provides an application programming interface (API) for I/O-server functionality for distributed earth-system models and post-processing pipelines of a user-programmable list of actions

[shumlib](https://github.com/metomi/shumlib): libraries which are used by the UM; the UK Met Office's Unified Model, that may be of use to external tools or applications where identical functionality is desired. The hope of the project is to enable developers to quickly and easily access parts of the UM code that are commonly duplicated elsewhere.


### Weather Data Formats and Processing

[Automatic Lidar and Ceilometer Processing Framework (ALCF)](https://github.com/alcf-lidar/alcf): tool for processing of automatic lidar and ceilometer (ALC) data and intercomparison with atmospheric models such as general circulation models (GCMs), numerical weather prediction models (NWP) and reanalyses with a lidar simulator using the COPS instrument simulator framework running offline on model output

[convert_mpas](https://github.com/mgduda/convert_mpas): general conversion utility for MPAS-Atmosphere output files, by Michael Duda and David Ahijevych

[fortran-open-meteo](https://github.com/tkdhss111/fortran-open-meteo): Weather Forecasts Download Server for [Open-meteo](https://open-meteo.com/), by Hisashi Takeda

[fst-tools](https://github.com/ECCC-ASTD-MRD/fst-tools): tools to manipulate [RPN standard files](https://web.unbc.ca/~funnel0/fst2grib/resources/fstd.pdf), from Meteorological Research Informatics Services of Canada

[Himawari_HSD_Reader](https://github.com/simonrp84/Himawari_HSD_Reader): reader for data from Japan's [Himawari satellite](https://en.wikipedia.org/wiki/Himawari_8), by Simon Proud. This utility reads 'raw' HSD format data and can convert it into more friendly formats such as NetCDF4.

[libsim](https://github.com/ARPA-SIMC/libsim): libraries from ARPA-SIMC include a general purpose ''base'' library with modules for handling character variables, csv files, command-line arguments, physical constants, date and time computations, georeferenced coordinates, growable arrays and list structures of any type and other. Another set of libraries is specific to Meteorology and Earth Science and allows to work with gridded and sparse georeferenced data, perform interpolations, statistical processing in time, data quality control, thermodynamic computations.

[libtdlpack](https://github.com/NOAA-MDL/libtdlpack): subset of subroutines from the MOS-2000 Software System for the TDLPACK data format, from NOAA-MDL

[Ml2pl](https://github.com/lguez/Ml2pl): interpolates atmospheric data at model levels to pressure levels, by Lionel Guez. Input and output are in NetCDF format.

[NCAR Command Language (NCL)](https://github.com/NCAR/ncl): scripting language for the analysis and visualization of climate and weather data, from NCAR

[NCEPLIBS G2](https://github.com/NOAA-EMC/NCEPLIBS-g2): Utilities for coding/decoding GRIB2 messages, by Hang Lei et al. This library contains Fortran 90 decoder/encoder routines for GRIB edition 2, as well as indexing/searching utility routines.

[prepbufr_decoder](https://github.com/ShawnMurdzek-NOAA/prepbufr_decoder): decode prepBUFR files to CSVs and encode CSVs to prepBUFR files, by Shawn Murdzek. BUFR (Binary Universal Form for the Representation of meteorological data) is Table Driven Data Representation Forms approved by the World Meteorological Organization (WMO) for operational use since 1988. 

[prodsim](https://github.com/ARPA-SIMC/prodsim): collection of shell scripts and Fortran programs based on libsim, by Davide Cesari and ddales3. It is designed for processing raw numerical weather prediction (NWP) model output data and perform physically-based operations in order to obtain postprocessed data

[pytdlpack](https://github.com/eengl/pytdlpack): Python interface for reading and writing TDLPACK data, by eengl

[weather-buoys](https://github.com/modern-fortran/weather-buoys): Processing weather buoy data in parallel, from modern-fortran


### Diagnostics, Analysis, and Downscaling

[2L-DRM](https://github.com/erickjomp/2L-DRM): code associated with paper [Two-Layer Dynamic Recycling Model (2L-DRM): Learning from Moisture Tracking Models of Different Complexity](https://journals.ametsoc.org/view/journals/hydr/21/1/jhm-d-19-0101.1.xml), by F. Dominguez et al., <i>Journal of Hydrometeorology</i> (2020)

[CAPE](https://github.com/KlemensBarfus/CAPE): calculates Convectively Available Potential Energy (CAPE), which describes the instabilily of the atmosphere and provides an approximation of updraft strength within a thunderstorm, by Klemens Barfus

[CRUST](https://github.com/ClimaticResearchUnit/CRUST): Climatic Research Unit Standardisation of Tree-ring data

[easyclimate-backend](https://github.com/shenyulu/easyclimate-backend): back end for the [Easy Climate](https://easyclimate.readthedocs.io/en/latest/overview.html) project for climate data analysis, by Yi Zhang 

[flash-drought](https://github.com/jb6465/flash-drought): code for [flash drought](https://www.drought.gov/what-is-drought/flash-drought) decomposition, by Jessica Bhardwaj and Mike Hobbins

[GARD](https://github.com/NCAR/GARD): Generalized Analog Regression Downscaling code, from NCAR

[Gridded Meteorological Ensemble Tool (GMET)](https://github.com/NCAR/GMET): software for created gridded meteorological datasets for precipitation and temperature, by Andy Newman. The current applications have been at a daily timestep, yielding daily total precipitation, mean temperature and temperature range.

[GVTD-X](https://github.com/tomonori-93/GVTD-X): implements numerical method to retrieve tangential and radial wind components in atmospheric vortices from single-Doppler radar observations, which is named from pronounciation of a abbreviation "GVTD-HeCs" (Generalized Velocity Track Display with the Helmholtz-decomposition-based Closure assumption). By Satoki Tsujino.

[gwgen_f90](https://github.com/ARVE-Research/gwgen_f90): globally applicable weather generator, associated with the paper [A globally calibrated scheme for generating daily meteorology from monthly statistics: Global-WGEN (GWGEN) v1.0](https://gmd.copernicus.org/articles/10/3771/2017/), by Philipp S. Sommer and Jed O. Kaplan, <i>Geoscientific Model Development</i> (2017)

[Hail Trajectory Clustering](https://github.com/adams-selin/trajectory_clustering): groups three-dimensional hail trajectories into similar clusters. Associated with paper Adams-Selin, R., 2023: A three-dimensional trajectory clustering technique. Monthly Weather Review


### Machine Learning for Weather and Climate

[SPEEDY-ML](https://github.com/Arcomano1234/SPEEDY-ML): combines the atmospheric general circulation model (AGCM) SPEEDY with a reservoir computing-based machine learning algorithm for weather prediction and climate simulations, by Troy Arcomano.

[tcane_fortran](https://github.com/eabarnes1010/tcane_fortran): evaluate pre-trained artificial neural networks to estimate consensus hurricane intensity and track errors, as well as the associated uncertainties of the network predictions. Associated paper: Barnes, Elizabeth A., Randal J. Barnes and Nicolas Gordillo, 2021: [Adding Uncertainty to Neural Network Regression Tasks in the Geosciences](https://arxiv.org/abs/2109.07250)

[TorchClim](https://github.com/dudek313/torchclim): framework that allows the introduction of ML/AI models that were trained using PyTorch into a climate model (aka GCM), by dudek313 and ktrapeznikov. It facilitates a fast turnover of the train-test-run workflow allowing for quick development of ML/AI-based parametrizations into parallel and distributed environments.


### Fire Danger and Climate Impacts

[firedanger](https://github.com/ARVE-Research/firedanger): convert monthly meteorology into daily estimates of weather and fire danger, by Leo Lai

[GemmesF90](https://github.com/timongo/GemmesF90): code corresponding to paper "Financial impacts of climate change mitigation policies and their macroeconomic implications: a stock-flow consistent approach." Climate Policy 20.2 (2020): 179-198, by timongo

[GEOCLIM-dynsoil-steady-state](https://github.com/piermafrost/GEOCLIM-dynsoil-steady-state): computes geographically-distributed chemical weathering rates (along with associated parameters) at steady-state, according to the given climatology (temperature and runoff) for several CO2 levels (2 at least), the topographic slope and the lithology fraction in each grid cell, by Nick Swanson-Hysell and Yuem Park

[Global ECMWF Fire Forecast (GEFF) model (geff)](https://github.com/ecmwf-projects/geff): calculates fire danger indices from atmospheric inputs. It implements the Fire Weather Index, the National Fire Danger Rating System and the McArthur ratings in one single infrastructure.


### Educational and Toy Models

[C_ClWxSim](https://github.com/RosesHaveThorns/C_ClWxSim): very simplistic weather and climate simulator for worldbuilding, from RosesHaveThorns

[gcm](https://github.com/pqnelson/gcm): Toy General Circulation Model in Literate Fortran, by pqnelson

[simple atmospheric models](https://github.com/mathewbarlow/simple-atmospheric-models): simple models of the atmosphere (and ocean), for classroom examples, by Mathew Barlow

[swirltran](https://github.com/pueo-labs/swirltran): fluid & weather simulator, geophysical data lab, and numerical benchmark in luminous OKLab CRT phosphor, by Nick Seal


### Ocean, Waves, and Storm Surge

[asgs](https://github.com/StormSurgeLive/asgs): the ADCIRC Surge Guidance System (ASGS), from 
StormSurgeLive, provides software infrastructure for automating ADCIRC for real time or operational deployments, as well as a variety of tools for pre- and post-processing ADCIRC data.

[Finite Element Sea Ice-Ocean Model (FESOM2)](https://github.com/FESOM/fesom2): Multi-resolution ocean general circulation model that solves the equations of motion describing the ocean and sea ice using finite-element and finite-volume methods on unstructured computational grids. The model is developed and supported by researchers at the Alfred Wegener Institute, Helmholtz Centre for Polar and Marine Research (AWI), in Bremerhaven, Germany.

[National Ocean Service Operational Forecast System from NCEP Central Operations (nosofs-NCO)](https://github.com/ioos/nosofs-NCO): copy from NOAA's PMB website. This repository contains updates needed to run using GCC/GFortran compilers.

[OGSTM](https://github.com/inogs/ogstm): offline transport reaction model used to solve temporal evolution of 3D Eulerian advection and diffusion processes, by Giorgio Bolzon and Paolo Lazzari. The tool is employed in the context of operational oceanography and to perform climate scenario simulations.

[WAve Model (WAM)](https://github.com/myWAveModel/WAM): spectral wave model, by r-hartmann et al. A related paper is [The WAM Model -- A Third Generation Ocean Wave Prediction Model](https://journals.ametsoc.org/view/journals/phoc/18/12/1520-0485_1988_018_1775_twmtgo_2_0_co_2.xml), <i>Journal of Physical Oceanography</i> (1988).
