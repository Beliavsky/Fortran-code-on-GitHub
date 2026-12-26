## Time Series

* [ARIMA, GARCH, and Econometric Models](#arima-garch-and-econometric-models) (11)
* [State Space Models, Kalman Filters, and Data Assimilation](#state-space-models-kalman-filters-and-data-assimilation) (6)
* [Spectral Analysis, Filtering, and Wavelets](#spectral-analysis-filtering-and-wavelets) (14)
* [Nonlinear Dynamics, Markov Chains, and Causality](#nonlinear-dynamics-markov-chains-and-causality) (5)
* [System Identification and Model Fitting](#system-identification-and-model-fitting) (3)
* [Other](#other) (1)

### ARIMA, GARCH, and Econometric Models

[BVARmml](https://github.com/dingshutong/BVARmml): variable selection in Bayesian VAR models via marginalization of marginal likelihood, by dingshutong

[Fortran90-Gaussian-Mixture-ARMA-GARCH](https://github.com/saveriocolla90/Fortran90-Gaussian-Mixture-ARMA-GARCH): implements a Gaussian Mixture ARMA-GARCH model to fit a generic time series with zero mean and gaussian distributed standard deviations, by saveriocolla90

[fortress](https://github.com/eph/fortress): tools for Bayesian estimation of time series models, by eph

[fortsa](https://github.com/zoziha/fortsa): univariate time series analysis and ARIMA modeling package, by zoziha

[GARCH](https://github.com/Beliavsky/GARCH): simulation and estimation of ARCH and GARCH processes, used to model the time-varying standard deviation (volatility) of asset returns, with conditional distributions such as the normal, Laplace, and Student t, by Beliavsky

[midasmlpy](https://github.com/jstriaukas/midasmlpy): Python package with Fortran code implementing estimation and prediction methods for high-dimensional mixed-frequency (MIDAS) time-series and panel data in regression models. An associated paper is [Machine learning time series regressions with an application to nowcasting](https://www.tandfonline.com/doi/full/10.1080/07350015.2021.1899933), by Babii, A., Ghysels, E., & Striaukas, J., Journal of Business & Economic Statistics (2022). There are also [R](https://github.com/jstriaukas/midasml) and [Matlab](https://github.com/jstriaukas/midasml_mat) versions.

[setpar](https://github.com/wan9c9/setpar): code by wan9c9 related to the paper "Self-excited Threshold Poisson Autoregression Model"

[time-series](https://github.com/Beliavsky/time-series): time series analysis algorithms translated from R packages, covering both univariate and multivariate models, linear and nonlinear models, and models of both the conditional mean and conditional variance (GARCH), by Beliavsky

[Timeslab](https://github.com/Beliavsky/Timeslab): Fortran 77 time series package by H. Joseph Newton to accompany his book "Timeslab: A Time Series Analysis Laboratory" (1988)

[urca](https://github.com/cran/urca): R package with Fortran subroutines to estimate critical values and P values for unit root and cointegration tests, by James G. MacKinnon

[x13binary](https://github.com/x13org/x13binary): R package with Fortran code for the X-13ARIMA-SEATS Seasonal Adjustment Program of the U.S. Census Bureau. Fits models in which the mean function of the time
series (or its logs) is described by a linear combination of regressors, and the covariance structure of the series is that of an ARIMA process, with built-in regressors for directly estimating various flow and stock trading day effects and holiday effects.


### State Space Models, Kalman Filters, and Data Assimilation

[EnKF_analysis](https://github.com/geirev/EnKF_analysis): EnKF (Ensemble Kalman Filter) analysis routines in Fortran 90, by Geir Evensen. Stochastic and SQRT formulations with subspace inversion. There is a related [book](https://enkf.nersc.no/).

[KFAS: R Package for Exponential Family State Space Models](https://github.com/helske/KFAS): provides tools for modelling exponential family state space models such as structural time series, ARIMA models, generalized linear models and generalized linear mixed models, by Jouni Helske et al., with underlying Fortran 95 code

[Parallel Data Assimilation Framework (PDAF)](https://github.com/PDAF/PDAF): unified framework for data assimilation with the aim to reduce development effort for data assimilation while providing high computational efficiency, by Lars Nerger et al.

[system_dynamics](https://github.com/quimbp/system_dynamics): code for simulation of dynamical systems and data assimilation, by Joaquim Ballabrera

[Time Series Analysis with State Space Model (TSSS)](https://github.com/cran/TSSS): R package with underlying Fortran code, used in the book [Introduction to Time Series Modeling with Applications in R, 2nd ed.](https://www.routledge.com/Introduction-to-Time-Series-Modeling-with-Applications-in-R/Kitagawa/p/book/9780367187330), by Genshiro Kitagawa

[TOMS Algorithm 675](https://github.com/ivan-pi/TOMS-Algorithm-675): subroutines for computing the square root covariance filter and square root information filter in dense or Hessenberg forms, by ivan-pi


### Spectral Analysis, Filtering, and Wavelets

[ACFbyFFT](https://github.com/lingtikong/ACFbyFFT): evaluates the auto(cross)-correlation of data in one or more columns of a file, by using the fftw 3.1.2 libraries, by lingtikong

[burg_method_fortran](https://github.com/vzbrodov/burg_method_fortran): library for Burg autoregressive modelling and Maximum Entropy Method (MEM) spectral estimation of complex-valued time series, by vzbrodov

[Butterworth-Filter](https://github.com/YoushanLiu/Butterworth-Filter): arbitrary-order Butterworth IIR Filter Zero-phase forward and reverse digital IIR filtering, by Youshan Liu

[CWT](https://github.com/khaors/CWT): calculates the Continuous Wavelet Transform of a signal using the Morlet and Mexican Hat mother wavelets, by Oscar Garcia-Cabrejo

[FortranCWT](https://github.com/WangYun1995/FortranCWT): fast implementation of the Continuous Wavelet Transform of the 1D signals, by WangYun1995

[python-bls](https://github.com/dfm/python-bls): Python bindings for the original Fortran implementation of the Box Least Squares (BLS) algorithm from the paper [A box-fitting algorithm in the search for periodic transits](https://www.aanda.org/articles/aa/full/2002/31/aa2422/aa2422.right.html), by G. Kovacs et al., Astronomy & Astrophysics (2002)

[REDFIT-X](https://github.com/kristinbjorg/REDFIT-X-Cross-spectral-analysis-of-unevenly-spaced-paleoclimate-time-series): cross-spectral analysis of unevenly spaced paleoclimate time series, by kristinbjorg et al.

[sacbook](https://github.com/ghfbsd/sacbook): online analysis methods provided in [The Seismic Analysis Code: A Primer and User's Guide](https://www.cambridge.org/us/academic/subjects/earth-and-environmental-science/solid-earth-geophysics/seismic-analysis-code-primer-and-users-guide?format=HB&isbn=9781107045453) by George Helffrich, James Wookey, and Ian Bastow

[SIGNAL](https://github.com/i-a-morozov/SIGNAL): frequency estimation, quasiperiodic decomposition and chaos indicators, by i-a-morozov

[signal_subspace](https://github.com/scivision/signal_subspace): 1-D and ensemble signal subspace analysis with methods such as Esprit and RootMusic in Fortran, C, and Python, from scivision, based in part upon the [Spectral Analysis Lib public domain code](https://github.com/vincentchoqueuse/spectral_analysis_project). The core subspace code is written in Fortran 2008 and is called from other languages (Python, C).

[spectrum](https://github.com/jchristopherson/spectrum): library containing signal analysis routines with a focus towards spectral routines, by Jason Christopherson

[timeseries](https://github.com/rhandberg/timeseries): fast, optimized tools for working with times series data, using OpenMP for parallelisation, by Rasmus Handberg. Calculates weighted frequency power spectra of un-evenly sampled data, filter and extracts frequencies.

[wavelets](https://github.com/chris-torrence/wavelets): Torrence & Compo Wavelet Analysis Software

[wavepack](https://github.com/zoziha/wavepack): computes the wavelet transform of a time series, and significance levels, by zoziha


### Nonlinear Dynamics, Markov Chains, and Causality

[Exponentes-de-Lyapunov](https://github.com/Cygnus000/Exponentes-de-Lyapunov): code by Cygnus000 for the algorithm of the paper [Lyapunov Characteristic Exponents for smooth dynamical systems and for hamiltonian systems; a method for computing all of them.](https://link.springer.com/article/10.1007/BF02128236), by Giancarlo Benettin et al., Meccanica (1980)

[markov_fortran-](https://github.com/barisbarisgithub/markov_fortran-): modern, functional-first, higher-order (N-th degree) Markov Chain library with native ISO_C_BINDING support, by Barış Barış. Designed for high performance and seamless integration with Python, C++, and Rust.

[nsmarkov-fortran](https://github.com/gfell/nsmarkov-fortran): subroutines to construct Markov chain approximations of (non-stationary) AR(1) processes as described in the paper [Markov-Chain Approximations for Life-Cycle Models"](https://www.sciencedirect.com/science/article/abs/pii/S1094202519301565) by Giulio Fella, Giovanni Gallipoli and Jutong Pan, <i>Review of Economic Dynamics</i> (2019)

[tidybench](https://github.com/sweichwald/tidybench): TIme series DiscoverY has four algorithms for causal structure learning for time series: SLARAC (Subsampled Linear Auto-Regression Absolute Coefficients), QRBS (Quantiles of Ridge regressed Bootstrap Samples), LASAR (LASso Auto-Regression), and SELVAR (Selective auto-regressive model), by sweichwald

[Tisean](https://github.com/gazeek/Tisean): analysis of time series with methods based on the theory of nonlinear deterministic dynamical systems, or chaos theory, by Rainer Hegger et al.


### System Identification and Model Fitting

[dynamics](https://github.com/jchristopherson/dynamics): library of routines for the analysis of dynamic systems, by Jason Christopherson. It can compute linear frequency response functions for LTI systems, perform modal analysis of an LTI system, compute the frequency response of nonlinear systems in such a manner as to expose nonlinear behaviors such as jump phenomenon, and fit transfer functions to experimental data.

[SLICOT System Identification Toolbox](https://github.com/SLICOT/SLICOT-SystemIdentification): includes SLICOT-based MATLAB and Fortran tools for linear and Wiener-type, time-invariant discrete-time multivariable systems. Subspace-based approaches MOESP - Multivariable Output-Error state SPace identification, N4SID - Numerical algorithms for Subspace State Space System IDentification, and their combination, are used to identify linear systems, and to initialize the parameters of the linear part of a Wiener system. See also [SLICOT Basic Systems and Control Toolbox](https://github.com/SLICOT/SLICOT-BasicControl) and [SLICOT Library](https://github.com/SLICOT/SLICOT-Reference).

[vector_fit](https://github.com/chrissmartt/vector_fit): code by Chris Smartt for the [vector fitting](https://www.sintef.no/projectweb/vectorfitting/) algorithm of the paper [Rational approximation of frequency domain responses by vector fitting](https://ieeexplore.ieee.org/document/772353), by  B. Gustavsen and A. Semlyen, IEEE Trans. Power Delivery, vol. 14, no. 3, pp. 1052-1061, (1999) 


### Other

[Time-Weighted Dynamic Time Warping (twdtw)](https://github.com/vwmaus/twdtw): R package with Fortran code for quantifying time series similarity, applicable to multi-dimensional time series of various resolutions. Associated paper: Maus, V., Camara, G., Appel, M., & Pebesma, E. (2019). [dtwSat: Time-Weighted Dynamic Time Warping for Satellite Image Time Series Analysis in R](https://www.jstatsoft.org/article/view/v088i05). Journal of Statistical Software, 88(5), 1-31.
