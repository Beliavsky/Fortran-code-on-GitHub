## Statistics

* [General Statistics Libraries](#general-statistics-libraries) (16)
* [Regression and Variable Selection](#regression-and-variable-selection) (14)
* [Bayesian Inference and MCMC](#bayesian-inference-and-mcmc) (15)
* [Curve and Spline Fitting](#curve-and-spline-fitting) (9)
* [Probability Distributions](#probability-distributions) (5)
* [Multivariate Analysis, Clustering, and Mixture Models](#multivariate-analysis-clustering-and-mixture-models) (7)
* [Survival Analysis and Biostatistics](#survival-analysis-and-biostatistics) (5)
* [Robust and Nonparametric Methods](#robust-and-nonparametric-methods) (7)
* [Missing Data and Imputation](#missing-data-and-imputation) (3)
* [Geostatistics, Spatial Statistics, and Data Assimilation](#geostatistics-spatial-statistics-and-data-assimilation) (6)
* [Statistical Genetics](#statistical-genetics) (4)
* [Resampling and Error Analysis](#resampling-and-error-analysis) (2)
* [Other](#other) (6)

### General Statistics Libraries

[200+ R packages with Fortran code](https://github.com/cran?q=&type=&language=fortran&sort=): R is a free software environment for statistical computing and graphics

[amiller-statistics](https://github.com/Beliavsky/amiller-statistics): statistical routines by Alan Miller, packaged by Beliavsky. It includes updating weighted linear least squares, best-subset and sequential subset-selection helpers, grouped-binomial logistic regression, nonnegative least squares after an LSQ reduction, ridge/regularized regression, online mean and sum-of-squares update/downdate/replace, exponentially weighted mean and variance, median selection without a full sort, and a gamma shape maximum-likelihood helper.

[BMSL](https://github.com/benRenard/BMSL): mathematical and statistical libraries, geared toward environmental / hydrological applications, by Ben Renard. 

[CohensdpLibrary](https://github.com/dcousin3/CohensdpLibrary): R package with Fortran code to compute the Cohen d_p and its confidence intervals in any experimental design, by Denis Cousineau

[Elementary Data Analysis Toolkit (EDAT)](https://github.com/koseiohara/EDAT): functions for strings and to compute the correlation, covariance, variance, mean, sum (using accurate pairwise summation), subroutines for I/O, and a module of math constants from math.h, by Kosei Ohara

[em-fortranbox](https://github.com/elmarmertens/em-fortranbox): econometrics modules by Elmar Mertens

[FORtran library for Computational Environmental Systems (FORCES)](https://github.com/mhm-ufz/FORCES): codes for optimization, linear and nonparametric regression, random number generation, numerical integration, and other topics

[Fortran Statistics and Machine Learning Library (fsml)](https://github.com/sebastian-mutz/fsml): scientific toolkit consisting of common statistical and machine learning procedures, including basic statistics (e.g., mean, variance, correlation), common statistical tests (e.g., t-test, Kolmogorov-Smirnov), linear parametric methods and models (e.g., principal component analysis, discriminant analysis, Bayesian classifier), and non-linear statistical and machine learning procedures (e.g., k-means clustering), by Sebastian G. Mutz

[fortran-metrics](https://github.com/tkdhss111/fortran-metrics): simple forecasting metrics calculator (mean error, MAE, MAPE, RMSE) that auto skips N/A data and accepts both scalar or vector data, by Hisashi Takeda.

[fortran-variable-transformation](https://github.com/tkdhss111/fortran-variable-transformation): functions to perform the Yeo-Johnson and Box-Cox variable transformations, with Golden Section Search used for maximum likelihood estimation of the paramters, by Hisashi Takeda

[fstats](https://github.com/jchristopherson/fstats): modern statistical library containing routines for computing basic statistical properties, hypothesis testing, regression, special functions, and even experimental design, by Jason Christopherson

[HPCSeriesCore](https://github.com/hpcseries/HPCSeriesCore): CPU-optimized statistical computing library for massive datasets (10M+ records), by Samkelo Jiyane. Provides 2-100x speedup over NumPy/Pandas through SIMD vectorization (AVX2/AVX-512/NEON), OpenMP parallelization, and cache-optimized algorithms.

[M_datapac](https://github.com/urbanjost/M_datapac): NIST [DATAPAC](https://www.nist.gov/itl/sed/datapac) package modularized and made available as an fpm(1) package, by urbanjost, original code by James Filliben. There are routines for computing various probability functions.

[sampleSTAT](https://github.com/haniibrahim/sampleSTAT): command-line application to determine sampling distributions, by Hani Andreas Ibrahim. It goes a lot further than arithmetic mean and standard deviation.

[StatLib](https://github.com/jacobwilliams/StatLib): codes from the journal Applied Statistics, mostly in Fortran 77 or earlier standards. Alan Miller's translations of some of them to Fortran 90 are [here](https://jblevins.org/mirror/amiller/#apstat).

[statTools](https://github.com/AstroFloyd/statTools): command-line tools for simple statistics, by AstroFloyd


### Regression and Variable Selection

[amber](https://github.com/octoflar/amber): evaluate multivariate Bernstein polynomials for multivariate polynomial regression using de Casteljau's algorithm, by R. Quast

[Bunch-Gay-Welsch Statistical Estimation (BGW)](https://github.com/cran/bgw): R package with Fortran code that exploits the special structure of statistical estimation problems within a trust-region-based optimization approach to produce an estimation algorithm that is much more effective than the usual practice of using optimization methods and codes originally developed for general optimization. It implements a function that performs maximum likelihood estimation (MLE) for a user-provided model object that computes probabilities (a.k.a. probability densities).

[cdaSQR](https://github.com/KarimOualkacha/cdaSQR): generalized coordinate descent (GCD) algorithm for computing the solution path of the penalized quantile regression, by KarimOualkacha

[FAS](https://github.com/jstriaukas/FAS): R package with Fortran code implementing inference methods for high-dimensional inference on sparse regression coefficients. Associated preprint: [Tuning-free testing of factor regression against factor-augmented sparse alternatives](https://arxiv.org/abs/2307.13364) (2023), by Jad Beyhum and Jonas Striaukas. Also [bootml](https://github.com/jstriaukas/bootml) implements the tuning-free bootstrap for testing factor regression against factor-augmented sparse alternatives.

[Functional Single Index Model (FSIM)](https://github.com/sbaek306/FSIM): codes for simulations and real data analysis, which appears in the manuscript entitled, "Functional Single Index Model" by Jiang, F., Baek, S., Cao, J., and Ma, Y.

[gausscov](https://github.com/cran/gausscov): R package by Laurie Davies calling Fortran for the Gaussian covariate method for variable selection

[glmnet_matlab](https://github.com/lachioma/glmnet_matlab): code for generalized linear and similar models via penalized maximum likelihood with Matlab wrappers

[islasso](https://github.com/cran/islasso): R package with underlying Fortran code applying the induced smoothing (IS) idea to lasso regularization models to allow estimation and inference on the model coefficients (currently hypothesis testing only), by Gianluca Sottile. Linear, logistic, Poisson and gamma regressions with several link functions are implemented.

[leaps](https://github.com/cran/leaps): R package performing an exhaustive search for the best subsets of a given set of potential regressors, using a branch-and-bound algorithm, and also performing searches using a number of less time-consuming techniques. It is based on FORTRAN 77 code by Alan Miller which is
described in more detail in his book [Subset Selection in Regression](https://www.routledge.com/Subset-Selection-in-Regression/Miller/p/book/9780367396220). Miller's [site](https://jblevins.org/mirror/amiller/) has Fortran 90 code for subset selection.

[lib_statistics](https://github.com/sebastiandyrda/lib_statistics): code for logistic regression, by Alan Miller, packaged for FPM by Sebastian Dyrda

[Optimal Subset CArdinality Regression models (oscar)](https://github.com/Syksy/oscar): R package with underlying Fortran code by T. D. Laajala

[quantregpy](https://github.com/quantregpy/quantregpy): code for quantile regression by Roger Koenker with a Python interface. The R package is [here](https://github.com/cran/quantreg)

[Regression via Nonsmooth Optimization](https://github.com/SnTa2019/Regression-via-Nonsmooth-Optimization): optimization based regression algorithms introduced by Sona Taheri and co-authors

[SparseReg](https://github.com/Hua-Zhou/SparseReg): Matlab toolbox for sparse regression calling Fortran code, by Hua-Zhou Hua Zhou and Brian Gaines


### Bayesian Inference and MCMC

[Bayesian Correlation Testing (BCT)](https://github.com/jomulder/BCT): code associated with the paper [Bayes factor testing of equality and order constraints on measures of association in social research](https://www.tandfonline.com/doi/full/10.1080/02664763.2021.1992360), by Joris Mulder and John P. T. M. Gelissen, Journal of Applied Statistics (2023)

[Bayesian Inference for Factor Modeling (BayesFM)](https://github.com/cran/BayesFM): R package with a collection of procedures to perform Bayesian analysis on a variety of factor models, calling Fortran 2003 code, by Rémi Piatek. It includes random number generators for uniform and non-uniform distributions.

[Bayesian Modeling (BaM)](https://github.com/BaM-tools/BaM): framework aimed at estimating a model using a Bayesian approach and using it for prediction, with a particular focus on uncertainty quantification, by Ben Renard and Emeline Perret

[BFpack](https://github.com/jomulder/BFpack) R package with Fortran code for for flexible Bayes factor testing of hypotheses on key parameters in commonly used statistical models in applied research, by Joris Mulder.

[bsamGP](https://github.com/cran/bsamGP): R package with Fortran code for Bayesian Spectral Analysis Models using Gaussian Process Priors, by Seongil Jo et al.

[Chains for Optimization and Probabilistic Analysis (copa)](https://github.com/thomasbiekoetter/copa): lightweight and modular library for Markov Chain Monte Carlo (MCMC) sampling and probabilistic analysis, by Thomas Biekötter. It provides parallel and serial ensemble samplers with convenient tools for storing and analyzing Markov chains. copa implements a parallel ensemble MCMC sampler based on the Affine Invariant Ensemble Sampler algorithm introduced by [Goodman & Weare (2010)](https://msp.org/camcos/2010/5-1/camcos-v5-n1-p04-p.pdf) — Communications in Applied Mathematics and Computational Science, 5(1), 65–80. [pycopa](https://github.com/thomasbiekoetter/pycopa) is a Python wrapper.

[inference](https://github.com/tloredo/inference): Python modules for statistical inference, including the Parametric Inference Engine (PIE), with underlying Fortran code, by Tom Loredo

[MCMC f90 library](https://github.com/mjlaine/mcmcf90): do Markov chain Monte Carlo simulation from a posterior distribution of unknown model parameters defined by a likelihood function and prior, by mjlaine. Also [MOdel ESTimation (Modest)](https://github.com/mjlaine/modest), a program package for parameter estimation of mechanistic mathematical models as well as for experimental design.

[MultiNest](https://github.com/rjw57/MultiNest): Bayesian inference tool which calculates the evidence and explores the parameter space which may contain multiple posterior modes and pronounced (curving) degeneracies in moderately high dimensions, by Farhan Feroz and Mike Hobson 

[nested_fit](https://github.com/martinit18/nested_fit): analysis based on the Bayesian statistics for the computation of, for a given set of data and chosen model, the complete probability distribution for each parameter and the Bayesian evidence. It is written in Fortran with some Python complementary routines for visualizing the output results and for doing automatic analyses of series of data. Associated paper: M. Trassinelli, [The Nested_fit Data Analysis Program](https://www.mdpi.com/2504-3900/33/1/14), Proceedings 33, 14 (2019)

[ParaMonte](https://github.com/cdslaborg/paramonte): Plain Powerful Parallel Monte Carlo and MCMC Library for Python, MATLAB, Fortran, C++, C, from cdslaborg

[PolyChordLite](https://github.com/PolyChord/PolyChordLite): public version of PolyChord, next generation data technology which has the ability to more fully explore a complex, challenging data landscape

[pymc2](https://github.com/pymc-devs/pymc2): Python module with Fortran code that implements Bayesian statistical models and fitting algorithms, including Markov chain Monte Carlo, by Chris Fonnesbeck et al. Its flexibility and extensibility make it applicable to a large suite of problems. 

[SLICE](https://github.com/ericlindsey/slice): efficient N-Dimensional Monte Carlo inversion algorithm, by ericlindsey

[STooDs](https://github.com/STooDs-tools/STooDs): framework to build and estimate probabilistic models for data varying in space, time or other dimensions, by Ben Renard


### Curve and Spline Fitting

[curvefit](https://github.com/jchristopherson/curvefit): library for fitting functions to sets of data, by jchristopherson

[fastspline](https://github.com/jamesorr/fastspline): fast smoothing spline routine in Fortran 90 usable in Python, by James Orr. Associated paper: [A fast compact algorithm for cubic spline smoothing](https://www.sciencedirect.com/science/article/abs/pii/S0167947308005045), by Howard L. Weinert, Computational Statistics & Data Analysis (2009).

[ferre](https://github.com/callendeprieto/ferre): matches models to data, taking a set of observations and identifying the model parameters that best reproduce the data, in a chi-squared sense, by callendeprieto and holtzmanjon

[fitpack](https://github.com/perazz/fitpack): modern Fortran translation by Federico Perini of the [FITPACK](http://www.netlib.org/dierckx) package for curve and surface fitting by Paul Dierckx

[gcvspline](https://github.com/charlesll/gcvspline): Python wrapper by Charles Le Losq of Fortran code from the paper [A Fortran package for generalized, cross-validatory spline smoothing and differentiation](https://www.sciencedirect.com/science/article/abs/pii/0141119586900987), by Herman J. Woltring, Advances in Engineering Software (1986). There is also Alan Miller's update of the [TOMS 642 code](https://dl.acm.org/doi/abs/10.1145/6497.214322) of M. F. Hutchinson to fit a cubic spline to noisy data using generalized cross-validation.

[libdierckx](https://github.com/DaanVanVugt/libdierckx): collection of FORTRAN programs for curve and surface fitting with splines and tensor product splines. Features included are automatic knot selection, error smoothing and data reduction.

[odrpack95](https://github.com/HugoMVale/odrpack95): collection of subprograms modernized by HugoMVale for fitting a model to data with bound constraints on the model parameters, designed primarily for instances when the explanatory as well as the response variables have significant errors. An associated paper is [Algorithm 869: ODRPACK95: A weighted orthogonal distance regression code with bound constraints](https://dl.acm.org/doi/abs/10.1145/1268776.1268782), by Jason W. Zwolak et al., ACM Transactions on Mathematical Software (2007).

[polyfit](https://github.com/plopezrios/polyfit): toolbox for performing and manipulating polynomial fits to data with statistical uncertainties, by Pablo López Ríos. It uses Monte Carlo resampling to obtain uncertainties on quantities of interest, such as values and derivatives of the fit function, intersections between fits to different datasets, etc. 

[splpak](https://github.com/jacobwilliams/splpak): routines for fitting (least squares) a multidimensional cubic spline to arbitrarily located data. It also contains routines for evaluating this spline (or its partial derivatives) at any point. This is a modernization by Jacob Williams of the double precision SPLPAK files from NCL.


### Probability Distributions

[fortvine](https://github.com/Bluerrror/fortvine): vine copulas: 111 pair-copula families with exact parameter scores, vine selection, densities, Rosenblatt transforms and simulation, by Shahab Aldin Shojaeezadeh. There is a typed Fortran API (fortvine_api), a C ABI, and thin Python and R packages that call the same compiled Fortran library — every density, fit and simulation runs in Fortran whichever language is used.

[lib_probability_distributions](https://github.com/barisbarisgithub/lib_probability_distributions): high-performance, C-API compatible library for discrete and continuous probability distributions, by Barış Barış. Features overflow-safe logarithmic core computing and graceful runtime error handling.

[rpact.as251](https://github.com/rpact-com/rpact.as251): R package that integrates Charles Dunnett's AS 251 FORTRAN 77 algorithm from the paper [Multivariate Normal Probability Integrals with Product Correlation Structure](https://academic.oup.com/jrsssc/article/38/3/564/6985491), <i>Journal of the Royal Statistical Society Series C: Applied Statistics</i> (1989) 

[statislib](https://github.com/Jim-215-Fisher/statislib): library for statistical distributions, by Jim-215-Fisher. The library includes various distributions' random number generators, probability density function or probability mass function, and cumulative distribution function.

[tweedie](https://github.com/PeterKDunn/tweedie): R code for Tweedie density calculations, including Fortran 77, by Peter K. Dunn


### Multivariate Analysis, Clustering, and Mixture Models

[Adaptive Mixture ICA (AMICA) with shared components](https://github.com/japalmer29/amica): code associated with [paper](https://sccn.ucsd.edu/~jason/amica_a.pdf) "AMICA: An Adaptive Mixture of Independent Component Analyzers with Shared Components" Jason A. Palmer, Ken Kreutz-Delgado, and Scott Makeig

[ecgmm_fortran](https://github.com/minzastro/ecgmm_fortran): Error-Corrected Gaussian Mixture Model algorithm, by Alexey Mints. Based on the paper Hao, J., Koester, B. P., Mckay, T. a., Rykoff, E. S., Rozo, E., Evrard, A., Annis, J., et al. (2009). [Precision Measurements of the Cluster Red Sequence Using an Error-Corrected Gaussian Mixture Model](https://iopscience.iop.org/article/10.1088/0004-637X/702/1/745). The Astrophysical Journal, 702(1), 745–758.

[fortran-gmm-EM](https://github.com/Jonas-Finkler/fortran-gmm-EM): extremely efficient implementation of the expectation maximization (EM) algorithm for Gaussian mixtures in Fortran, by Jonas-Finkler

[mclust](https://github.com/cran/mclust): R package with Fortran code -- Gaussian finite mixture models fitted via EM algorithm for model-based clustering, classification, and density estimation, including Bayesian regularization, dimension reduction for visualization, and resampling-based inference, by Chris Fraley et al.

[Multivariate Data Analysis Software in Fortran (and C)](https://mda-sw.github.io/) by Fionn Murtagh 

[non-neg_matrix_factorization](https://github.com/PetchMa/non-neg_matrix_factorization): Non-Negative Matrix Factorization Algorithm used for kmeans-clustering algorithm as a means of dimensionality reduction, by Peter Ma

[pod_using_fortran](https://github.com/miu-meson/pod_using_fortran): extracts Proper Orthogonal Decomposition (POD) modes, by Andrés Castillo-Castellanos, based on a code [Empirical Orthogonal Function (EOF) software/Principal Component Analysis (PCA) software](https://cirrus.ucsd.edu/~pierce/eof/eofs.html) by David W. Pierce


### Survival Analysis and Biostatistics

[asurv](https://github.com/rsnemmen/asurv): suite of statistical methods for the analysis of censored data; i.e. data which are known to lie above or below some limit, by rsnemmen

[frailtypack](https://github.com/cran/frailtypack): R package with Fortran code for shared, joint (generalized) frailty models and for surrogate endpoints, by Virginie Rondeau et al.

[Multi-Reader Multi-Case Analysis of Variance: MRMCaov](https://github.com/brian-j-smith/MRMCaov):  R package with underlying Fortran code for statistical comparison of diagnostic tests - such as those based on medical imaging - for which ratings have been obtained from multiple readers and on multiple cases, by Brian J. Smith

[RegressionPooledDilution](https://github.com/mswarasi/RegressionPooledDilution): R and FORTRAN programs associated with the article, “Group testing regression models with dilution submodels”, by mswarasi

[SmoothHazard](https://github.com/tagteam/SmoothHazard): R package with Fortran code for smooth hazard models for interval-censored data with applications to survival and illness-death models, by Thomas Alexander Gerds et al.


### Robust and Nonparametric Methods

[acepack](https://github.com/vubiostat/acepack): R package with Fortran code modified by Thomas Lumley and Shawn Garbett for two nonparametric methods for multiple regression transform selection -- Alternative Conditional Expectations (ACE), from the paper [Estimating Optimal Transformations for Multiple Regression and Correlation](https://www.tandfonline.com/doi/abs/10.1080/01621459.1985.10478157), by Leo Breiman & Jerome H. Friedman, and Additivity Variance Stabilization (AVAS), from the paper [Estimating Transformations for Regression via Additivity and Variance Stabilization](https://www.jstor.org/stable/2288855), by Robert Tibshirani

[Grid Projected Kernel Density Estimation (gpkde)](https://github.com/upc-ghs/gpkde): performs Grid Projected Kernel Density Estimation (GPKDE) of a discrete dataset in one, two or three dimensional domains and is parallelized with the OpenMP library, from upc-ghs. It works as a standalone program by reading an input simulation file, which configures the loading of a source file with data points and additional parameters for defining the reconstruction grid and the optimization for bandwidth selection.

[npregfast](https://github.com/sestelo/npregfast): R package with Fortran code for obtaining nonparametric estimates of regression models with or without factor-by-curve interactions using local polynomial kernel smoothers or splines, by Marta Sestelo

[robust](https://github.com/valentint/robust): R package with Fortran code for robust covariance estimation (scatter and location), linear regression, generalized linear models, and Gamma, Weibull, and lognormal parameter estimation, by Jeff Wang et al.

[rrcov](https://github.com/valentint/rrcov): R package with Fortran and C code providing scalable robust estimators with high breakdown point and covering a large number of robustified multivariate analysis methods, starting with robust estimators for the multivariate location and covariance matrix (MCD, MVE, S, MM, SD), the deterministic versions of MCD, S and MM estimates and regularized versions (MRCD) for high dimensions, by Valentin Todorov 

[Spatial Locally Weighted Regression](https://github.com/XiaosuTong/Spaloess): enhancements to the loess implementation that comes with base R, by XiaosuTong. Most of computation in FORTRAN are kept as same in loess function except the distance calculation.

[treat](https://github.com/plopezrios/treat): tail-regression estimator analysis toolbox to analyze samples distributed according to heavy-tailed distributions of known tail indices, by plopezrios


### Missing Data and Imputation

[Missing Value Imputation](https://github.com/SnTa2019/Missing-Value-Imputation): code for [Imputation via Clusterwise Linear Regression](http://napsu.karmitsa.fi/iviaclr/) by Napsu Karmitsa

[mix](https://github.com/cran/mix): R package with Fortran code for estimation/multiple imputation for mixed categorical and continuous data, by Joseph L. Schafer and Brian Ripley

[RefbasedMI](https://github.com/UCL/RefbasedMI): R package with Fortran code for Reference-based multiple imputation for sensitivity analysis of longitudinal trials with protocol deviation, by KMcgrathUCL et al.


### Geostatistics, Spatial Statistics, and Data Assimilation

[Ensemble Data Assimilation Modules (EnsDAM)](https://github.com/brankart/ensdam): modules that can be useful to ensemble data assimilation systems, by Jean-Michel Brankart. Includes code to compute and update statisics, locate and interpolate points, and sample from uniform and nonuniform distirubtions.

[gslib2.0: Geostatistical Software Library](https://github.com/exepulveda/gslib2.0): aims to create a modern version of the original GSLIB source code, by exepulveda

[KronLinInv](https://github.com/inverseproblem/KronLinInv): Kronecker-product-based linear inversion of geophysical (or other kinds of) data under Gaussian and separability assumptions. The code computes the posterior mean model and the posterior covariance matrix (or subsets of it) in an efficient manner (parallel algorithm) taking into account 3-D correlations both in the model parameters and in the observed data.

[NScluster](https://github.com/cran/NScluster): R package with Fortran code for simulation and estimation of the Neyman-Scott type spatial cluster models. An associated paper is [Parameter Estimation and Model Selection for Neyman-Scott Point Processes](https://onlinelibrary.wiley.com/doi/10.1002/bimj.200610339), by Ushio Tanaka et al., <i>Biometrical Journal</i> (2008).

[pygslib](https://github.com/opengeostat/pygslib): GSLIB (Geostatistical Software LIBrary) Fortran code wrapped into python

[System of Sequential Assimilation Modules (sesam)](https://github.com/brankart/sesam): perform the various basic operations that are required in sequential data assimilation systems. These operations include square root or ensemble observational updates (with global or local parameterization of the forecast error statistics), adaptive statistical parameterizations, anamorphosis transformations, or the computation of truncated Gaussian estimators.


### Statistical Genetics

[bayesR](https://github.com/syntheke/bayesR): Bayesian hierarchical model for complex trait analysis, associated with [paper](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1004969) "Simultaneous Discovery, Estimation and Prediction Analysis of Complex Traits Using a Bayesian Mixture Model", by Gerhard Moser et al.

[BayesRCO](https://github.com/fmollandin/BayesRCO): complex trait prediction with Bayesian hierarchical models using genome-wide genetic variation grouped into potentially overlapping annotation categories based on prior biological information (e.g., functional annotations, candidate gene lists, known causal variants), by Fanny Mollandin and Andrea Rau.

[Fortran](https://github.com/nevillejackson/Fortran): programs and subroutine libraries useful in statistical analysis and quantitative genetics. Some are by Neville Jackson and others are collected from the public domain.

[XA_GRM](https://github.com/mommy003/XA_GRM): estimates the genomic relationship matrix (GRM) in combined population using ancestry-specific allele frequency and ancestry-specific genetic architecture. Associated paper: Momin, M. M., Shin, J., Lee, S., Truong, B., Benyamin, B., & Lee, S. H. (2021). [A novel method for an unbiased estimate of cross-ancestry genetic correlation using individual-level data](https://www.nature.com/articles/s41467-023-36281-x). Nature communications, 2023. 14(722).


### Resampling and Error Analysis

[Fitter_MC](https://github.com/ndd21/Fitter_MC): general-purpose bootstrap Monte Carlo utility for fitting a model to a set of (x,y,err_y) data and obtaining both fitted parameter values with error bars and properties expressed in terms of those parameters with error bars, by Neil Drummond

[FJsample](https://github.com/RJaBi/FJsample): jackknife resampling, with Python bindings, by Ryan Bignell


### Other

[fsklearn](https://github.com/zhoutengye/fsklearn): simple module for machine learning in Fortran using scikit-learn, by Zhouteng Ye. The module can be used to do training and prediction in Fortran, the training part uses scikit-learn library by calling Python from Fortran, and the prediction part, as it may be called frequently by a Fortran code, is written in Fortran 2003.

[get_moments](https://github.com/danieljprice/get_moments): maximum entropy based reconstruction of a function from its moments, by Daniel Price

[Monitor](https://github.com/Hirlam/Monitor): the verification package in HARMONIE is designed to be a self-contained stand alone package dealing with pre-extracted model and observational data. The package calculates several standard verification scores.

[peaks](https://github.com/jchristopherson/peaks): peak detection library meant to locate peaks and valleys in a signal, by Jason Christopherson. This library works on both smooth data and on noisy data where other routines, especially those that rely upon derivatives, have difficulties.

[Skyborn](https://github.com/QianyeSu/Skyborn): ultra-fast spatial trend calculation and climate index regression analysis for atmospheric data, by Qianye Su

[wvdecomp](https://github.com/avikhlinin/wvdecomp): wavelet decomposition algorithm, by Alexey Vikhlinin. A write-up describes its use to restore images with Gaussian or Poisson noise.
