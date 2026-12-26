## Parallel Programming

* [MPI](#mpi) (15)
* [Coarray Fortran](#coarray-fortran) (11)
* [GPU Programming: CUDA, OpenACC, OpenCL, OpenMP Offload](#gpu-programming-cuda-openacc-opencl-openmp-offload) (27)
* [OpenMP and Shared-Memory Threads](#openmp-and-shared-memory-threads) (8)
* [Tasking and Asynchronous Execution](#tasking-and-asynchronous-execution) (2)
* [HPC Courses and Multi-Model Examples](#hpc-courses-and-multi-model-examples) (10)
* [Parallel Applications, Mini-Apps, and Tensor Libraries](#parallel-applications-mini-apps-and-tensor-libraries) (6)
* [Parallel I/O, Timing, and Environment Utilities](#parallel-io-timing-and-environment-utilities) (5)
* [Other](#other) (4)

### MPI

[Advanced MPI and parallel I/O](https://github.com/csc-training/advanced-mpi): Exercise material and model answers for the CSC course [Advanced MPI and parallel I/O](https://events.prace-ri.eu/event/1224/), by Jussi Enkovaara and Cristian-Vasile Achim

[Custom MPI Wrapper (c_mpi)](https://github.com/gxyd/c_mpi): implementation of MPI wrappers that bind directly to native MPI library routines using ISO_C_BINDING, by Gaurav Dhingra and Aditya Trivedi. The goal is to eliminate intermediate C wrappers and call MPI functions directly from Fortran.

[EZMPI](https://github.com/lguez/EZMPI): interface to the MPI library, at a higher level than the official interface, by Lionel Guez

[Fortran MPI exploration](https://github.com/MatthAlex/mpi-project-exploration): explores a simple MPI cartesian grid with halo region updates, mpi_f08, havaita, some clever encapsulation, and general project structure and architecture, by MatthAlex

[fortran_mpi](https://github.com/lfortran/fortran_mpi): MPI wrappers that bind directly to native MPI library routines using ISO_C_BINDING, by Gaurav Dhingra and Aditya Trivedi. The goal is to eliminate intermediate C wrappers and call MPI functions directly from Fortran.

[havaita](https://github.com/jeffhammond/havaita): MPI Fortran type inference -- shows how to write a modern Fortran interface to MPI which infers arguments that are already contained in the Fortran type itself, such as element type and count, and renders optional arguments when context is sufficient, by Jeff Hammond

[Index Map](https://github.com/nncarlson/index-map): index_map_type Fortran module, by Neil Carlson, provides core capabilities that support use of distributed arrays in MPI-based SPMD programs through the index_map derived type that describes the mapping of an array's index set to processes. The mapping allows for overlap between processes, and provides collective array gather procedures and scatter reduction procedures associated with that overlap.

[IntroMPI](https://github.com/WarwickRSE/IntroMPI): codes from the [Introduction to MPI](https://warwick.ac.uk/research/rtp/sc/rse/training/intrompi/) course, by Heather Ratcliffe and Chris Brady. A follow-up is [IntermediateMPI-new](https://github.com/WarwickRSE/IntermediateMPI-new), which has the C and Fortran codes discussed in the talks, suggestions for exploring MPI types and Domain Decomposition problems, and scripts for using MPI on cluster systems.

[MPI-course](https://github.com/SNIC-MPI-course/MPI-course): material for the course [An introduction to parallel programming using Message Passing with MPI](https://www.pdc.kth.se/about/events/training/an-introduction-to-parallel-programming-using-message-passing-with-mpi-1.1103658)

[mpi_examples](https://github.com/maruthinh/mpi_examples): MPI examples: Bcast, Point-to-point communication, Scattering and Gathering 2D and 3D arrays with variable chunk sizes, and MPI Derived data types: MPI_Type_contiguous, MPI_Type_create_subarray, MPI_Type_resized, by maruthinh

[mpif](https://github.com/eschnett/mpif): provides Fortran bindings for MPI, given any C implementation of MPI, by Erik Schnetter

[mpifx](https://github.com/dftbplus/mpifx): provides modern Fortran (Fortran 2003) wrappers around routines of the MPI library to make their use as simple as possible, from dftbplus. Currently several data distribution routines are covered.

[rpncomm](https://github.com/mfvalin/rpncomm): MPI-based communication routines for models, by mfvalin

[SLB4MPI](https://github.com/foxtran/SLB4MPI): OpenMP-like simple load balancers for MPI in C++ and Fortran, by Igor S. Gerasimov and foxtran

[standalone_mpi_f08_module](https://github.com/jeffhammond/standalone_mpi_f08_module): attempt to implement MPI Fortran 2018 support, by Jeff Hammond


### Coarray Fortran

[Atomic_Subroutines--How_the_Parallel_Codes_may_look_like--Part_1](https://github.com/MichaelSiehl/Atomic_Subroutines--How_the_Parallel_Codes_may_look_like--Part_1): Fortran 2008 coarray programming with unordered execution segments (user-defined ordering). First in a series of articles by MichaelSiehl

[cafut](https://github.com/renatomatz/cafut): provides a simple, object-oriented unit testing framework meant for applications using Coarray Fortran, by Renato Zimmermann

[Coarray Collectives](https://github.com/nncarlson/coarray-collectives): module aims to provide various collective parallel procedures for Fortran coarray programs, by Neil Carlson. These are in addition to the several intrinsic collectives introduced in Fortran 2018. Currently the module provides a single procedure, co_sum_scan which computes a prefix sum across all images, similar to MPI_Scan.

[CoArray Fortran Framework of Efficient Interfaces to Network Environments (Caffeine)](https://github.com/berkeleylab/caffeine): parallel runtime library that aims to support Fortran compilers with a programming-model-agnostic application binary interface (ABI) to various communication libraries, by Damian Rouson et al. Current work is on supporting the ABI with the GASNet-EX or with POSIX processes.

[Coarray Fortran Intel Tutorial](https://github.com/Beliavsky/coarray_fortran_intel_tutorial): examples from Intel Fortran coarray [tutorial](https://software.intel.com/content/www/us/en/develop/documentation/fortran-compiler-coarray-tutorial/top.html)

[coarray-examples](https://github.com/ljdursi/coarray-examples): simple coarray examples for teaching, by ljdursi

[cuf23-tutorial](https://github.com/rouson/cuf23-tutorial): coarray Fortran tutorial with three standalone parallel programs: an unsteady 2D heat equation solver, a simple "Hello, world!" program, and an asynchronous "Hello, world!" program, by Damian Rouson

[Emulators](https://github.com/sourceryinstitute/emulators): emulated collectives collection: collective subroutines and other procedures designed to emulate or extend standard language features, by Damian Rouson. Emulated features include the Fortran 2008 intrinsic function findloc and the Fortran 2018 collective subroutines co_sum and co_broadcast.

[Fortran Coarray and MPI Examples](https://github.com/scivision/fortran-coarray-mpi-examples) from scivision

[OpenCoarrays](https://github.com/sourceryinstitute/OpenCoarrays): parallel application binary interface for Fortran 2018 compilers, from sourceryinstitute

[Parallel Halo Exchange Using Fortran Coarrays](https://github.com/nncarlson/coarray-halo-exchange): code and test cases for investigating Fortran coarray implementations of a parallel halo exchange operation associated with domain decomposition methods for PDE, by Neil Carlson


### GPU Programming: CUDA, OpenACC, OpenCL, OpenMP Offload

[clfortran](https://github.com/cass-support/clfortran): Fortran interface to Khronos OpenCL API, from cass-support

[code_examples](https://github.com/MeteoSwiss-APN/code_examples): collection of examples showing peculiarities when working with Fortran, OpenACC, PGI, or any other software extensively used at MeteoSwiss

[CUDA Fortran: Fortran programming on GPU](https://github.com/Koushikphy/Intro-to-CUDA-Fortran): a complete introduction for beginners by Koushik Naskar

[CUDA-Fortran-2ed](https://github.com/NVIDIA/CUDA-Fortran-2ed): code from the book [CUDA Fortran for Scientists and Engineers, Best Practices for Efficient CUDA Fortran Programming, Second Edition](https://shop.elsevier.com/books/cuda-fortran-for-scientists-and-engineers/ruetsch/978-0-443-21977-1) (2024), by Gregory Ruetsch and Massimiliano Fatica, arranged by chapter

[CUDA-Fortran-Book](https://github.com/bakmano737/CUDA-Fortran-Book): example codes included in this directory are a portion of the code samples
from the companion website to the book [CUDA Fortran for Scientists and Engineers](http://store.elsevier.com/product.jsp?isbn=9780124169708)

[dmr](https://github.com/giacrossi/dmr):  Fortran 2008 library for mimicking OpenMP device memory routines in Fortran, by Giacomo Rossi

[FGPU](https://github.com/LLNL/FGPU): code examples focusing on porting FORTRAN codes to run DOE heterogenous architecture CPU+GPU machines, from LLNL. The purpose of these is to provide both learning aids for developers and OpenMP and CUDA code examples for testing vendor compilers capabilities.

[focal](https://github.com/LKedward/focal): modern Fortran abstraction layer for OpenCL, by Laurence Kedward

[fomp](https://github.com/floresab/fomp): Introduction to OMP target offload in Fortran, by Abraham R. Flores. 

[Fortran UNified Device Acceleration Library (FUNDAL)](https://github.com/szaghi/FUNDAL): seamlessly unifies OpenACC and OpenMP runtime routines calling in order to minimize end-user's effort in developing device-offloaded applications, by Francesco Salvadore et al.

[fortran-cuda-interfaces](https://github.com/SourceryTools/fortran-cuda-interfaces): interfaces to CUDA libraries for GCC/OpenACC, from Mentor/Siemens. Modules include cublas, cublas_v2, cublasxt, openacc_cublas, cufft.

[FortranOpenACC](https://github.com/Niceno/FortranOpenACC): combine Fortran with [OpenACC](https://www.openacc.org/), by Bojan Niceno, implementing a sparse-matrix vector product, vector-vector dot product, and diagonally preconditioned conjugate gradient

[GPU programming with OpenMP offloading](https://github.com/csc-training/openmp-offload): exercises and other material for [course](https://events.prace-ri.eu/event/1273/), by Jussi Enkovaara et al.

[gpu-programming](https://github.com/ENCCS/gpu-programming): meta-GPU lesson covering general aspects of GPU programming as well as specific frameworks, from ENCCS. Some languages used are Fortran, C++, C, Python, and Julia. Also [OpenMP for GPU offloading](https://github.com/ENCCS/openmp-gpu), materials for a [workshop](https://enccs.github.io/openmp-gpu/).

[gpu-tips](https://github.com/dappelha/gpu-tips): Fortran examples of CUDA and directives tips and tricks for IBM Power + Nvidia Systems, by dappelha

[lecture_fortran2gpu](https://github.com/kazuya-yamazaki/lecture_fortran2gpu): codes from a seminar "Migrating Fortran Programs Parallelized with MPI+OpenMP to GPUs" in Japanese, by Kazuya Yamazaki

[matmul_fortran_tensor_core](https://github.com/samhatfield/matmul_fortran_tensor_core): Example code for calling Tensor Core GEMM from Fortran, by Sam Hatfield

[nbody-ifx-do-concurrent](https://github.com/sarojadhikari/nbody-ifx-do-concurrent): N-body Fortran code port to test ifx (Intel Fortran) GPU offload of `do concurrent`, by Saroj Adhikari

[NVIDIA OpenACC Course Sources and Labs](https://github.com/NVIDIA-OpenACC-Course/nvidia-openacc-course-sources): contains sources related to the lectures and labs for the [NVIDIA OpenACC course](https://developer.nvidia.com/openacc-courses).

[OpenACC Fortran Memory Library (OAFML)](https://github.com/szaghi/OAFML): eases handling OpenACC memory offloading on devices (GPU), in Fortran 2003+ with OpenACC directives standard compliant, by Francesco Salvadore et al. 

[OpenACC Official Training Materials](https://github.com/OpenACC/openacc-training-materials): training materials by Jeff Larkin et al., covering profiling, OpenACC directives, GPU programming, data management, and loop optimizations, with code examples in Fortran, C, and C++. The [OpenACC Porting and Portability Guide](https://github.com/OpenACC/openacc-best-practices-guide) contains a proposed workflow when refactoring an existing application to use OpenACC, with examples provided in C, C++ and Fortran.

[OpenACC Validation and Verification (OpenACCV-V)](https://github.com/OpenACCUserGroup/OpenACCV-V): OpenACC test codes validating and verifying implementations of features and its conformance to the OpenACC specification, from the OpenACC User Group

[OpenACC_Training](https://github.com/C2SM-RCM/OpenACC_Training): slides and code examples for OpenACC training, by Xavier Lapillonne et al. The codes were adapted from the book [Parallel Programming With OpenACC](https://shop.elsevier.com/books/parallel-programming-with-openacc/farber/978-0-12-410397-9) by Rob Farber, with code [here](https://github.com/rmfarber/ParallelProgrammingWithOpenACC).

[ParallelProgrammingWithOpenACC](https://github.com/rmfarber/ParallelProgrammingWithOpenACC): example codes in C, C++, and Fortran from the book [Parallel Programming With OpenACC](https://shop.elsevier.com/books/parallel-programming-with-openacc/farber/978-0-12-410397-9) (2016), by Rob Farber

[Simple OpenACC Fortran Examples](https://github.com/jeng1220/openacc_fortran_examples): hosts fundamental, but useful examples, by jeng1220. Each example is just a few dozen lines of code.

[simple_gpu](https://github.com/scemama/simple_gpu): easy-to-use library for GPU computing in Fortran, providing transparent access to GPU acceleration through a clean interface, by Anthony Scemama

[SPEL_OpenACC](https://github.com/peterdschwartz/SPEL_OpenACC): code associated with the paper [SPEL: Software tool for Porting E3SM Land Model with OpenACC in a Function Unit Test Framework](https://ieeexplore.ieee.org/document/10029551), by Peter Schwartz et al., 2022 Workshop on Accelerator Programming Using Directives (WACCPD). It provides a robust method to port the [E3SM Land Model (ELM)](https://e3sm.org/model/e3sm-model-description/v1-description/v1-land/) onto GPUs.


### OpenMP and Shared-Memory Threads

[Examples from OpenMP Application Programming Interface](https://github.com/OpenMP/Examples/tree/v5.0.1): examples from [OpenMP Application Programming Interface](https://www.openmp.org/wp-content/uploads/openmp-examples-5-0-1.pdf) in Fortran, C, and C++

[forthread](https://github.com/jordan4ibanez/forthread): threading library with a simple binding to POSIX pthread, by jordan4ibanez. It comes with a thread pool/dispatcher, a concurrent FILO linked queue, and a concurrent FILO array queue.

[INshm](https://github.com/nompelis/INshm): library for accessing chunks of shared memory across process running on a Unix host in Fortran, by Ioannis Nompelis

[OpenMP for Computational Scientists](https://github.com/UoB-HPC/openmp-for-cs): 6-part course introducing the OpenMP programming model to Fortran programmers, with example codes and slides, by Tom Deakin et al.

[openmp-series-2024](https://github.com/NERSC/openmp-series-2024): slides and assignment for an [OpenMP training series at NERSC](https://www.nersc.gov/users/training/events/2024/openmp-training-series-may-oct-2024/)

[OpenMP_fortran_codes](https://github.com/kuldeep-tolia/OpenMP_fortran_codes): basic OpenMP codes written in Fortran, by Kuldeep Tolia

[OpenMPExamples](https://github.com/WarwickRSE/OpenMPExamples): list of programming assignments from a course [Parallelism with Open MP](https://warwick.ac.uk/research/rtp/sc/rse/training/openmp) and their solutions in C and Fortran, by Heather Ratcliffe and Chris Brady

[rwlock](https://github.com/kc9jud/rwlock): simple readers-writer lock in Fortran using OpenMP atomic constructs, by kc9jud. This can be used to protect a memory location which may be read by many threads simultaneously, but only modified by a single thread.


### Tasking and Asynchronous Execution

[Framework for Extensible Asynchronous Task Scheduling (FEATS)](https://github.com/sourceryinstitute/FEATS): project to develop a parallel Fortran 2018 asynchronous, task-scheduling framework for use in a range of applications, from sourceryinstitute

[ftask](https://github.com/jacobwilliams/ftask): library for running tasks asynchronously, by Jacob Williams. Tasks and the dependencies between them form a directed acyclic graph (DAG), and with OpenMP, a task starts as soon as all of its dependencies have finished and a thread is free, so independent branches of the graph run in parallel.


### HPC Courses and Multi-Model Examples

[ACM40640-PH504](https://github.com/ICHEC-learn/ACM40640-PH504): Introduction to HPC and Parallel Programming Module, by Buket Benek Gursoy et al.

[Advanced Parallel Programming](https://github.com/csc-training/advanced-parallel-prog): exercise material and model answers for a CSC course. Other CSC courses are [Elements of high-performance computing](https://github.com/csc-training/elements-of-hpc) and [Parallel Programming with MPI](https://github.com/csc-training/mpi-introduction) and [CSC Summer School in High-Performance Computing 2022](https://github.com/csc-training/summerschool).

[cfdparschool](https://github.com/aroccon/cfdparschool): codes for the School on Computational Fluid Dynamics & SuperComputing, covering OpenACC, OpenMP, Coarrays & CUDA Fortran, by A. Roccon and G. Soligo. Also [cuExamples](https://github.com/aroccon/cuExamples), snippets of code that use CUDA Libraries in Fortran using openACC, with a 3D FFT of an 3D array in one shot, using cuSolverDN to solve a dense linear system, and use of cuSolverSP to solve a sparse linear system.

[Elements of high-performance computing](https://github.com/csc-training/elements-of-hpc): general level introduction to high-performance computing, from csc-training

[examples](https://github.com/timkphd/examples): High Performance Computing examples in Fortran, C, Python, and R, by timkphd

[FUN_parallel_examples](https://github.com/BerkeleyLab/FUN_parallel_examples): examples of parallel programming using coarrays, `do concurrent`, MPI, and OpenMP, by Brad Richardson

[HPCLessons](https://github.com/gamati01/HPCLessons): notes and simple programs from a course "HPC lessons for PhD students", by Giorgio Amati and Alessandro Ceci

[Hybrid CPU programming with OpenMP and MPI](https://github.com/csc-training/hybrid-openmp-mpi): exercise material and model answers for the [CSC course](https://events.prace-ri.eu/event/1225/), by Jussi Enkovaara and Martti Louhivuori

[RookieHPC](https://github.com/rookiehpc/rookiehpc.github.io): web site covers major technologies in High-Performance Computing (HPC), such as OpenMP and MPI, providing documentation along with examples, as well as exercises and sometimes tools

[ur-parallel-programming](https://github.com/sueskind/ur-parallel-programming): notes and cheatsheets on the course Parallel Programming in Fortran at the University of Regensburg, covering Fortran in general, MPI, and OpenMP, by Jonas Süskind


### Parallel Applications, Mini-Apps, and Tensor Libraries

[ExaTENSOR](https://github.com/ORNL-QCI/ExaTENSOR): basic numerical tensor algebra library for distributed HPC systems equipped with multicore CPU and NVIDIA (or AMD) GPU, by Dmitry I. Lyakh. The hierarchical task-based parallel runtime of ExaTENSOR is based on the virtual tensor algebra processor architecture, i.e. a software processor specialized to numerical tensor algebra workloads on heterogeneous HPC systems (multicore/KNL, NVIDIA or AMD GPU).

[Laplace2D](https://github.com/dswesty/Laplace2D): parallel, 2D Laplace equation solver using MPI message passing, by F. D. Swesty

[miniWeather](https://github.com/mrnorman/miniWeather): mini app simulating weather-like flows for training in parallelizing accelerated HPC architectures, by mrnorman. Currently includes MPI (C, Fortran, and C++), OpenACC Offload (C and Fortran), OpenMP Threading (C and Fortran), OpenMP Offload (C and Fortran), and C++ Portability.

[PararealF90](https://github.com/Parallel-in-Time/PararealF90): implementation of [Parareal](https://en.wikipedia.org/wiki/Parareal) by Daniel Ruprecht solving 3D Burger's equation using a forward Euler and a RK3SSP method as coarse and fine integrators. It contains three different implementations of Parareal, one based on MPI, one using OpenMP without pipelining and one using OpenMP with pipelining. All three versions compute the same result, the purpose of the code is to compare different implement strategies with respect to speedup, memory footprint and energy consumption.

[Particle-In-Cell Scalable Application Resource (PICSAR)](https://github.com/ECP-WarpX/picsar): high performance repository intended to help scientists porting their Particle-In-Cell (PIC) codes to the next generation of exascale computers. PICSAR exploits the three levels of parallelism that will be required to achieve good performances on future architectures: distributed memory parallelization (internode), shared memory parallelization (intranode) and vectorization.

[Tensor Algebra Library Routines for Shared Memory Systems: Nodes equipped with multicore CPU, NVIDIA GPU, AMD GPU, and Intel Xeon Phi (TAL_SH)](https://github.com/DmitryLyakh/TAL_SH): implements basic tensor algebra operations with interfaces to C, C++11, and Fortran 90+, by Dmitry I. Lyakh


### Parallel I/O, Timing, and Environment Utilities

[concatenate_netcdf](https://github.com/weather4evr/concatenate_netcdf): concatenate netcdf files from multiple processors into one file with MPI Fortran, by Craig Schwartz

[first-timer](https://github.com/p-costa/first-timer): simple timing routines to be used in codes which use MPI and possibly CUDA/OpenACC using NVTX markers, by Pedro Costa

[HPC Environment, Ranks, Accounting, Logging, Devices (HERALD)](https://github.com/szaghi/HERALD): ranks and node topology, named timers reduced over the ranks, the memory budget of a rank, messages with the rank prefix, a fatal path that stops every rank, and the binding of ranks to devices, by Stefano Zaghi

[INHDF5](https://github.com/nompelis/INHDF5): various utilities for using the parallel HDF5 library with MPI and Fortran, by Ioannis Nompelis

[mpifort-io-example](https://github.com/dliptai/mpifort-io-example): example of how to parallel read/write 3D arrays (plus a header) with MPI-IO, by David Liptai


### Other

[f2dace-artifact](https://github.com/spcl/f2dace-artifact): data, visualization plots, and reproduction scripts for the paper "DaFy: Data-Centric Fortran Portability", which presents a workflow that translates Fortran applications into a data-centric representation called SDFG, applies data-flow optimizations in [DaCe](https://spcl.inf.ethz.ch/Research/DAPP/), and compiles the applications to CPU and GPU, by Marcin Copik and alexnick83

[f77_zmq](https://github.com/zeromq/f77_zmq): Fortran 77 binding library for ZeroMQ, an open-source universal messaging library, by Anthony Scemama et al.

[PM-Programming-Language](https://github.com/TimBellerby/PM-Programming-Language): The PM Programming Language, implemented in Fortran 95 by Tim Bellerby, is designed to facilitate the creation of numerical models on parallel systems. It combines concepts of parallelisation and vectorisation into a unified model.

[sporkle](https://github.com/LynnColeArt/sporkle): orchestration layer intended to execute through Kronos for production compute workloads, by Lynn Cole. AMD/NVIDIA runtime behavior is the target production path.
