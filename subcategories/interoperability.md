## Interoperability

* [C and C++](#c-and-c) (14)
* [Python](#python) (14)
* [Other Languages and Environments](#other-languages-and-environments) (17)
* [Bindings to C Libraries and System Calls](#bindings-to-c-libraries-and-system-calls) (15)
* [Data Exchange and Array Formats](#data-exchange-and-array-formats) (6)
* [Numeric Types: Unsigned and Low Precision](#numeric-types-unsigned-and-low-precision) (3)
* [Other](#other) (1)

### C and C++

[cuda_demo](https://github.com/Panadestein/cuda_demo): minimal working example (MWE) demonstrating how to use CUDA with Fortran using the ISO_C_BINDING module, using gfortran and g++, by Ramón L. Panadés-Barrueta 

[dopey](https://github.com/lanl/dopey): library for passing Fortran dope vectors to C++, from Los Alamos National Laboratory

[examples](https://github.com/PatNichols/examples): examples of Fortran and C++ interaction, by Pat Nichols

[FarrayInterop](https://github.com/AshLink95/FarrayInterop): header-only library that allows the use of Fortran arrays in C++, by AshLink

[fckit](https://github.com/ecmwf/fckit): Fortran toolkit for interoperating Fortran with C/C++, from ecmwf

[Fcpp](https://github.com/ivan-pi/Fcpp): seamless interoperability between C++ containers and Fortran arrays, by Ivan Pribec. Two classes are provided, cdesc and cdesc_ptr, that act as adaptors between C++ and Fortran, helping to re-establish type and attribute safety when moving between languages.

[fcppstring](https://github.com/willdickson/fcppstring): Fortran wrapper for C++ strings, by Will Dickson

[flibcpp](https://github.com/swig-fortran/flibcpp): uses SWIG-Fortran to expose useful functionality from the C++ standard library to Fortran 2003 application developers. It generates self-contained Fortran modules with native proxy classes and functions which wrap the C++ standard library.

[flibhpc](https://github.com/swig-fortran/flibhpc): uses SWIG-Fortran to generate Fortran-2003 wrappers to common high performance computing (HPC) libraries. It can be used as a support library for other libraries that want to generate MPI-friendly Fortran wrappers to their code, or used by application developers who want to adapt Fortran CUDA/OpenACC code to their C++ kernels.

[Fortran Language Compatibility Layer (FLCL)](https://github.com/kokkos/kokkos-fortran-interop): API for Fortran to C and C to Fortran multi-dimensional array interoperability, part of the Kokkos C++ Performance Portability Programming EcoSystem

[fortran-c-cpp-interface](https://github.com/scivision/fortran-c-cpp-interface): interoperability examples between C, C++ and Fortran, from scivision. Uses the standard C binding to define variable and bind functions/subroutines.

[Fortran-C-interoperability](https://github.com/HugoMVale/Fortran-C-interoperability): examples of Fortran interoperation with C, by HugoMVale

[ISO_Fortran_binding_m](https://github.com/BerkeleyLab/ISO_Fortran_binding_m): provides an interface to the ISO_Fortran_binding.h C header file defined in the Fortran standard, including kind parameters, C-interoperable derived types, wrappers for standard functions, and utility functions, by Damian Rouson and Katherine Rasmussen

[Linking-f90-C-C-and-CUDA](https://github.com/CarvFS/Linking-f90-C-C-and-CUDA): Initial steps for calling C, C++ and CUDA from Fortran using the iso_c_binding, by Felipe_SC


### Python

[api_wrapper.c](https://github.com/ricardojacomini/api_wrapper.c): shows how to use a Fortran client with a C wrapper to interact with the Python Flask API, by Ricardo S. Jacomini

[call_py_fort](https://github.com/nbren12/call_py_fort): call Python from Fortran, by Noah D. Brenowitz. Operates by pushing Fortran arrays into a global python dictionary, calling Python functions with this dictionary as input, and then reading NumPy arrays from this dictionary back into Fortran.

[Cython_ISO_Fortran_binding](https://github.com/sakamoti/Cython_ISO_Fortran_binding): code for using ISO_Fortran_binding.h from Cython, by Yuichiro Sakamoto. By using ISO_Fortran_binding.pxd, it is possible to call Fortran from Cython in the same way as one calls Fortran from C.

[F2Py Sockets](https://github.com/b-fg/f2py-sockets): example of how to use sockets to transfer data from Fortran to Python and viceversa, by Bernat Font

[f2py-with-derived-types](https://github.com/Nicholaswogan/f2py-with-derived-types): demonstrates how to use f2py with Fortran derived types with type-bound procedures, by Nick Wogan

[farray](https://github.com/ivan-pi/farray): experimental Python array class implemented on top of Fortran arrays, by Ivan Pribec. The goal is to cover a decent subset of the [Python array API standard](https://data-apis.org/array-api/latest/index.html).

[forpy](https://github.com/ylikx/forpy): use Python in Fortran and vice versa

[fortran-cython-examples](https://github.com/Nicholaswogan/fortran-cython-examples): examples for how to wrap Fortran with Cython, by Nick Wogan

[fortran-in-python](https://github.com/HugoMVale/fortran-in-python): examples of how to build and call Fortran modules in Python using ctypes and f2py, by HugoMVale

[fpydemo](https://github.com/banskt/fpydemo): demonstration of packaging a command line tool written in Python and Fortran, by Saikat Banerjee. The minimum working example has native Fortran codes compile to a shared library with F2PY, Lapack routines, and uses mpi4py for MPI parallelization.

[interfacing_fortran_from_python](https://github.com/ofmla/interfacing_fortran_from_python): training course -- interfacing Fortran and Python: using cffi, ctypes and Cython, by Oscar Mojica. It focuses on the explicit C interface route, that is, coding explicit C interface in Fortran and calling that with Python libraries.

[python-fortran](https://github.com/pnavaro/python-fortran): Python-Fortran bindings examples, by Pierre Navaro

[python_from_fortran](https://github.com/halungge/python_from_fortran): examples of calling Python from Fortran using CFFI or [Forpy](https://github.com/ylikx/forpy), by halungge

[PythonFortran](https://github.com/tkotani/PythonFortran): simple example for Python calling Fortran codes in MPI, by Takao Kotani. The main program, which calls Fortran subroutines, is in Python invoking MPI by [mpi4py](https://mpi4py.readthedocs.io/en/stable/).


### Other Languages and Environments

[Advanced Options and Tables in Universal Scripting (AOTUS)](https://github.com/haraldkl/aotus): wrapper around the C-API of the Lua scripting language, allowing a convenient usage of Lua scripts as configuration files in Fortran applications.

[call-rust-from-fortran](https://github.com/LucaCiucci/call-rust-from-fortran): shows how to call Rust from Fortran, by Luca Ciucci

[dynload-julia](https://github.com/yundantianchang/dynload-julia): dynamically load Julia from Fortran, by brocolis

[excelapack](https://github.com/tkdhss111/excelapack): program that retrieves values ​​entered into an Excel spreadsheet using VBA, executes a program written in BLAS or LAPACK, and reflects the results of that execution in an Excel spreadsheet, by Hisashi Takeda

[fortran-in-go](https://github.com/ryanrocket/fortran-in-go): shows how to compile Fortran code into a shared object with relative memory positioning (-fPIC) and allow Go to dynamically link it at compilation time, by Ryan Wans

[Fortran-Lua-hook library (flook)](https://github.com/ElectronicStructureLibrary/flook): allows abstraction of input files to be pure Lua files to enable configuration of internal variables through an embedded Lua interpreter. Any valid Lua script can be executed from within any fortran application at points where the application creates Lua channels. Its main usage is the ability to change run-time variables at run-time in order to optimize, or even change, the execution path of the parent program.

[fortran-lua54](https://github.com/interkosmos/fortran-lua54): Fortran 2008 interface bindings to Lua 5.4, from interkosmos. There is also [fortran-lua53](https://github.com/interkosmos/fortran-lua53).

[Fortran-RInside](https://github.com/ivan-pi/Fortran-RInside): demonstration of Fortran interface to Rinside, for calling R from Fortran, by ivan-pi

[fortran-tcl86](https://github.com/interkosmos/fortran-tcl86): ISO_C_BINDING interface library for interoperability with Tcl/Tk 8.6, by interkosmos, allowing the user to embed Tcl into Fortran, create Tcl extensions in Fortran (with Tcl Stubs), access (a subset of) the Tcl/Tk C API from Fortran, use Tcl as an evaluatable configuration file format, and add graphical user interfaces to Fortran programs.

[Fortran_Julia_HPC](https://github.com/mbzadegan/Fortran_Julia_HPC): demo of high performance computing by linking Fortran and Julia with multithreading, by Mohamad Badiezadegan

[FortranDriver](https://github.com/ja72/FortranDriver): skeleton code for calling a Fortran DLL compiled with ifx from a C# driver program, by John Alexiou. There are procedures for linear algebra, random number generation, spline interpolation, and quaternions.

[FortranInterop](https://github.com/Vereyon/FortranInterop): documentation and example code on how to make Fortran interoperate with the .NET framework, covering callbacks, strings and mixed mode assemblies, by Christ Akkermans, with links to three blog posts.

[java-f90-jni-dll](https://github.com/johnvanderton/java-f90-jni-dll): demonstrates calling a Fortran dynamic link library (DLL) from Java bean by using JNI/JNA, by John Van Derton

[MatlabAPI](https://github.com/robince/MatlabAPI): Fortran 95 Matlab API

[MatlabFortran](https://github.com/aledinola/MatlabFortran): easily export data from Matlab to Fortran and back, by Alessandro Di Nola

[node-fortran](https://github.com/IonicaBizau/node-fortran): bridge allowing Fortran code to be run from Node.js, by Ionică Bizău. Also [node.fortran](https://github.com/IonicaBizau/node.fortran) to execute Node.js in Fortran programs.

[pkgfortran](https://github.com/albertopessia/pkgfortran): minimal R package for using Modern Fortran code in the backend, by Alberto Pessia


### Bindings to C Libraries and System Calls

[arrayfire-fortran](https://github.com/arrayfire/arrayfire-fortran): Fortran wrapper for ArrayFire, a general purpose GPU library.

[FortCL](https://github.com/stfc/FortCL): Fortran wrapper library providing OpenCL functionality, from stfc

[fortran-curl](https://github.com/interkosmos/fortran-curl): collection of ISO C binding interfaces to libcurl for Fortran 2008, by interkosmos. Compilation has been tested with GNU Fortran 10 and cURL 7.74.0.

[fortran-modbus](https://github.com/interkosmos/fortran-modbus): interface bindings to [libmodbus](https://libmodbus.org/), for Modbus RTU/TCP access, by interkosmos

[fortran-unix](https://github.com/interkosmos/fortran-unix): Fortran 2008 ISO C binding interfaces to selected POSIX and SysV types, functions, and routines on 64-bit Unix-like operating systems, by interkosmos

[fortran-xmpp](https://github.com/interkosmos/fortran-xmpp): interface bindings to the [XMPP](https://xmpp.org/about/technology-overview/) (Extensible Messaging and Presence Protocol) client library [libstrophe](http://strophe.im/libstrophe/), by interkosmos.

[fsys](https://github.com/yymmt742/fsys): wrapper module for system control, with procedures `isatty`, `sleep`, and `winsize`, by yymmt742

[hwinfo-fortran](https://github.com/ShinobuAmasaki/hwinfo-fortran): provides access to hardware information using OS APIs for Unix-like operating systems, by Shinobu Amasaki

[M_process](https://github.com/urbanjost/M_process): read and write lines to or from a process from Fortran via a C wrapper, by urbanjost

[M_system](https://github.com/urbanjost/M_system): module that allows Fortran to call commonly available C routines that perform basic system operations like creating and deleting files and directories, changing and querying file permits, getting basic ID and process information, ... and other POSIX system requests, by urbanjost

[pmem_fortran_interface](https://github.com/adrianjhpc/pmem_fortran_interface): interface by Adrian Jackson to the [libpmem](https://github.com/pmem/pmdk) library from the PMDK set of libraries. The aim is to allow persistent memory to be programmed directly from Fortran, rather than requiring every Fortran code developer to create their own interface or C/C++ code to exploit this functionality.

[popen-fortran](https://github.com/jacobwilliams/popen-fortran): module for popen() by Jacob Williams, which executes a command specified by a string argument, creates a pipe between the calling program and the executed command, and returns a pointer to a stream that can be used to either read from or write to the pipe.

[rclf](https://github.com/AChompSitsIn/rclf): minimal binding for ROS2 that enables Fortran programs to participate in ROS2 communication networks, by Noah Potischman. The Robot Operating System (ROS) is a meta operating system for robots.

[sockets-in-Fortran](https://github.com/ph-preux/sockets-in-Fortran): demonstration of a Fortran code communicating through a socket with a a C code that acts as a client in a socket based server/client communication, by Philippe Preux

[tcp-client-server](https://github.com/modern-fortran/tcp-client-server): minimal TCP client and server in Fortran, used to teach interoperability with C. Companion code for Chapter 11 of [Modern Fortran: Building Efficient Parallel Applications](https://www.manning.com/books/modern-fortran), by Milan Curcic.


### Data Exchange and Array Formats

[arrow-fortran](https://github.com/ludnic/arrow-fortran): automatic bindings by Ludovico Nicotina and Vincent Magnin to the C API for the arrow project. [Arrow](https://arrow.apache.org/) is a language-independent columnar memory format for flat and hierarchical data, organized for efficient analytic operations on modern hardware like CPUs and GPUs. 

[Frumpy](https://github.com/LynnColeArt/Frumpy): Fortran 2018 NumPy-compatible array engine, by Lynn Cole. It aims to provide a NumPy-shaped foundation for native Fortran array programming: an ndarray substrate with familiar semantics, explicit memory behavior, and understandable source code.

[gld-arrow-fortran](https://github.com/leo-gan/gld-arrow-fortran): Fortran numeric arrays over the Arrow C Data Interface, by Leonid Ganeline. The library fills and reads ArrowSchema and ArrowArray for contiguous little-endian numeric buffers. It does not link libarrow, and it does not read or write Arrow IPC files or streams.

[NPY for Fortran](https://github.com/MRedies/NPY-for-Fortran): allows saving numerical Fortran arrays in Numpy's .npy or .npz format, by MRedies

[statamod](https://github.com/ajshephard/statamod): provides read/write access for Stata datasets from within Fortran, by Andrew Shephard

[tagarray](https://github.com/Open-Quantum-Platform/tagarray): small, dependency-light container by Cheol Ho Choi that holds named, typed, multi-dimensional arrays and lets every language bind to the same bytes — no copies, no serialization on the hot path


### Numeric Types: Unsigned and Low Precision

[Fortran Unsigned Wrapper (funsignedwrapper)](https://github.com/johandweber/funsignedwrapper): module with functions for accessing unsigned variables in standard Fortran 2008, by Johann Andreas Weber

[Low Precision Fortran (LPF)](https://github.com/mpimd-csc/low_precision_fortran): implements fp16 and bfloat16 on top of an int16 datatype, such that they become interoperable between C and Fortran via a reinterpretation of the pointers, by Martin Köhler. It uses Fortran 2008 features to provide an easy to use interface on the Fortran side.

[uint-fortran](https://github.com/ShinobuAmasaki/uint-fortran): unsigned integer, 16 or 32 bit, that is interoperable with C, by Shinobu Amasaki


### Other

[sysexits-f18](https://github.com/kevinmatthes/sysexits-f18): Fortran 2018 version of the [sysexits.h](https://man.freebsd.org/cgi/man.cgi?query=sysexits&manpath=FreeBSD+4.3-RELEASE) codes, by Kevin Matthes
