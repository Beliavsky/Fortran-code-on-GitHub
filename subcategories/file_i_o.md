## File I/O

* [NetCDF](#netcdf) (23)
* [HDF5](#hdf5) (12)
* [JSON](#json) (6)
* [YAML, TOML, INI, Namelists, and Input Files](#yaml-toml-ini-namelists-and-input-files) (12)
* [CSV, Delimited Text, and Tables](#csv-delimited-text-and-tables) (4)
* [Binary Files and Serialization](#binary-files-and-serialization) (12)
* [Compression and Archives](#compression-and-archives) (7)
* [Domain-Specific File Formats](#domain-specific-file-formats) (10)
* [General I/O Utilities](#general-io-utilities) (6)
* [Other](#other) (1)

### NetCDF

[cprnc](https://github.com/ESMCI/cprnc): tool for analyzing a netCDF file or comparing two netCDF files, from Earth System Model Computational Infrastructure

[dataset1d](https://github.com/perrette/dataset1d): in-memory netCDF Dataset for fortran, for 1-D arrays only (so making it more similar to a pandas DataFrame), by perrette

[easy-netcdf](https://github.com/onepieceze/easy-netcdf): OOP Interface to the [netcdf Fortran library](https://github.com/Unidata/netcdf-fortran), by onepieceze

[EasyNC](https://github.com/Roadelse/EasyNC): encapsulation for Fortran netcdf I/O with different data type, dimension, struct data, etc., by Roadelse

[flexout](https://github.com/BoldingBruggeman/flexout): Fortran-based flexible output manager with support for NetCDF and text formats, by Jorn Bruggeman et al.

[fortio](https://github.com/lazy-fortran/fortio): library for a defined subset of NetCDF and HDF5, by Christopher Albert. It reads and writes these formats without linking NetCDF, HDF5, zlib, or another compression library.

[Fortran 90 General I/O Interface (F90GIO)](https://github.com/cd10kfsu/F90GIO): provides I/O interface for NetCDF, HDF4, HDF5 reading and writing, by Cheng Da

[Fortran IO Netcdf Assembly (FIONA)](https://github.com/dongli/fiona): encapsulates netCDF library for easy use, by Li Dong et al.

[FortranProcessingLibrary](https://github.com/pimentafm/FortranProcessingLibrary): library designed to facilitate the reading, writing and processing of data in the netCDF format, by Fernando Martins Pimenta. It reads and writes data up to 4 dimensions in a very simpler way using dynamic data structures and dynamic modules.

[fortxarray](https://github.com/egiovan/fortxarray): lightweight, modern, object-oriented wrapper for NetCDF designed for seamless interoperability with Python's Xarray, by Edmondo Giovannozzi (ENEA). It abstracts NetCDF's complex C-style API into a simple, crash-safe Fortran type.

[Max_diff_nc](https://github.com/lguez/Max_diff_nc): compares two NetCDF files, by Lionel Guez. Only NetCDF variables with type NC_FLOAT or NC_DOUBLE are compared. 

[mkcdf](https://github.com/HiroyukiTomita/mkcdf): makes netCDF file from fortran binary file, by Hiroyuki Tomita

[mo_netcdf](https://github.com/schaefed/mo_netcdf): object-oriented wrapper around the NetCDF Fortran 90 interface, by David Schaefer et al.

[nc4f.pack](https://github.com/han190/nc4f.pack): interface to the NetCDF C library, by Han Tang. It provides a small in-memory model for NetCDF dimensions, attributes, variables, and groups.

[nc4fortran](https://github.com/geospace-code/nc4fortran): object-oriented Fortran NetCDF4 interface, by geospace-code

[ncdf](https://github.com/zerothi/ncdf): library to ease the creation of NetCDF files using a standard interface without the need to keep track of file, variable and attribute ID's, by Nick Papior

[ncdfutil](https://github.com/geoschem/ncdfutil): routines for netCDF I/O, by Bob Yantosca and Melissa Sulprizio

[neasy-f](https://github.com/PlasmaFAIR/neasy-f): simple wrapper for netCDF-Fortran, from PlasmaFAIR. Rather than attempting to be a feature-complete replacement, neasy-f wraps some common functions together and is opinionated about usage.

[NetCDF Input-Output (NCIO)](https://github.com/alex-robinson/ncio): simple Fortran interface to NetCDF reading and writing, by alex-robinson

[NetCDF95](https://github.com/lguez/NetCDF95): interface to the NetCDF library, by Lionel Guez. Compared to the Fortran 90 NetCDF interface, the NetCDF95 interface is meant to be friendlier and more secure, for example freeing the user from the cumbersome task of handling the error status.

[parallelIO](https://github.com/larsbuntemeyer/parallelIO): environment to write NetCDF files in parallel and serial mode using NetCDF4 and MPI, by Lars Buntemeyer. The code is used testing different MPI strategies and parallel IP for the regional climate model [REMO](https://www.remo-rcm.de/).

[Self-Baked-Fortran-NetCDF-Library](https://github.com/han190/Self-Baked-Fortran-NetCDF-Library): light-weight NetCDF C Library wrapper and an intermediate interface, by Han Tang. The major difference between this library and most of the other implementations (for example nc4fortran) is that this library is built on top of NetCDF C library directly.

[Unidata NetCDF Fortran Library](https://github.com/Unidata/netcdf-fortran): The Unidata network Common Data Form (netCDF) is an interface for scientific data access and a set of freely-distributed software libraries that provide an implementation of the interface. The netCDF library also defines a machine-independent format for representing scientific data.


### HDF5

[H5_Assist](https://github.com/EcohydrologyTeam/H5_Assist): HDF5 interface libraries for Fortran, Java, and C#, by EcohydrologyTeam

[h5fortran](https://github.com/geospace-code/h5fortran): Simple, robust, thin HDF5 polymorphic Fortran read/write interface, by geospace-code

[h5fortran-mpi](https://github.com/scivision/h5fortran-mpi): HDF5-MPI parallel Fortran object-oriented interface, from scivision

[HDF5 Fortran Wrapper](https://github.com/richardfoltyn/hdf5-fortran-wrapper): small wrapper implementing a simple interface to store and load high-dimensional arrays in Fortran, by Richard Foltyn. It is easier to use than the low-level API provided by the official HDF5 library.

[HDF5 wrapper](https://github.com/mpickem/hdf5_wrapper): minimalistic hdf5 wrapper for Fortran90/95, by Matthias Pickem

[hdf5-benchmark](https://github.com/scivision/hdf5-benchmark): benchmarking speed of HDF5 writes from MPI parallel workers, by scivision

[HDF5_utils](https://github.com/jterwin/HDF5_utils): high level interface to HDF5, by Justin Erwin. The library aims to abstract most of the HDF5 types, read/write datasets of multiple types and ranks, read/write full assumed-shape arrays, remove the need to pass dimensions, read/write attributes to file/group/datasets, provide the ability to create groups, access datasets by either absolute or relative path, check if a dataset/object exists, and get rank and size of a dataset, either to check dimensions or to allocate array before reading.

[hdf5_wrapper](https://github.com/cbusta/hdf5_wrapper): Fortran wrapper for HDF5 (.h5 files), by Christian Bustamente. It provides a simpler interface that allows easy writing and reading of h5 files for double precision and integer arrays of up to six dimensions. On top of the Fortran wrapper, the package provides a Matlab function that simplifies the process of reading entire h5 files.

[Hierarchical Data Format in Fortran (HDFor)](https://github.com/szaghi/HDFor): reader and writer of the HDF5 file format, creating files that h5dump, h5py and ParaView open, by Stefano Zaghi. It is faster than HDF5 library 2.3.0.

[High Performance Parallel Data Interface to HDF5 (h5part)](https://github.com/zoziha/h5part): interface to the structured HDF5 data format that stores multiple time-step data for particle simulation scenarios and can be used for ParaView / VisIt visualization, by zoziha

[Object-oriented Fortran 2018 HDF5 interface](https://github.com/fccf/hdf5_interface): very simple single-file/module access to HDF5, by fccf. More advanced object-oriented Fortran HDF5 access is also available but not compatible with HDF5 1.10 like this program.

[oo_hdf](https://github.com/rjgtorres/oo_hdf): object-oriented Fortran HDF5 module, by Ricardo Torres. This library aims to create a group of classes in Fortran to interact with HDF5.


### JSON

[fJSchema](https://github.com/nncarlson/fjschema): modern Fortran library for JSON Schema validation, by Neil Carlson. It implements a subset of JSON Schema Draft 2020-12, compiles a schema once, and checks documents from files or strings, using [fYAJL](https://github.com/nncarlson/fyajl) to parse JSON. Diagnostics identify the offending value and the schema rule it violated.

[fyajl](https://github.com/nncarlson/fyajl): streaming JSON parser that implements the YAJL 2.1 parsing features exposed by [YAJL-Fort 1.4](https://github.com/nncarlson/yajl-fort), by Neil Carlson. It delivers SAX-style events through type-bound callbacks, allowing applications to populate their own data structures directly and enforce application-specific constraints during parsing, without constructing an intermediate JSON tree.

[json-fortran](https://github.com/jonathanschilling/json-fortran): KISS Fortran routines to write (multi-dimensional) data as JSON, by Jonathan Schilling

[json-fortran-benchmarks](https://github.com/jacobwilliams/json-fortran-benchmarks): benchmarks for JSON Fortran parsers, by jacobwilliams. Also comparison to Python. Discussed [here](https://fortran-lang.discourse.group/t/a-new-json-library/2197/11)

[Return of JSON for Fortran (rojff)](https://github.com/everythingfunctional/rojff): with an interface inspired by [jsonff](https://gitlab.com/everythingfunctional/jsonff), the data semantics and parser are redesigned to allow for high performance, by Brad Richardson and kmorris

[yajl-fort](https://github.com/nncarlson/yajl-fort): object-oriented interface to the YAJL C library, which is an event-driven parser for JSON data streams, by Neil Carlson


### YAML, TOML, INI, Namelists, and Input Files

[cfgio](https://github.com/pkgpl/cfgio): Fortran config file parser, by pkgpl

[FiNeR](https://github.com/szaghi/FiNeR): IO of INI (config) files for modern (2003+) Fortran projects, by szaghi and kostyfisik

[Fortran-YAML](https://github.com/BoldingBruggeman/fortran-yaml): lightweight YAML parser written in object-oriented Fortran, by jombr et al.

[fortran-yaml-cpp](https://github.com/Nicholaswogan/fortran-yaml-cpp): YAML parser for Fortran matching the YAML 1.2 spec, by Nick Wogan. This package uses the C++ package yaml-cpp to parse yaml documents and then stores the data in Fortran derived types created by fortran-yaml.

[Fyaml](https://github.com/noaa-oar-arl/Fyaml): simple YAML parser, by Barry Baker. It supports basic YAML features including nested structures, sequences, various data types (strings, integers, floats, booleans, nulls), comments, anchors, and aliases.

[mpi-libfdf-parser](https://github.com/neelravi/mpi-libfdf-parser): modern Fortran-based parser for parsing input files, by neelravi. It uses the LibFDF library and works with sequential as well as multinode calculations.

[nml](https://github.com/alex-robinson/nml): Fortran namelist I/O module intended to provide a small upgrade to native Fortran namelist functionality, by alex-robinson

[qfyaml](https://github.com/yantosca/qfyaml): quick Fortran YAML parser, by Bob Yantosca

[smartpars](https://github.com/grofz/smartpars): class to read / load from file / dump to file a bunch of parameters, by Zdenek Grof

[TinyTOML](https://github.com/archermarx/TinyTOML): small, single-file TOML parser, by Thomas Marks

[toml-f](https://github.com/toml-f/toml-f): TOML parser implementation for data serialization and deserialization in Fortran. [jonquil](https://github.com/toml-f/jonquil) provides a compatibility layer to enable TOML Fortran using libraries to consume JSON as well as allow JSON consuming libraries to try out TOML.

[yaFyaml](https://github.com/Goddard-Fortran-Ecosystem/yaFyaml): Fortran-based YAML parser, from Goddard-Fortran-Ecosystem. The rationale for this one is simply to be compatible with the containers in gFTL


### CSV, Delimited Text, and Tables

[flibcsv](https://github.com/freevryheid/flibcsv): bindings by Andre Smit to [libcsv](https://github.com/rgamble/libcsv), a fast and flexible CSV library written in pure ANSI C that can read and write CSV data

[FORTRAN-Input-Output-Toolbox](https://github.com/bryand4140/FORTRAN-Input-Output-Toolbox): subroutines for reading and writing matrices to CSV files and printing vectors and matrices, by Bryan Durham

[modernfortran-libs](https://github.com/sakamoti/modernfortran-libs): module that simulates the GNU Octave [dlmread](https://octave.sourceforge.io/octave/function/dlmread.html) and [dlmwrite](https://octave.sourceforge.io/octave/function/dlmwrite.html) functions to read and write text files, and a generic doubly linked list module, by Yuichiro Sakamoto

[table-for-fortran](https://github.com/aschneeberger/table-for-fortran): table for Fortran working in a similar way as for Astropy or pandas, by aschneeberger. Currently reads and writes csv.


### Binary Files and Serialization

[capnp-fortran](https://github.com/HaoZeke/capnp-fortran): implementation of Cap'n Proto serialization: the wire format runtime, stream framing, the packed codec, canonicalization, and a capnpc-fortran schema compiler backend, by Rohit Goswami. No C library underneath; only iso_fortran_env kinds and, for the optional C API, iso_c_binding.

[Convert Precision](https://github.com/p-costa/convert-precision): converts large binary files in parallel from/to single to/from double precision, using MPI-I/O, Pedro Costa. The code assumes that the each file contains only single- or double-precision floating-point.

[fmmap](https://github.com/PierUgit/fmmap): provides some of the features of the C posix or Windows memory mapped files under a simple and unique Fortran interface, by PierUgit. Two uses are allocating arrays that are potentially bigger the RAM+swap size, and which are backed in a temporary file (anonymous mapping), and opening existing files or creating new files, and mapping them to an array.

[fortdb](https://github.com/jpf-x/fortdb): Fortran Database (binary) file definition that allows easy reading and writing of datasets, with Fortran and Python interfaces, by jpf-x

[FORtran-based Binary-io Interface Toolkit (forbit)](https://github.com/koseiohara/forbit): Python class calling Fortran to read no-header binary files, by Kosei Ohara

[fortran-messagepack](https://github.com/Sinfaen/fortran-messagepack): prototype library for [MessagePack](https://msgpack.org/index.html) (an efficient binary serialization format) support in Fortran, by Kelly Schultz

[FortranDirectAccess](https://github.com/koseiohara/FortranDirectAccess): module to read or write binary files, with NaN is detected before output and after input, by Kosei Ohara. Functions are available for scalar, 1D, 2D, and 3D variables that are single or double precision.

[parquet-fortran](https://github.com/etempel/parquet-fortran): read and write parquet files, with the table's schema and metadata defined in the MAML format and converted to VOTable-style metadata in the parquet header, by Elmo Tempel. Around that sit the utilities a program reading columnar data usually needs — statistics, numerics, astronomy, random numbers and spatial search, program infrastructure — each importable on its own, and most of them free of any Arrow dependency.

[protobuf-fortran](https://github.com/jacobwilliams/protobuf-fortran): implementation of Protocol Buffers: a runtime library for the binary wire format, and protoc-gen-fortran, a protoc plugin (written in Fortran) that generates Fortran modules from .proto files, by Jacob Williams. Protobuf is Google’s language-neutral, platform-neutral, extensible mechanism for serializing structured data – XML, but smaller, faster, and simpler.

[readbyte](https://github.com/obreschkow/readbyte): simple routine to read individual bytes and 4/8-byte reals and integers from any file, by Danail Obreschkow

[serialbox](https://github.com/GridTools/serialbox): data serialization library and tools for C/C++ and Fortran, from GridTools

[zarr-fortran](https://github.com/jacobwilliams/zarr-fortran): implementation of Zarr, the format for chunked, compressed N-dimensional arrays, by Jacob Williams. Read and write Zarr v2 and v3 arrays and groups.


### Compression and Archives

[Fortran Data Compression](https://github.com/SokolAK/Fortran-Data-Compression): sample programs demonstrating the ability to compress/decompress data on the fly when writing to or reading from a file in Fortran using named pipes (FIFOs), by SokolAK

[fortran-sperr](https://github.com/ofmla/fortran-sperr): interface bindings by Oscar Mojica to [SPERR](https://github.com/NCAR/SPERR), a lossy scientific (floating-point) data compressor in C and C++ that produces one of the best rate-distortion curves

[fortran-zstd](https://github.com/interkosmos/fortran-zstd): Fortran 2018 interface bindings to selected [Zstandard](https://facebook.github.io/zstd/) functions, by interkosmos. Zstandard is a fast compression algorithm, providing high compression ratios.

[fortran_huffman](https://github.com/Euler-37/fortran_huffman): Huffman code compression, by Euler-37

[fortzip](https://github.com/lazy-fortran/fortzip): DEFLATE (RFC 1951), zlib (RFC 1950) and gzip (RFC 1952) compression and decompression with CRC-32 and Adler-32, by Christopher Albert

[sz3_simple_example](https://github.com/ofmla/sz3_simple_example): bindings by Oscar Mojica for the [SZ3 lossy compression library](https://github.com/szcompressor/SZ3), allowing seamless integration of SZ3 compression capabilities into Fortran projects

[zip-fortran](https://github.com/jacobwilliams/zip-fortran): read, write and modify ZIP archives, by Jacob Williams. Implements DEFLATE compression and decompression, ZIP64 support, and CRC checking.


### Domain-Specific File Formats

[ciftbx](https://github.com/yayahjb/ciftbx): tool box of routines for manipulating Crystallographic Information File ([CIF](https://www.iucr.org/resources/cif)) data, by Sydney R. Hall and Herbert J. Bernstein

[Fortran-OpenPMD-File-Writers](https://github.com/UCLA-Plasma-Simulation-Group/Fortran-OpenPMD-File-Writers): writes in parallel 2D/3D mesh field data and particle data into HDF5 files using the OpenPMD standard, by Frank S. Tsung et al.

[fvtkhdf](https://github.com/nncarlson/fvtkhdf): library providing a high-level, object-oriented interface for generating VTKHDF files, a relatively new HDF5-based VTK file format used by ParaView, by Neil Carlson. It is designed for high-performance computing (HPC) applications, offering robust MPI-parallel output via HDF5, while also supporting serial workflows.

[plot3dtool](https://github.com/Adermr/plot3dtool): library providing uniform interfaces helping process files in PLOT3D format, by Zhenling Jia. PLOT3D is a standard file format in computational fluid dynamics used for storing grid and results data.

[rsfio](https://github.com/pkgpl/rsfio): [RSF file](https://reproducibility.org/wiki/Guide_to_RSF_file_format) input/output module, by Wansoo Ha, independent from [Madagascar](https://reproducibility.org/wiki/Main_Page). It can be used to read and write integer and single precision real and complex data in up to 9 dimensions, with a separate header text file.

[sci-format-io](https://github.com/aminilia/sci-format-io): scientific I/O converters that read NetCDF-4 datasets and write Zarr v3 (zarr_format: 3) and WMO GRIB2 (Edition 2) files directly from scratch — paired with an automated read/write/storage efficiency benchmark and cross-language verification & validation suite (verified against zarr-python v3 and ECMWF ecCodes), by Amin Ilia

[SDF_FORTRAN](https://github.com/Warwick-Plasma/SDF_FORTRAN): library for accessing files in the SDF (self-describing file) format, by Keith Bennett et al.

[stl-fortran](https://github.com/jacobwilliams/stl-fortran): Fortran STL (stereolithography) File I/O, by Jacob Williams

[SUIO](https://github.com/pkgpl/SUIO): library for input/output of SU files, by Wansoo Ha, independent from the [Seismic Unix](https://wiki.seismic-unix.org/start) package

[VTKFortran](https://github.com/szaghi/VTKFortran): parse and emit files conforming VTK (XML) standard, by szaghi et al.


### General I/O Utilities

[fcat](https://github.com/soonsimple/fcat): port of `cat` command used to concatenate file(s) to standard output, by soonsimple

[fcore](https://github.com/jchristopherson/fcore): string handling and i/o routines, by jchristopherson

[fed](https://github.com/degawa/fed): functions to make it easier to create Fortran edit descriptors, by Tomohiro Degawa

[IO Fortran Library](https://github.com/acbbullock/IO-Fortran-Library): module providing high level routines for doing internal and external IO, by Austin C. Bullock. In particular, the module provides a handful of generic interfaces for performing string-based and array-based IO that are useful for recording program data, reading data into programs, and for writing formatted logs and output. 

[io_utilities](https://github.com/arjenmarkus/io_utilities): modules to help with input and output, by Arjen Markus: <b>cmdparse</b> parser for minimalistic commands (keyword and zero or more arguments), <b>keyvars</b> read in INI-files and fill in the values of the variables automatically, can also save the data in an INI-file, <b>progressbar</b> presents a progress bar on the screen (supports different styles)

[M_display](https://github.com/urbanjost/M_display): standard Fortran 95 module for printing scalars, vectors, and matrices to external files, by urbanjost. The module can display variables of default kind of all intrinsic types (integer, real, complex, logical, and character), and add-on modules are provided for data of the nondefault kind. 


### Other

[movingAverage](https://github.com/koseiohara/movingAverage): compute moving average field for various grid sizes for 1, 2, and 3 dimensional data read from a file, by Kosei Ohara
