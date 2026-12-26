## Containers and Generic Programming

* [Linked Lists, Stacks, and Queues](#linked-lists-stacks-and-queues) (13)
* [Hash Tables and Dictionaries](#hash-tables-and-dictionaries) (12)
* [Generic Container Libraries and Templates](#generic-container-libraries-and-templates) (13)
* [Dynamic Arrays and Array Utilities](#dynamic-arrays-and-array-utilities) (10)
* [Data Frames and Tables](#data-frames-and-tables) (7)
* [Trees, Heaps, Sets, and Bit Arrays](#trees-heaps-sets-and-bit-arrays) (6)
* [Polymorphism, Smart Pointers, and Type Utilities](#polymorphism-smart-pointers-and-type-utilities) (6)
* [Parameter Lists and Configuration](#parameter-lists-and-configuration) (3)
* [Other](#other) (2)

### Linked Lists, Stacks, and Queues

[ClassicalDataStructuresF95](https://github.com/truongd8593/ClassicalDataStructuresF95): classical data structures such as the singly linked list and stack, by truongd and Sesshōmaru

[flinkedlist](https://github.com/sakamoti/flinkedlist): object-oriented library providing an simple linked list, with the ability to sort elements with a user-defined function, apply a user-defined function in each node, and a convenience method to aid print debugging by automatically displaying variables of built-in types and providing a dedicated display function for user-defined types, by Yuichiro Sakamoto

[flist](https://github.com/jacobwilliams/flist): modern Fortran linked lists using unlimited polymorphic derived types, by Jacob Williams

[fll](https://github.com/libm3l/fll): multi-level linked list library with parallel I/O, used in a project described in [Recent Developments in Fun3D and LoCi/CHEM CFD Codes Towards Multiphysics Modeling](https://arc.aiaa.org/doi/10.2514/6.2020-1033), by A. Jirasek and J. Seidel (2020)

[for_fifo_queue](https://github.com/jordan4ibanez/for_fifo_queue): dense linked fifo queue, by jordan4ibanez. It is dense because it allows unlimited polymorphism in the queue without using additional indirection.

[Fortran-Linked-List](https://github.com/ChetanKarwa/Fortran-Linked-List): linked list module for stdlib of fortran-lang, by ChetanKarwa

[fortran-list](https://github.com/LadaF/fortran-list): generic list implementation in Fortran 2003, by Vladimír Fuka. Uses unlimited polymorphics or parametric polymorphism.

[fstack](https://github.com/jake-87/fstack): custom stack type for Fortran 2003 that implements a C-style stack, by jake-87. The advantage of this model is that one can have multiple stacks at any one time, so there is no need to juggle them -- just allocate another one.

[LinkedList](https://github.com/pedro-ricardo/LinkedList): simple implementation of heterogeneous linked list in a single module, by Pedro Ricardo C. Souza

[LinkedList](https://github.com/degawa/LinkedList): doubly linked list for Fortran 2003, by Tomohiro Degawa. The list is based on object-oriented programming, so the list can treat all types Fortran supports, including integer, real, character and derived types by using the unlimited polymorphism feature.

[list](https://github.com/grofz/list): easy-to-use implementation of Python-like lists, with methods append(), clear(), copy(), count(), extend(), insert(), pop(), remove(), reverse(), sort(), by Zdenek Grof

[slinked-list](https://github.com/zoziha/slinked-list): simple generic singly linked list module for in-memory storage of small amounts of data, by zoziha

[unlimited_polymorphic_lists_f2008](https://github.com/paulovcmedeiros/unlimited_polymorphic_lists_f2008): doubly-linked lists for unlimited polymorphic objects, by Paulo V. C. Medeiros


### Hash Tables and Dictionaries

[dict_interop](https://github.com/mgoonde/dict_interop): interoperable dictionary structure, by miha gunde

[fdict](https://github.com/zerothi/fdict): native Fortran 90 dictionary with hash tables for retaining any data-type in a Python-like dictionary, by Nick Papior

[ffhash](https://github.com/jannisteunissen/ffhash): generic and fast hash table similar to khash in C, by Jannis Teunissen

[fh_table](https://github.com/dbartilson/fh_table): modern Fortran hash functions and hash tables, by dbartilson

[fhash](https://github.com/LKedward/fhash): hash table with support for generic keys and values, by Laurence Kedward

[fortran-dictionary](https://github.com/keksipurkki/fortran-dictionary): implementation of a hashmap aka dictionary, by Elias Toivanen

[fortran_hash_table](https://github.com/pdebuyl/fortran_hash_table): implements a "<string,string>" hash table based on the [djb2](http://www.cse.yorku.ca/~oz/hash.html) hash function, by Pierre de Buyl

[hashmap_f90](https://github.com/jordan4ibanez/hashmap_f90): bindings to [hashmap.c](https://github.com/tidwall/hashmap.c), by jordan4ibanez

[hashtable](https://github.com/jvdp1/hashtable): hash tables by Jeremie Vandenplas based on the function hashword in [lookup3.c](http://burtleburtle.net/bob/c/lookup3.c) by Bob Jenkins. Five derived types are available, for character, integer, and real scalars, and for integer and real arrays

[M_hashkeys](https://github.com/urbanjost/M_hashkeys): collection of hash key generator modules, by urbanjost

[maps](https://github.com/degawa/maps): wrapper by Tomohiro Degawa for [stdlib_hashmaps](https://stdlib.fortran-lang.org/page/specs/stdlib_hashmaps.html) that simplifies adding a key-value mapping and getting the value mapped to a key

[murmur3f](https://github.com/marshallward/murmur3f): implementation of Murmur3, a non-cryptographic hash function, by Marshall Ward


### Generic Container Libraries and Templates

[collections](https://github.com/jchristopherson/collections): set of types supporting collections in Fortran, by Jason Christopherson. Currently, the library contains a generic, dynamically sizable list and a generic linked-list type.

[FMacro](https://github.com/hsnyder/FMacro): template preprocessor for Fortran, by Harris Snyder. Aims to address Fortran's lack of support for generic programming with a simple preprocessor, modeled after some of the language committee's early ideas for a template language feature, to be included in a future Fortran standard.

[Fortran Elements Library](https://github.com/gronki/fortran-elements): list, dictionary, shared pointer, and error handler, by Dominik Gronkiewicz

[Fortran Implementation of Abstract Types (FIAT)](https://github.com/Fortran-FOSS-Programmers/FIAT): aims to implement various common data structures in Fortran, by Chris MacMackin and gitter-badger. These will be implemented in a generic manner using a container type. This was originally developed in [PolyCon](https://github.com/cmacmackin/PolyCon) but has since been folded into FIAT, with some improvements.

[Fortran Library based on Interfaces and Templates (FLIT)](https://github.com/lanl/flit): generic library providing a number of useful functionalities for computational geophysics and beyond, by Kai Gao. These functionalities include several single/multi-dimensional array manipulation functions/subroutines, flexible parameter reading from textual file or command line arguments, signal and image filtering and processing, integral transforms, interpolation, statistical functions, and so on. 

[Fortran Preprocessor Templates for Dynamic Data Structures (FPT-DDS)](https://github.com/alexispaz/FortranTemplates): implements Fortran templates to create dynamic data structures using preprocessor directives, by Sergio Alexis Paz. A data structure for an arbitrary data type can be easily constructed by defining a few preprocessor variables and including the corresponding files distributed in the include folder.

[Fortran Template Library (FTL)](https://github.com/SCM-NV/ftl): generic containers, versatile algorithms, easy string manipulation, and more, by Robert Rüger and Tomáš Trnka. It is heavily inspired by C++'s standard library, especially the part that is commonly referred to as the Standard Template Library (STL).

[Fortran Template Library (FTL)](https://github.com/ffadrique/FTL): object-oriented implementation of generic containers similar to the C++ STL (Standard Template Library), by Fran Martinez Fadrique. Not all elements present in STL are implemented in FTL, yet the documentation in http://www.cplusplus.com/reference/stl/ can be used as generic conceptual reference.

[fortran-container](https://github.com/dongli/fortran-container): resizable array, hash table, and linked list, by Li Dong et al.

[Fortran_Container](https://github.com/zhenkunl/Fortran_Container): Python-like heterogeneous container library (any, list, tuple, dict, set, deque, stack, queue), by Zhenkun Li

[FTObjectLibrary](https://github.com/trixi-framework/FTObjectLibrary): provides a collection of reference counted Fortran 2003 classes to facilitate writing generic object oriented Fortran programs, by David A. Kopriva et al.

[gFTL](https://github.com/Goddard-Fortran-Ecosystem/gFTL): provides a mechanism to easily create robust containers and associated iterators which can be used within Fortran applications, from Goddard-Fortran-Ecosystem. The primary methods are intended to be as close to their C++ STL analogs as possible. Also see [gFTL-shared](https://github.com/Goddard-Fortran-Ecosystem/gFTL-shared)

[qContainers](https://github.com/darmar-lt/qcontainers): container library for Fortran language. It enables one to store any internal Fortran data type and any derived data type to the container. It implements containers for key/value pairs: tree table and hash table, and containers for objects: list and vector.


### Dynamic Arrays and Array Utilities

[array_range](https://github.com/degawa/array_range): provides user-defined types array_range{1|2|3}d_type to improve the manipulation of bounds of Fortran arrays, by Tomohiro Degawa

[enhanced-allocatables](https://github.com/PierUgit/enhanced-allocatables): proposal to extend allocatable arrays to be dynamically reallocatable/resizable, with an implementation that calls C++, by PierUgit

[farena](https://github.com/dacarnazzola/farena): simple Fortran Arena Allocator for Real Arrays, by dacarnazzola. It supports arrays from rank 1-15, and will take either 32-bit or 64-bit integer dimensions for 1D requests.

[fortran_vector](https://github.com/jordan4ibanez/fortran_vector): bindings to c-vector by jordan4ibanez. [C-vector](https://github.com/eteran/c-vector) is a dynamic array implementation in C similar to the one found in standard C++.

[fortran_vector](https://github.com/Euler-37/fortran_vector): derived type for vector of integers, with procedures `init`, `append`, `size`, `pop`, `remove`, `delete`, `unique`, `sort`, `cut`, and `clear`, by Euler-37

[M_flatten](https://github.com/urbanjost/M_flatten): provides a procedure which returns a rank one array pointer which points to a scalar or an array of any shape, by urbanjost. This allows a procedure with an explicit interface to have an argument that is a scalar or multi-dimensioned array as well as a vector passed without having to define a generic interface.

[multidim_loop_iterator](https://github.com/grofz/multidim_loop_iterator): versatile iterator for multi-dimensional loops with customizable lower bounds, upper bounds, and strides for each dimension, by Zdenek Grof. It simplifies the process of iterating over multi-dimensional arrays by abstracting the complexities of nested loops.

[Multidimensional Array Containers (MAC)](https://github.com/irukoa/MAC): library to create and manipulate arrays of any rank, by Álvaro R. Puente-Uriona, meant to serve as a building block for codes that expand on "rank-agnostic" programming

[rearrayfx](https://github.com/aradi/rearrayfx): demonstrates a reallocatable array structure with overprovision at re-allocation in order to decrease the number of reallocations, by Bálint Aradi

[VectorClass](https://github.com/thchang/VectorClass): Fortran 2003 dynamic memory array that functions similarly (but not identically) to the C++ Vector class, by Tyler Chang


### Data Frames and Tables

[DataFort](https://github.com/rngil/DataFort): dataframes library, providing pandas/polars/dplyr-like functionality for scientific computing and data analysis, by Renee Gil

[DataFrame](https://github.com/Beliavsky/DataFrame): `DataFrame` is a Fortran derived type with indices, columns, and values of type `integer`, `character`, and `real(kind=dp)`, and `Table` is similar but has indices of type `character`, by Beliavsky. With the `DataFrame` and `Table` and associated procedures, it is simple to read CSV files and compute and display associated statistics.

[fdata](https://github.com/Atlas-Foundation-Org/fdata): handy in-memory netCDF Dataset for 1-D arrays only (making it similar to a pandas DataFrame), by HvK Oklawingu. It is a modernized fork of the original [dataset1d](https://github.com/perrette/dataset1d) project by perrette.

[fortran-table](https://github.com/tkdhss111/fortran-table): pure functions for table manipulation, such as `select`, `filter`, `join`, `insert_or_replace`, `write_csv`, `read_csv`, and conversion of columns to a specified type, by Hisashi Takeda. It provides SQL-like table manipulation, with all data are stored as character variables.

[fortranDF](https://github.com/jaiken17/fortranDF): data frame that can have columns of different types, by Joshua Aiken

[fxarray](https://github.com/openEarthModelling/fxarray): library for labeled multi-dimensional arrays, inspired by [xarray](https://github.com/pydata/xarray), by Fan Zhang. It provides registry-based state management for scientific simulations, with support for NetCDF/HDF5 I/O, parallel computing via MPI, and GPU/parallel kernel dispatch via Kokkos.

[grizzly](https://github.com/samharrison7/grizzly): native library for tabular data analysis and manipulation using pandas-, Polars- and Arrow-like dataframes, by Sam Harrison. Supported types are int32, int64, real32, real64, logical and string.


### Trees, Heaps, Sets, and Bit Arrays

[bitfield](https://github.com/PierUgit/bitfield): implementation of 1D bit array, by PierUgit

[integer_set](https://github.com/jordan4ibanez/integer_set): simple unoptimized 32-bit and 64-bit integer sets, by jordan4ibanez

[mheap](https://github.com/trifling/mheap): implementation of the heap data structure, by Daniel Peña

[MORTon Indexer (Z-order) Fortran environment (MORTIF)](https://github.com/szaghi/MORTIF): library to encode and decode multidimensional integer indexes into Morton's Z-order, by Stefano Zaghi and Francesco Salvadore

[quadtree-fortran](https://github.com/gidonbauer/quadtree-fortran): quadtree implementation by Gidon Bauer

[Yet Another Fortran Tree (yaftree)](https://github.com/gronki/yaftree): single-module lightweight implementation of a dictionary (key--value pairs) and set (only keys), by Dominik Gronkiewicz. Some features, such as interface for popular data types (INTEGER, CHARACTER etc) are intentionally omitted to keep the size down to the minimum.


### Polymorphism, Smart Pointers, and Type Utilities

[any](https://github.com/degawa/any): user-defined type for mimicking procedures that can return different types, by Tomohiro Degawa

[enumul](https://github.com/degawa/enumul): incomplete typed enumerator emulator for Fortran, by Tomohiro Degawa

[M_anything](https://github.com/urbanjost/M_anything): use polymorphism to allow promoting, casting and molding intrinsic types, by urbanjost

[PolyCon](https://github.com/cmacmackin/PolyCon): abstract container derived type which can be used as a sort of unlimited polymorphic entity whose contents are retrievable with type-guards, by Chris MacMackin. Different subclasses are created in order to hold different data-types.

[smart-pointers](https://github.com/sourceryinstitute/smart-pointers): tracks references to program resources and automates the freeing of those resources if and only if the reference count drops to zero, by Damian Rouson et al. Most commonly, the reference is a pointer and the resource is memory.

[Traits-for-Fortran](https://github.com/difference-scheme/Traits-for-Fortran): A traits system for Fortran is described, by Konstantinos Kifonidis et al. Its aim is to endow the language with state-of-the-art capabilities for both compile-time and run-time polymorphism, that are similar to those of the Swift, Rust, Go, or Carbon languages.


### Parameter Lists and Configuration

[Fortran Parameter List (FPL)](https://github.com/victorsndvg/FPL): Fortran 2003 library that can manage the parameters of a program from a single point, by victorsndvg. FPL is an extendible container (dictionary) of <Key, Value> pairs, where the Key is a character string and the Value can be, by the default, of the basic data types.

[parameter-list](https://github.com/nncarlson/parameter-list): library providing a hierarchical, type-safe container of named values for passing configuration options and structured input data between software components, by Neil Carlson. Parameter lists can be nested to mirror the structure of an application.

[repot](https://github.com/degawa/repot): abstract data types designed for the repository pattern for reading configuration files in Fortran, by Tomohiro Degawa. The repository pattern is a design pattern that makes an object persistent in a repository and reconstructs it from the repository. [Repot_examples](https://github.com/degawa/repot_examples) has practical usage examples.


### Other

[Fortran mimetic abstraction language (Formal)](https://github.com/BerkeleyLab/formal): supports research on mimetic software abstractions for tensor calculus by providing
derived types that mimic tensor fields and differential and integral operators for writing tensor expressions, by Damian Rouson and Dan Bonachea

[Fortran_competitive_library](https://github.com/osada-yum/Fortran_competitive_library): library for solving [AtCoder](https://atcoder.jp/) problems, implementing a binary indexed tree, hash table, linked list, tuples, and merge and selection sort
