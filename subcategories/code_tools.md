## Code Tools

* [Source Conversion and Formatting](#source-conversion-and-formatting) (6)
* [Preprocessors and Symbolic Code Generation](#preprocessors-and-symbolic-code-generation) (4)
* [FPM Plugins, Build Tools, and Dependencies](#fpm-plugins-build-tools-and-dependencies) (9)
* [Documentation, Code Analysis, and Version Control](#documentation-code-analysis-and-version-control) (3)
* [Debugging, Logging, and Error Handling](#debugging-logging-and-error-handling) (9)
* [Progress Bars and Run Monitoring](#progress-bars-and-run-monitoring) (3)
* [Compilers and Low-Level Tools](#compilers-and-low-level-tools) (3)

### Source Conversion and Formatting

[f2f90](https://github.com/btrettel/f2f90): utility to convert FORTRAN 77 fixed source form to Fortran 90 free source form, by Michael Metcalf, Peter A. Rochford, and Ben Trettel

[ffixed2free](https://github.com/MeteoSwiss/ffixed2free): converts FORTRAN fixed-format source code (FORTRAN 77 style) to free-format source code (Fortran 90 style), by Pirmin Kaufmann and Martin Schraner. Ffixed2free does not require the fixed-format code to be restricted to the FORTRAN 77 standard.

[fformat](https://github.com/jacobwilliams/fformat): formatter for free-form Fortran, by Jacob Williams. It re-indents code (statements by nesting depth, continuation lines by alignment with brackets, assignments, only: and ::, comment lines like the code around them), adjusts the blanks around operators, splits code lines that are too long, and can change the letter case of keywords and operators and the spelling of relational operators.

[format-fortran](https://github.com/jmriff/format-fortran): lightweight pretty-printer (indenter) for free-form Fortran source code, by J. Riff

[to_f90](https://github.com/jbdv-no/to_f90): Alan Miller's tool for converting Fortran 77 code to free-form Fortran 90 code, from jbdv-no

[uf90](https://github.com/nnardoto/uf90): translates Unicode mathematical notation into standard Fortran, by Nathanael Nardoto Batista. It supports Greek letters, calculus prefixes, numeric subscripts, alphanumeric subscripts, and superscripts. 


### Preprocessors and Symbolic Code Generation

[fortsym](https://github.com/lazy-fortran/fortsym): computer algebra for Fortran: derive expressions symbolically, generate Fortran and CUDA kernels from them, and check generated or hand-written code against the symbolic definition, all inside the normal build and test run, by Christopher Albert

[fpx.f](https://github.com/davidpfister/fpx.f): simple, embeddable, open-source preprocessor written in modern Fortran, by David Pfister. It is mostly compliant to a C preprocessor, fine-tuned for the specificity of the Fortran language.

[prep](https://github.com/urbanjost/prep): streamlined pre-processor primarily designed for use with Fortran, by urbanjost. It does not support procedural macros but does support variable substitution and reusable free-format text blocks which allows for basic templating as well as easy construction of multi-line CHARACTER variables; and is quite capable of supporting traditional conditional compilation.

[symengine.f90](https://github.com/symengine/symengine.f90): Fortran wrappers by Rikard Nordgren and Ondřej Čertík of SymEngine, a fast symbolic manipulation library, written in C++


### FPM Plugins, Build Tools, and Dependencies

[fortcache](https://github.com/lazy-fortran/fortcache): compiler cache for Fortran, by Christopher Albert. It wraps a gfortran compilation, keys it by the compiler, the arguments, the (preprocessed) source, its include files and the module files it uses, and restores the stored object and module files when nothing changed.

[fpm-deps](https://github.com/ivan-pi/fpm-deps): generates dependency graphs of Fortran packages, by Ivan Pribec

[fpm-gdb](https://github.com/urbanjost/fpm-gdb): plugin for FPM that runs gdb in vim on Linux, by urbanjost

[fpm-makefile](https://github.com/urbanjost/fpm-makefile): fpm plugin that resolves a project's dependency graph and generates a standalone, portable GNU Makefile, by urbanjost

[fpm-modules](https://github.com/davidpfister/fpm-modules): FPM module to generate module dependency charts, by David Pfister

[fpm-search](https://github.com/urbanjost/fpm-search): finds information about registered fpm (Fortran Package Manager) packages, by urbanjost

[fpm-watch](https://github.com/gha3mi/fpm-watch): plugin for the Fortran Package Manager that automatically rebuilds, tests or runs a project whenever relevant source files change, by Seyed Ali Ghasemi. It supports dependency awareness, low CPU idle mode and automatic restart capability.

[mk-fdeps](https://github.com/lsmenicucci/mk-fdeps): extracts dependencies between Fortran program units across multiple free format source files and generates corresponding Make recipes, by Lucas Menicucci. Preprocessing and submodules are supported.

[version-f](https://github.com/minhqdao/version-f): implementation of [Semantic Versioning 2.0.0](https://semver.org/) by Minh Dao that aims to be a user-friendly tool for handling versions in Fortran projects.


### Documentation, Code Analysis, and Version Control

[fdoc](https://github.com/jacobwilliams/fdoc): documentation generator for modern Fortran, by Jacob Williams. It reads the same project files and doc comments as [FORD](https://github.com/Fortran-FOSS-Programmers/ford), so it can take over from FORD on an existing project without changing the code, and it is much faster.

[Flint](https://github.com/marshallward/flint): command-line tool for exploring and maintaining source code, by Marshall Ward et al. One can use it to find where a name appears, see how a module is organized, review formatting changes, or generate reference pages from source comments.

[fortran-git](https://github.com/interkosmos/fortran-git): Fortran 2008 ISO C binding interfaces to [libgit2](https://github.com/libgit2/libgit2), by interkosmos


### Debugging, Logging, and Error Handling

[exception_handling](https://github.com/tillackseb/exception_handling): tools for exception handling and tracing, by Sebastian Tillack

[exceptions](https://github.com/arjenmarkus/exceptions): experiment with exceptions in Fortran via a simple preprocessing step, by Arjen Markus

[flavanaly](https://github.com/degawa/flavanaly): wrapper for [Fortran-stdlib logger](https://stdlib.fortran-lang.org/page/specs/stdlib_logger.html) that enhances log messages with purpose classification and message categorization, by Tomohiro Degawa

[Fortran Debug Utilities](https://github.com/plevold/fortran-debug-utils): collection of some utilities useful for debugging code, by Pål Levold

[fortran-logger](https://github.com/tkdhss111/fortran-logger): simple multi-threaded logger for Fortran, with ANSI coloring on terminal {Fatal, Error, Warn, Debug, Info} and email capability with "sendmail" argument, by Hisashi Takeda

[Fortran-RefCount](https://github.com/LadaF/Fortran-RefCount): simple reference counting for Fortran

[fortran2018-conditional-memory](https://github.com/kevinmatthes/fortran2018-conditional-memory): library for the conditional allocation and deallocation of allocatable objects of Fortran intrinsic types, by Kevin Matthes 

[libfde](https://github.com/Zorkator/libfde): Fortran Development Extensions (library), by Zorkator

[m_err2](https://github.com/mgoonde/m_err2): independent error-storing and reporting type, using the __FILE__ and __LINE__ macros of the C-preprocessor, by Miha Gunde


### Progress Bars and Run Monitoring

[bench-cli](https://github.com/Lateralus138/bench-cli): cross-platform command line tool to benchmark commands and other executables/scripts in command lines written in Fortran, by Lateralus138. Very precise and fast.

[progRESS+repORT (progrep}](https://github.com/SomajitDey/progrep): utility to show live progress, status and stats of a running simulation or any compute job that executes a given number of iterations, by SomajitDey. Progrep can report for both serial (single-core) and parallel (multi-core/multi-node - e.g. OpenMP/MPI) jobs.

[progress-bar](https://github.com/zoziha/progress-bar): simple progress bar module that is typically used to display the time integration process, by zoziha


### Compilers and Low-Level Tools

[dbrew-for](https://github.com/ivan-pi/dbrew-for): interfaces to the DBrew library for Dynamic Binary Rewriting by Ivan Pribec

[ps2-fortran](https://github.com/cabra-lat/ps2-fortran): bare-metal port of GNU libgfortran (GCC 15.2.0, `mips64r5900el-ps2-elf-gfortran`) targeting the Sony PlayStation 2 Emotion Engine (MIPS R5900 N32 ABI) and `ps2dev/ps2sdk`, verified end-to-end on real PlayStation 2 hardware over `ps2link`, by cabra.su

[urclfortran](https://github.com/Verlio-H/urclfortran): work-in-progress Fortran compiler written in modern fortran, currently targeting 16 bit URCL, by Verlio-H. Also [urcl-ld](https://github.com/Verlio-H/urcl-ld) to link URCL files.
