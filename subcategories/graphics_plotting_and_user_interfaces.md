## Graphics, Plotting, and User Interfaces

* [Interfaces to Gnuplot, Matplotlib, and Other Plotting Programs](#interfaces-to-gnuplot-matplotlib-and-other-plotting-programs) (10)
* [Native Plotting Libraries](#native-plotting-libraries) (12)
* [PGPLOT, PLplot, DISLIN, and Legacy Graphics](#pgplot-plplot-dislin-and-legacy-graphics) (11)
* [Graphical User Interfaces](#graphical-user-interfaces) (8)
* [Terminal User Interfaces and Colored Text](#terminal-user-interfaces-and-colored-text) (10)
* [Low-Level Graphics, OpenGL, and Rendering](#low-level-graphics-opengl-and-rendering) (12)
* [Images and Color](#images-and-color) (6)
* [Geometry, CAD, and Visualization Formats](#geometry-cad-and-visualization-formats) (7)
* [Other](#other) (1)

### Interfaces to Gnuplot, Matplotlib, and Other Plotting Programs

[fdata2pyplot](https://github.com/GasinAn/fdata2pyplot): simple module for passing Fortran output to a Python script to later use Matplotlib to make a figure, by Jiachen An

[fortran-grace](https://github.com/interkosmos/fortran-grace): collection of Fortran 2018 interfaces to the scientific plotting tool [Grace](https://plasma-gate.weizmann.ac.il/Grace/)/XmGrace, by interkosmos. This library covers the FORTRAN 77 and the C API of Grace. This library covers the FORTRAN 77 and the C API of Grace.

[fortran2018-asymptote](https://github.com/kevinmatthes/fortran2018-asymptote): generate drawings using the [Asymptote Vector Graphics Language](https://asymptote.sourceforge.io/), by Kevin Matthes

[fplot](https://github.com/jchristopherson/fplot): provides a convenient interface for plotting with Gnuplot, by jchristopherson

[fplt](https://github.com/sebastian-mutz/fplt): scientific plotting library for producing high-quality ("publication-ready") figures quickly by leveraging the GMT(Generic Mapping Tools) C-API and Fortran's derived types, by Sebastian G. Mutz. FPLT includes procedures for producing geographical maps, xy-plots, heat maps, animated figures, and more.

[libgnuplot-fortran](https://github.com/JoseAntonioLattice/libgnuplot-fortran): routines for plotting inside Fortran using Gnuplot, by JoseAntonioLattice

[ogpf](https://github.com/kookma/ogpf): Object-Based Interface to GnuPlot from Fortran, by kookma

[pltFor](https://github.com/DamienMinenna/pltFor): Fortran-Python interface library to plot figures directly in Fortran, by Damien Minenna

[pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran): generate plots from Fortran using Python's [matplotlib.pyplot](https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.html), by jacobwilliams

[tikz-fortran](https://github.com/huijunchen9260/tikz-fortran): module that generates figures using [PGF/Tikz](https://en.wikipedia.org/wiki/PGF/TikZ), a pair of languages for producing vector graphics, by Hui-Jun Chen


### Native Plotting Libraries

[accis](https://github.com/ihutch/accis): plotting and graphics library by Ian Hutchinson. Related project: [PLOTTRACES](https://github.com/ihutch/PLOTTRACES)

[Contour_531](https://github.com/lguez/Contour_531): modern wrapper by Lionel Guez around subroutines of Jack Dongarra for determining sequences of points in the plane which may be used to draw contours through equal values of a surface, in module 531 of TOMS

[fortplot](https://github.com/lazy-fortran/fortplot): native plotting inspired by Python's matplotlib.pyplot and [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran), by Christopher Albert

[fortplotlib](https://github.com/krystophny/fortplotlib): native plotting inspired by [matplotlib.pyplot](https://matplotlib.org/3.5.3/api/_as_gen/matplotlib.pyplot.html) and [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran), by Christopher Albert. It also has a Python interface installable via pip that can be used as a drop-in replacement for matplotlib.pyplot for a limited set of features.

[FORtran Easy Svg Interactive Gnuplot-like Html Tool (foresight)](https://github.com/szaghi/foresight): interactive HTML, SVG and text plots from a Fortran library or a gnuplot-style command line, by Stefano Zaghi

[fplot.cli](https://github.com/davidpfister/fplot.cli): saves fplotlib figures as JSON, and draws them from the command line, by David Pfister

[fplotlib](https://github.com/fortran-lang/fplotlib): plotting library with a pylab-style API, writing SVG, PNG, PDF and EPS, by Ondřej Čertík and José Alves

[graffer](https://github.com/jtappin/graffer): interactive tool for generating plots of data and/or functions, by James Tappin. The original graffer was an IDL program. This version provides most of the same functionality in a Fortran program using gtk-fortran and plplot for the GUI and plotting respectively. To display functions gdl (gnudatalanguage) or IDL is required.

[M_draw - low level vector graphics library](https://github.com/urbanjost/M_draw): base graphics library intended for use with Fortran although largely written in C. It is based on the public domain VOGLE graphics library. It allows for creating vector-based graphics with a variety of output devices.

[M_pixel](https://github.com/urbanjost/M_pixel): creates pixel images with a vector-oriented graphics library that emulates a subset of the [M_draw](https://github.com/urbanjost/M_draw) vector graphics library, by urbanjost. It is supplemented with additional modules that read and write GIF files, including animated GIFs.

[M_slices](https://github.com/urbanjost/M_slices): basic slice plot module based on M_draw(3f), by urbanjost. A 3-d surface is plotted by plotting slices through the volume which are parallel to the x-y plane.

[PyFerret](https://github.com/NOAA-PMEL/PyFerret): Ferret is an interactive computer visualization and analysis environment designed to meet the needs of oceanographers and meteorologists analyzing large and complex gridded data sets, from NOAA/PMEL. It runs on recent Unix and Mac systems, using X windows for display. PyFerret, introduced in 2012, is a Python module wrapping Ferret.


### PGPLOT, PLplot, DISLIN, and Legacy Graphics

[7-Fortran-plots](https://github.com/Shahid718/7-Fortran-plots): demonstrates the usage of 7 [DISLIN](https://www.dislin.de/) routines for data plotting, creating line graphs, color and contour plots, and surface, bar, and pie charts, by Shahid718

[button](https://github.com/nicocardiel/button): library to use graphical buttons with PGPLOT, by Nicolás Cardiel

[CHART_COUPE](https://github.com/meom-group/CHART_COUPE): Fortran plotting package base on NCL libraries, tuned for geophysical numerical model output, from meom-group

[Dislin_x_y_plot](https://github.com/andizuend/Dislin_x_y_plot): generates plots from within a Fortran program nearly as easily as with the provided [Dislin](https://www.dislin.de/) "quickplots", by Andi Zuend. However, unlike the quickplots, this module offers a lot more options for controlling the plot page, axis system and various curve properties. It also makes adding multiple x--y data sets (curves) to a single plot easy.

[M_calcomp](https://github.com/urbanjost/M_calcomp): old graphics library used in conjunction with M_draw for work with old codes, by urbanjost. The CALCOMP library is a simple set of FORTRAN callable graphic routines that allows users to quickly construct plots.

[PG2PLplot](https://github.com/AstroFloyd/PG2PLplot): facilitate the transition from Fortran code linked against [PGPlot](https://sites.astro.caltech.edu/~tjp/pgplot/) to linking it against [PLplot](http://plplot.sourceforge.net/), which is open source and maintained. Currently, many PGPlot routines are included, but the code is by no means exhaustive.

[pgex001](https://github.com/FraLaz1971/pgex001): pgplot examples, by Francesco Lazzarotto

[PGPLOT](https://github.com/astroumd/pgplot): library for making simple scientific graphs. This version has patches by Peter Teuben et al.

[plplot-windows-bin](https://github.com/arjenmarkus/plplot-windows-bin): provides a binary distribution for PLplot on Windows, even if only ad hoc and limited to Fortran, by Arjen Markus. There are examples of calling PLplot from Fortran.

[PlPlotLib](https://github.com/zoziha/PlPlotLib): wrapper for PlPlot inspired by the interface of matplotlib, by zoziha. It is intended to fill the need for rapid feedback while developing numerical simulations, and does not replace more sophisticated packages such as matplotlib or even direct use of PlPlot.

[topdrawer](https://github.com/celane/topdrawer): program for scientific data plotting -- a keyword-driven interface to the SLAC Unified Graphics system, designed  specifically to generate  physics  graphs  with  minimal specifications


### Graphical User Interfaces

[Fortran Immediate-mode GUI for User interfaces, Rendering and Exploration (figure)](https://github.com/szaghi/figure): interactive windows, widgets and plots for Fortran programs: Dear ImGui and ImPlot on SDL3 and OpenGL 3, on Linux, macOS and Windows, with gfortran, nvfortran and Intel ifx, by Stefano Zaghi. Immediate mode: no widget objects, handles or callbacks; the interface is declared every frame, and its state is the program's own variables.

[fortran-motif](https://github.com/interkosmos/fortran-motif): collection of ISO C binding interfaces to X/Motif, to create graphical user interfaces for Unix in Fortran 2008, by interkosmos. The library includes selected bindings to Xlib, Xt, Xm, and the XmHTML widget to render HTML 3.2 inside a Motif widget (optional).

[ftk](https://github.com/arjenmarkus/ftk): provides a straightforward means to build graphical user-interfaces in Fortran based on Tcl/Tk, by Arjen Markus. In its current state it is proof of concept, not a full-fledged library.

[FVisualizer](https://github.com/Lor1290/FVisualizer): tool made with GTK to visualize math equations, by PoliCoding

[gtk-fortran](https://github.com/vmagnin/gtk-fortran): cross-platform library to build Graphical User Interfaces (GUI), by Vincent Magnin et al. Gtk-fortran is a partial GTK / Fortran binding 100% written in Fortran, thanks to the ISO_C_BINDING module for interoperability between C and Fortran. [gtk-fortran-extra](https://github.com/vmagnin/gtk-fortran-extra) has extra examples under an MIT license

[kwxFortran](https://github.com/KeyWorksRW/kwxFortran): language bindings for wxWidgets via kwxFFI, enabling cross-platform GUI applications that render with native controls on Windows, macOS, and Linux, by Randalphwa. In addition to interface declarations mapping directly to the kwxFFI C function exports, it provides wrappers with automatic string conversion, type safety, and sensible defaults.

[qt-fortran](https://github.com/jacobwilliams/qt-fortran): interface to Qt 6 that can build desktop GUI applications (windows, widgets, menus, dialogs and custom painting), by Jacob Williams

[xframes-fortran](https://github.com/xframes-project/xframes-fortran): interface to XFrames, a library for building GPU-accelerated, native-like desktop applications using a variety of programming languages


### Terminal User Interfaces and Colored Text

[ANSIColorCodes](https://github.com/bmuralid/ANSIColorCodes): comprehensive library for colored terminal output using ANSI escape codes, by bmuralid. This library provides easy-to-use functions for adding colors, styles, and formatting to applications.

[Fortran Terminal (fortty)](https://github.com/awvwgk/fortty): create colorful terminal applications in Fortran, by Sebastian Ehlert

[fortran-CLI](https://github.com/tkdhss111/fortran-CLI): simple command line Interface for Fortran, by Hisashi Takeda

[fortran-dialog](https://github.com/interkosmos/fortran-dialog): wrapper module by interkosmos around [dialog](https://invisible-island.net/dialog/) to create text user interfaces in Fortran 2008, similar to [pythondialog](https://pythondialog.sourceforge.io/) for Python

[fortui](https://github.com/lazy-fortran/fortui): library for creating terminal user interfaces, by Christopher Albert. It is a semantic UI framework with declarative/immediate composition over a retained incremental runtime whose design aims to realize the same application intent through native controls, custom graphics, web DOM, terminals, and headless automation while preserving platform-specific capabilities.

[fterm](https://github.com/jacobwilliams/fterm): terminal emulator library for Fortran programs, by Jacob Williams. It has
a pseudo-terminal to run a shell or another interactive program, an xterm-compatible emulator that turns the program's output into a screen of character cells, and a Qt widget that shows the screen and sends the user's keys back, built on [qt-fortran](https://github.com/jacobwilliams/qt-fortran).

[M_attr](https://github.com/urbanjost/M_attr): set terminal text attributes using ANSI escape sequences

[M_boxes](https://github.com/urbanjost/M_boxes): zero-dependency, object-oriented Text User Interface (TUI) widget framework with cross-platform POSIX and Windows 10/11 Virtual Terminal support, by urbanjost. It has polymorphic widgets, declarative ASCII/UTF-8 Form blueprints, full UTF-8 support, viewport and input scrolling, flicker-free diff rendering and ANSI capture, and mouse and resize Support.

[M_fixedform](https://github.com/urbanjost/M_fixedform): simplifies creating a TUI (Terminal User Interface) with Ncurses from Fortran, by urbanjost. It facilitates creating simple forms in terminal windows.

[M_ncurses](https://github.com/urbanjost/M_ncurses): module that allows use of the C Ncurses library for controlling and formatting terminal displays, by urbanjost


### Low-Level Graphics, OpenGL, and Rendering

[cairo-fortran](https://github.com/vmagnin/cairo-fortran): libcairo bindings for Fortran from the gtk-fortran project available as a separate fpm package, by Carlos Une

[eggx-procall-2003](https://github.com/interkosmos/eggx-procall-2003): interfaces to the free X11 graphics library EGGX/ProCALL. The EGGX/ProCALL library provides fast and simple drawing routines on Linux, Unix, and Cygwin, directly callable from C or FORTRAN 77.

[f03gl](https://github.com/dcesari/f03gl): project is derived from the pioneering work of Anthony Stone and Aleksandar Donev for creating a complete Fortran interface to the OpenGL library along with GLU and GLUT libraries using the F2003 ISO_C_BINDING intrinsic module, by dcesari

[FortGL](https://github.com/lewisfish/FortGL): 3D software rendering in pure Fortran, by lewisfish

[Fortran Intuitive Graphics (fig)](https://github.com/AnonMiraj/fig): provide intuitive graphics capabilities, by AnonMiraj. It offers basic 2D primitives such as lines, circles, ellipsis, and rectangles for creating graphical representations.

[fortran-gdlib](https://github.com/johandweber/fortran-gdlib): Fortran binding for the [GD graphics library](https://libgd.github.io/), by Johann Andreas Weber

[fortran-graphics](https://github.com/jeyemhex/fortran-graphics): graphics library written in OpenGL, by Edward Higgins

[fortran-sdl2](https://github.com/interkosmos/fortran-sdl2): collection of ISO C binding interfaces to Simple DirectMedia Layer 2.0 (SDL 2.0), for 2D and 3D game programming in Fortran, by interkosmos

[fortran-xlib](https://github.com/interkosmos/fortran-xlib): collection of ISO C binding interfaces to Xlib for Fortran 2003, by interkosmos. Currently, only a subset of Xlib is implemented. In order to work with XPM files, interfaces to libxpm are included.

[glf90w](https://github.com/gadjalin/glf90w): provides complete bindings for [GLFW](https://www.glfw.org/) version 3.4+, a multi-platform C library for OpenGL, OpenGL ES and Vulkan development on the desktop, by Gaétan J.A.M. Jalin. It is made so that users already accustomed to the C library can straightforwardly start writing equivalent Fortran code using the binding, with a few exceptions meant to better fit the Fortran programming style.

[OpenGL Mathematics For Fortran (GLMFF)](https://github.com/gadjalin/glmff): adaptation of the [glm](https://github.com/g-truc/glm) C++ mathematics library for graphics software based on the OpenGL Shading Language (GLSL) specifications, by Gaétan J.A.M. Jalin

[RayTran](https://github.com/lewisfish/RayTran): ray tracer in pure Fortran, by lewisfish


### Images and Color

[ForColormap](https://github.com/vmagnin/forcolormap): small colormap library independent of any graphical toolkit, by Vincent Magnin et al. It just converts a real value to RGB values, that can be used with any toolkit offering bitmap drawing.

[ForImage](https://github.com/gha3mi/forimage): library for working with image files ([PNM format](https://en.wikipedia.org/wiki/Netpbm)) and managing colors effectively, by Seyed Ali Ghasemi

[fortran_stb_image](https://github.com/lewisfish/fortran_stb_image): bindings by Lewis McMillan for [stb_image](https://github.com/nothings/stb) and stb_image_write, for reading, loading, and processing images

[Iterated Function Systems in Fortran (ifsif)](https://github.com/RvanB/ifsif): create and design iterated function systems, featuring additive or subtractive color mixing,
multithreaded rendering, post-processing with OpenCV, several built-in useful functions for generating fractals, and image stacking for noise reduction, by Raiden van Bronkhorst

[M_color](https://github.com/urbanjost/M_color): convert between RGB color values and other common color models, by urbanjost

[pnmio](https://github.com/JeffIrwin/pnmio): I/O routines for portable anymap image files (.pbm, .pgm, .ppm), by Jeff Irwin. Currently only output routines are provided. 


### Geometry, CAD, and Visualization Formats

[fdot](https://github.com/jacobwilliams/fdot): port of Graphviz's dot algorithm, with SVG output, by Jacob Williams. It draws directed graphs of named rounded boxes, from left to right or right to left, with cycles, self-loops, edge labels and concentrated edges.

[ForCAD](https://github.com/gha3mi/forcad): library for geometric modeling, supporting B-Spline, NURBS, Bezier, and Rational Bezier curves, surfaces, and volumes, by Seyed Ali Ghasemi

[forIGES](https://github.com/rweed/forIGES): utilities for reading and writing a subset of the [IGES](https://en.wikipedia.org/wiki/IGES) CAD file entities described in the IGES 5.3 specification, by rweed. The focus of forIGES is on geometric entities such as NURBS curves and surfaces.

[fortran-simplify](https://github.com/jaiken17/fortran-simplify): module to reduce the over-sampled resolution of a [polyline](https://en.wikipedia.org/wiki/Polygonal_chain), implementing the nth_point, radial_distance, perpendicular distance, and Reumann-Witkam algorithms, by Joshua Aiken. This process can be useful when working with data that is noisy but usable with a significantly reduced resolution.

[ForVtk](https://github.com/konokadam/ForVtk): object-oriented bindings for VTK — scientific visualization, mesh processing, and XML data I/O, by konokman

[KVS.fortran](https://github.com/vizlab-kobe/KVS.fortran): interface by Naohisa Sakamoto and Go Tamura to the [Kyoto Visualization System](https://github.com/naohisas/KVS) (KVS) for scientific simulation data sets

[vtkmofo](https://github.com/porteri/vtkmofo): VTK format using modern Fortran, by porteri


### Other

[gedatsu](https://github.com/nqomorita/gedatsu): graphs with embedded data subdivision utilities, by takumi308 and Naoki Morita
