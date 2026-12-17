@page example-DoubleShearLayer Fully Periodic Double Shear Layer

\viewOnGitlab{apps/examples/DoubleShearLayer}

\tableofcontents

Inspired by \cite Jonnalagadda2021.


## Domain Setup and Initial State

The double shear-layer problem runs on a (pseudo-)two-dimensional fully
periodic domain of $N \times N$ cells.
The physical domain size is normalized to the unit square ($[0, 1]^2$),
such that the cell spacing in x- and y-direction is $h = \frac{1}{N}$.

The density and velocity fields are initialized to the following state,
depending to the initial velocity magnitude $u_0$, shear layer width $\kappa$
and vertical perturbation $\delta$:

\begin{align}
    \rho(x, y) &= 1 \\\\
    u_x (x, y) &= \begin{cases}
        u_0 \tanh{ \left( \kappa (y - \frac{1}{4}) \right) } & \text{if } y \le \frac{1}{2} \\\\
        u_0 \tanh{ \left( \kappa (\frac{3}{4} - y) \right) } & \text{if } y > \frac{1}{2}
    \end{cases} \\\\
    u_y (x, y) &= \delta u_0 \sin{
        \left( 2 \pi \left( x + \frac{1}{4} \right) \right)
    }
\end{align}

This example showcases a portable parallel simulation app built with waLBerla V8, solving the transient
evolution from the above initial conditions.

## Code Generation

The numerical kernels for the double shear-layer application are generated
by the script DoubleShearLayerSweeps.py.

### Preamble

\dontinclude DoubleShearLayer/DoubleShearLayerSweeps.py

The preamble of the scripts imports all required functions and classes
from the pycodegen packages and SweepGen:

\skip import
\until from sweepgen.symbolic import cell

Next, we open the code generation manager, enable the `walberla::v8` field classes, and set the namespace:

\skip with SourceFileGenerator
\until .namespace(

### Numerical Kernels

The application will comprise three numerical components:
 - The lattice Boltzmann bulk dynamics, including PDF initialization
   and the stream-collide-sweep;
 - Setup of the initial state of the density and velocity fields;
 - Computation of the vorticity from the velocity field during post-processing.

#### LBM Bulk Dynamics

We start by defining the lattice Boltzmann method using lbmpy.
We create the stencil (`D3Q19`); an instance of `lbmpy.Lattice` for our LBM populations,
and two fields for storing fluid density and velocity.
We then configure the lattice Boltzmann method via `LBMConfig`.

Three sweeps are generated for the LBM bulk dynamics:
 - The `StreamCollide` sweep is created from the `Collide` flowgraph, which in turn
   gets constructed from the lattice `f` and the LBM config object.
   We incorporate the streaming step into the sweep by instructing `collide_sweep`
   to perform timestep advancement on the lattice via `.advance_lattice(f)`.
 - The `SetEquilibrium` and `ExportMacroscopics` sweeps are used to respectively initialize the lattice
   to equilibrium state from, and write out density and velocity to the given fields.

\skip stencil =
\until sfg.generate(export_macros)

#### Initial State

We encode the equations defining the initial state listed at the beginning of this page using SymPy and
[pystencils.flow](https://cs10.gp.rrze.fau.de/pycodegen/pystencils/user_manual/flowgraphs.html),
and produce an initialization sweep from them:

\skip @sg.flow.generate_sweep(sfg)
\until end initial state

#### Finite Differences for Vorticity

Finally, we set up a sweep computing the 2D vorticity from the velocity field
using finite differences:

\skip Compute Vorticity
\until end vorticity


## Application Frame

The C++ simulation application is implemented in DoubleShearLayer.cpp.

### Preamble

The application code begins with the inclusion of all required header files,
and namespace declarations:

\dontinclude[strip] DoubleShearLayer/DoubleShearLayer.cpp
\skip #include
\until namespace

Next, we define a few type aliases.
We automatically select the memory tag from the build configuration;
We set up field types for the scalar and vector fields,
as well as the LBM Stencil and lattice type.
These must match the stencil used in the code generator script (see above)
in both dimensionality and size of the velocity set.

\skip begin aliases
\until end aliases

### Domain and Fields Setup

Next comes the primary workhorse: The `run` method.
It starts off by taking the C command line arguments and forwarding them
to the waLBerla environment singleton.
Then, options controlling the domain setup are read from the parameter file
and the simulation domain is initialized.

\skip void run
\until end domain setup

We then add the required fields to the domain:

\skip begin fields
\until end fields

### Parameters and Initial State

It is now time to set up the simulation's initial state,
according to parameters provided by the user.
These are the Reynolds number, the shear layer width and vertical perturbation,
and the initial flow velocity.
We read them from the parameter file and use them to set up
and object of the initial-state sweep we generated [above](#initial-state).
We also set up the PDF initialization sweep from the [LB bulk prefab](#lbm-bulk-dynamics).
Then, we run both sweeps on all blocks of our simulation domain
to prepare the fields:

\skip simParams =
\until end initial state

### Simulation Loop

The main simulation loop comprises three parts:
The LB stream-collide sweep,
the vorticity computation,
and the ghost layer synchronization.
We set up the [generated stream-collide sweep](#lbm-bulk-dynamics)
after computing the relaxation rate from the Reynolds number:

\skip Compute relaxation rate
\until end LBM setup

Next, we prepare the communication scheme for ghost layer exchange.
We register a synchronization routine for the LBM lattice that communicates
only the minimal set of populations, which are those streaming across block boundaries.
We also register a ghost-layer synchronizer for the velocity field.
This is required by the finite-difference scheme of the vorticity sweep.

\skip begin halo exchange
\until end halo exchange

Finally, we prepare the timeloop and register both sweeps and the communication scheme.
Also, a time logger is created to print updates on the estimated runtime during the simulation:

\skip numTimesteps
\until addFuncAfterTimeStep(logger)

### VTK Output for Visualization

One last thing remains to be done before we can run the simulation:
We need to export its results in the VTK format
for later visualization using ParaView.
If VTK is enabled,
we create the VTK output object;
and register output functions for the density, velocity, and vorticity fields with it;
and add it to the time loop:

\skip outputParams
\until end vtk output

### Invoke the Timeloop

Lastly, the timeloop is invoked and the `run`-function ends:

\skip loop.run
\until namespace DoubleShearLayer

Of course, the entire application must also have a `main` function,
which is placed at the bottom of the file and invokes `run`:

\skip main
\until end file

## CMake Target Definition

\dontinclude DoubleShearLayer/CMakeLists.txt

To build the app, we need to register it with CMake.
In the beginning of our `CMakeLists.txt`, we first make sure to link
any parameter files to the build directory:

\until link_files

We add an executable and register the application frame as a source file.
For portability between CPU and GPU, we use `walberla_set_gpu_language` to set
the correct GPU compilation language for our source files.

\skip add_executable
\until walberla_set_gpu_language

Then, we register the code generation script such that its output files
will be linked against the application.
We set the `AUTO_LANGUAGE` option such that the code generator selects the correct
output language for the current GPU target:

\skip generate_sources
\until )

Finally, we need to link the app against waLBerla's runtime libraries:

\skip link_libraries
\until )

## Build and Run the App

### Compilation

If not already done, generate the waLBerla build system with the V8 Core and SweepGen enabled
by running this command in the waLBerla project root:

```bash
cmake -S . -B build -DWALBERLA_ENABLE_V8CORE=ON -DWALBERLA_ENABLE_SWEEPGEN=ON
```

Depending on your hardware, you may optionally enable OpenMP, CUDA or HIP for parallelization.

Navigate to `build/apps/examples/DoubleShearLayer` and build the app:

```bash
cd build/apps/examples/DoubleShearLayer
make -j
```

### Parametrization and Execution

We use the following pre-defined parameter file (`DoubleShearLayer.prm`) to run the simulation:

\include DoubleShearLayer/DoubleShearLayer.prm

Start the simulation by calling `./DoubleShearLayer DoubleShearLayer.prm`.
Depending on your hardware, the simulation run can take several minutes.
To review the results, open the file `vtk_out/vtk.pvd` in ParaView
and investigate the velocity and vorticity arrays.
Vorticity, when viewed from above, should look like this:

![Plot of the Vorticity after 7000 time steps](VorticityPlot.png)
