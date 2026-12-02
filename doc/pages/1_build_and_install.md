# Build and Installation Instructions {#build-and-install}

## Prerequisites

To build waLBerla, you are going to need at least:

-  A recent C++20 compiler
-  CMake >= \walberlaCMakeMinVersion
-  An MPI library implementing the MPI standard \walberlaMPIMinVersion or later for distributed-memory parallel computing

Various submodules and features of waLBerla have additional dependencies.
These are listed [below](#features-and-build-settings).

> [!note]
> Many HPC clusters offer only outdated versions of CMake through their module system.
> In this case you might download a binary distribution of CMake from [cmake.org](https://cmake.org/download/)
> or install the latest version of CMake via `pip`.

## Get waLBerla's Source Code {#get-sources}

### Clone the Repository

To work with the latest development revision of waLBerla,
clone the [Git repository](https://gitos.rrze.fau.de/cs10/walberla/walberla):

```bash
git clone https://gitos.rrze.fau.de/cs10/walberla/walberla.git
```

Optionally use `-b <ref-name>` to check out a specific branch or tag.

### Download a Release Distribution

To build a specific released version of waLBerla, download and extract source archive from our
[GitLab Releases Page](https://gitos.rrze.fau.de/cs10/walberla/walberla/-/releases),
e.g. using the following snippet:

<div class="tex2jax_ignore">
```bash
WALBERLA_VERSION=7.4 # Set version
curl https://gitos.rrze.fau.de/cs10/walberla/walberla/-/archive/v${WALBERLA_VERSION}/walberla-v${WALBERLA_VERSION}.tar.gz | tar -xzf -
```
</div>

## Build Example Apps

The waLBerla repository contains a number of examples to help you get started with its code base.
To build the example apps first [clone or download](#get-sources) a revision of waLBerla.
Then navigate to waLBerla's root directory and call CMake to generate the build system:

```CMake
cmake -S . -B build
```

Now navigate to `build/apps/examples`. Here you can either build all available example apps
or navigate to a subfolder to build specific apps:

```CMake
cd build/apps/examples
make -j  # to build all apps

cd DoubleShearLayer
make -j  # to build only the DoubleShearLayer app
```

Many apps require optional features of waLBerla to be built.
Please refer to \ref features-and-build-settings for a description of waLBerla's various options.

## Install waLBerla

Follow these instructions to build and install waLBerla to your system,
and to include the installated library in your CMake projects.

### Manually from Source

[Clone or download](#get-sources) the waLBerla source code and navigate to the source directory.
There, open the file `install-config.json` to configure your installation.
Refer to \ref features-and-build-settings for explanations of the various options.

Set your desired installation location by either changing `CMAKE_INSTALL_PREFIX` in `install-config.json`,
or by setting `export INSTALL_PREFIX=<your-prefix-path>` on the command line.

Finally run the CMake installation workflow via the following command:

```bash
cmake --workflow --preset install
```

This will build waLBerla according to the configuration set in `install-config.json` and install it to the specified location.

### Discover the Installed Library from CMake

To use an installed version of waLBerla in your CMake project, simply add `find_package( walberla )` to your `CMakeLists.txt`.

> [!note]
> You might need to set `CMAKE_INSTALL_PREFIX` to point to your installation's root path.

You can request specific submodules of waLBerla via the `COMPONENTS` keyword:

```CMake
find_package( walberla COMPONENTS gpu sweepgen )
```

The following components are available:

 - `gpu` for the `walberla::gpu` module (default: on if GPU module is installed)
 - `codegen` for the legacy code generation system (default: off)
 - `v8` for the `walberla::v8` module (default: on if V8 is installed)
 - `sweepgen` for the SweepGen metaprogramming system (default: off)

## Include waLBerla as a subproject

A viable alternative to installing waLBerla and discovering it via `find_package` is to include
its source tree directly into your CMake project.
This way waLBerla will be built alongside your project, and you will have more direct control over
its build settings and options.

### As a Git Submodule  {#git-submodule}

To include waLBerla as a submodule, run the following commands inside your project folder:

```bash
git submodule add https://gitos.rrze.fau.de/cs10/walberla/walberla.git
git submodule update --init
```

After waLBerla has been downloaded, `git commit` the submodule.
Then include waLBerla into your CMake project using `add_subdirectory( walberla )`.

### Via FetchContent  {#fetchcontent}

To include waLBerla into your CMake project using `FetchContent`, add the following lines to your `CMakeLists.txt`:

```CMake
include(FetchContent)

FetchContent_Declare(
    walberla
    GIT_REPOSITORY https://gitos.rrze.fau.de/cs10/walberla/walberla.git
    GIT_TAG <commit-hash / branch name / tag>
)

FetchContent_MakeAvailable(walberla)
```

Use the `GIT_TAG` option to specify the exact Git revision to include.

### Specifying Build Settings

How to manage waLBerla's CMake options when including it as a subproject depends on whether or not a
certain option is allowed to change in the context of your project, or if its value should be fixed.
In the former case, set the option through `-D` CMake command line arguments or in a CMake preset.
In the latter case, override the option's value by using the `option` command *before* including waLBerla;
e.g. to always enable OpenMP:

```CMake
option( WALBERLA_BUILD_WITH_OPENMP "" ON )

# ...

add_subdirectory( walberla )
```

### Using waLBerla's compiler flags {#consumer-compiler-flags}

waLBerla compiles its own targets with its compiler flags, including warning flags and optimization options.
These flags do not go to your targets when your targets link waLBerla.
Thus, your own settings for warnings and optimization stay in effect.

To build your downstream applications with the same compiler settings as waLBerla,
link your targets to `walberla::compiler_flags`:

```CMake
target_link_libraries( my_app PRIVATE walberla::walberla walberla::compiler_flags )
```


## Features and Build Settings {#features-and-build-settings}

Build settings are communicated to waLBerla's build system mostly through CMake options (cache variables),
while some may be set as environment variables.
You can set both on the command line:
```
<ENV_VAR>=<VALUE> ... cmake -S . -B build -D<CACHE_VAR>=<VALUE> ...
```
or in a [CMake Preset](https://cmake.org/cmake/help/latest/manual/cmake-presets.7.html) (recommended).

### C++ Compiler

To build waLBerla with a different set of C/C++ compilers, set the `CC` and `CXX` environment variables
before generating the build system. You should set both of them to the C and C++ frontends of the same compiler toolchain.
WaLBerla is continuously tested with the following compilers:

 - GCC (`gcc`/`g++`) >= \walberlaGNUMinVersion
 - Clang (`clang`/`clang++`) >= \walberlaClangMinVersion
 - Intel OneAPI (`icx`/`icpx`) >= \walberlaIntelLLVMMinVersion

### Build Type and Optimizations

 - **CMake Options:** 
    - `CMAKE_BUILD_TYPE` (default: `Release`)
    - `WALBERLA_OPTIMIZE_FOR_LOCALHOST` (default: `OFF`)
    - `WALBERLA_BUILD_WITH_FASTMATH` (default: `OFF`)

Setting `CMAKE_BUILD_TYPE=Debug` enables assertions and debug symbols and disables compiler optimizations.
Setting `CMAKE_BUILD_TYPE=Release` will enable optimization level `-O3` (or equivalent) and disable debug features.

Set `WALBERLA_OPTIMIZE_FOR_LOCALHOST=ON` to add `-march=native` (or equivalent) to the C++ compiler's arguments
in order to optimize for the current machine's CPU.
When cross-compiling for another CPU instead inject the desired architecture and optimization flags
via the `CFLAGS` and `CXXFLAGS` environment variables.

Set `WALBERLA_BUILD_WITH_FASTMATH=ON` to enable unsafe floating-point optimizations for waLBerla's targets (`-ffast-math` in GCC/Clang).

> [!note]
> The Intel OneAPI compiler usually performs unsafe FP optimizations by default; waLBerla's default setting `WALBERLA_BUILD_WITH_FASTMATH=OFF` disables these.

### MPI

 - **CMake Option:** `WALBERLA_BUILD_WITH_MPI` (default: `ON`)
 - *Requires:* A standard-compliant implementation of MPI >= \walberlaMPIMinVersion

### OpenMP

 - **CMake Option:** `WALBERLA_BUILD_WITH_OPENMP` (default: `OFF`)
 - *Requires:* A standard-compliant implementation of OpenMP >= 5.0

Enable OpenMP to parallelize waLBerla's CPU kernels.

### CUDA

 - **CMake Option:** `WALBERLA_BUILD_WITH_CUDA` (default: `OFF`)
 - *Requires:* Nvidia CUDA Compiler and SDK >= \walberlaCUDAMinVersion

Enable CUDA to accelerate waLBerla simulations on Nvidia GPUs.

### HIP

 - **CMake Option:** `WALBERLA_BUILD_WITH_HIP` (default: `OFF`)
 - *Requires:* ROCm HIP Compiler and SDK >= \walberlaHIPMinVersion

Enable HIP to accelerate waLBerla simulations on AMD GPUs.

### Mesh Processing via OpenMesh

 - **CMake Option:** `WALBERLA_BUILD_WITH_OPENMESH` (default: `OFF`)
 - *Requires:* [OpenMesh](https://www.graphics.rwth-aachen.de/software/openmesh)

WaLBerla's `mesh` module couples to [OpenMesh](https://www.graphics.rwth-aachen.de/software/openmesh/download)
to import and handle surface meshes of geometric objects.
If no installation of OpenMesh is found waLBerla will automatically pull and build OpenMesh using FetchContent.

### Load Balancing via ParMetis

 - **CMake Options:** `WALBERLA_BUILD_WITH_METIS`, `WALBERLA_BUILD_WITH_PARMETIS` (default: `OFF`)
 - *Requires:* [Metis](https://github.com/KarypisLab/METIS), [ParMetis](https://github.com/KarypisLab/ParMETIS)

Enable ParMetis support to benefit from dynamic load-balancing via graph partitioning.

> [!note]
> Setting `WALBERLA_BUILD_WITH_PARMETIS=ON` automatically activates `WALBERLA_BUILD_WITH_METIS`.
> Enabling Metis without ParMetis only makes sense when you are building without MPI support.

> [!important]
> To link against waLBerla, (Par)Metis need to be built with 64-bit integers and floats enabled
> (see [Metis Build Configuration Options](https://github.com/KarypisLab/METIS?tab=readme-ov-file#common-configuration-options-are)).

### Python Coupling

 - **CMake Option:** `WALBERLA_BUILD_WITH_PYTHON` (default: `OFF`)
 - *Requires:* Python >= \walberlaPythonMinVersion with development headers; [pybind11](https://pybind11.readthedocs.io/)

The `waLBerla::python_coupling` library couples to Python in two ways:
 - By exporting parts of waLBerla's API as a Python library
 - By embedding the Python interpreter to run Python code as part of a simulation application

Python coupling relies on the bindings library `pybind11`.
If no compatible installation of `pybind11` is found waLBerla will automatically pull `pybind11` via FetchContent.

### Code Generation (Legacy)

 - **CMake Option:** `WALBERLA_BUILD_WITH_CODEGEN` (default: `OFF`)
 - *Requires:* Python >= \walberlaPythonMinVersion; [lbmpy](https://pycodegen.walberla.net/docs/lbmpy/1.4/) 1.4, [jinja2](https://pypi.org/project/Jinja2/)

To enable waLBerla's legacy code generation system, you must first install the required packages into a virtual Python environment:

```bash
# Variant 1: Python Venv
python -m venv .venv
source .venv/bin/activate

# Variant 2: Conda
conda create -p ./conda-envs -n waLBerla-codegen python=3.12 pip
conda activate ./conda-envs/waLBerla-codegen

# Install packages
pip install lbmpy~=1.4 jinja2
```

Keep the environment active while configuring the build system for CMake to select the correct Python interpreter.
To point CMake at the Python environment without it being activated
set the `Python_ROOT_DIR` CMake variable to the root directory of your environment.

### V8 Core Library

 - **CMake Option:** `WALBERLA_ENABLE_V8CORE` (default: `OFF`)

The `walberla::v8` module is the new experimental core library for the waLBerla framework.

### SweepGen

 - **CMake Option:** `WALBERLA_ENABLE_SWEEPGEN` (default: `OFF`)
 - *Requires:* Python >= \walberlaPythonMinVersion

SweepGen is the novel code generation system for numerical kernels in waLBerla.
When enabling SweepGen waLBerla's build system will automatically create a virtual Python
environment inside the project build tree and there install the required Python packages.
