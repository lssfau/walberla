# Changelog {#changelog}

## [7.5] - 2026-12-16

### Major Repository Refactoring

The 7.5 release of waLBerla brings a drastic and complete refactoring of the project's physical structure and build system.
This entails a number of **breaking changes** in how waLBerla is included into other projects.
These are marked below.

#### tl;dr Upgrading from 7.4 to 7.5

When moving your project to waLBerla 7.5, you will have to:
 - Upgrade your minimum CMake version to >= 4.2
 - Change all your `#include` statements for walberla headers by prepending `walberla/` to them; e.g. `#include "core/all.h"` becomes `#include "walberla/core/all.h"`
 - Update your CMake targets to link against the new umbrella library `walberla::walberla`, and remove linkage to the now-deprecated old framework targets (see below)

### Refactored Module Structure

 - **Breaking Change:** `#include` directives for waLBerla header files must now include the prefix `walberla/`; e.g. `#include "walberla/core/all.h"` instead of `#include "core/all.h"`
 - Introduce the new umbrella library `walberla::walberla` that encapsulates all primary framework modules
 - The following modules have been subsumed into `walberla::walberla`; their CMake targets are deprecated and will be removed in waLBerla 7.6:
    - `core`
    - `blockforest`
    - `boundary`
    - `communication`
    - `domain_decomposition`
    - `field`
    - `geometry`
    - `postprocessing`
    - `stencil`
    - `timeloop`
    - `vtk`
 - **Breaking Change:** The modules `mesh_common` and `mesh` have been consolidated into a single module `mesh`; `mesh_common` has been removed
 - The target `walberla::gpu` is now entirely inaccessible if waLBerla is built without GPU support (previously its headers could still be included).
 - The modules `executiontree`, `fft`, `gather` and `simd` are deprecated and slated for removal in the upcoming release 7.6. 

### Applications

 - Applications in `apps/benchmarks` and `apps/showcases` have moved to the separate [walberla-apps](https://gitos.rrze.fau.de/cs10/walberla/walberla-apps) repository
 - `apps/tools` has been removed
 - CMake options `WALBERLA_BUILD_BENCHMARKS`, `WALBERLA_BUILD_SHOWCASES` and `WALBERLA_BUILD_TOOLS` have been removed

### CMake

 - Minimum CMake version raised to 4.2
 - All globally and directory-scoped compiler settings have been removed and including waLBerla will no longer modify the compiler settings of downstream projects
 - Compiler settings are now managed on a per-target basis using the `walberla::compiler_flags` interface target, which sets compiler and linker options according to waLBerla's build configuration.
 - Remove support for the following compilers:
   - Classic Intel C++ Compiler (`icc`)
   - Cray Compiler
   - IBM C++ Compiler
   - Fujitsu LLVM Compiler
   - AppleClang
 - Add CMake installation routines to enable the installation of waLBerla's libraries

### CUDA + HIP

 - Linking against `walberla::walberla` will now set `-expt-relaxed-constexpr` for CUDA source files
 - Move the portable standard library proxy `Stdlib.hpp` from `core` to `v8` (now usable via `#include "walberla/v8/Stdlib.hpp"`)
 - Fix various errors that prevented waLBerla from compiling with ROCm 7.x and 10.x

### Documentation

 - The setup and installation guide has been rewritten to reflect the changes in the build system

## [7.4] - 2026-10-27

### Infrastructure

 - The main waLBerla repository has moved to https://gitos.rrze.fau.de/cs10/walberla/walberla. Most weblinks were updated accordingly

### CMake

 - Minimum CMake version raised to 3.28

### Code Generation

 - Minimum required Python version raised to 3.12
 - Raise pystencils & lbmpy versions to 2.1
 - Add support for `pystencils.grids.TensorField` and features from `pystencils.flow` to SweepGen (!851, !859)

## [7.3] - 2026-07-21

### CMake & C++

 - Bump minimum CMake version to 3.24 (!822)
 - Remove various custom CMake functions in favor of modern CMake best practice (!774)
 - Remove support for Windows / MSVC
 - Add support for GCC 15 and LLVM 22 compilers

### Code Generation

 - Introduce SweepGen, the new code generation library based on pystencils 2.0 (!763, !781, !779, !788, !789, !809, !827, !829, !831, !832, !837, !844)
 - Bump lbmpy dependency of legacy code generators to 1.4.1

### Framework

 - Introduce the foundations of the new, experimental `walberla::v8` core library (!815, !828, !829, !836)
 - Clear away unused and obsolete wrapper classes from `core` (!795)
 - Make most of the `stencil` module `constexpr` (!812, !814)

### LBM

 - Various improvements and bug fixes for static LBM mesh refinment (!804, !807)
 - Reintroduce support for adaptive mesh refinement with the `lbm_generated` module (!843)
 
### Documentation

 - Add a suite of example applications demonstrating waLBerla's features (!763, !801, !803, !815, !824, )
 - Add contribution and AI guidelines (!815, !822, !845)

## [7.2] - 2025-08-07

### CMake & C++

 - Bump minimum CMake version to 3.24
 - Bump minimum CUDA version to CUDA 12 (!739)
 - Bump C++ standard to C++20 and modernize the code base to use C++20 features (!736, !731, !743, !744, !750)
 - Introduce native CMake support for `HIP` and update code generators accordingly (!729)
 - Use modern CMake idioms for discovering and linking against CUDA/HIP libraries (!748)
 - Remove `GlobalState` (!730)
 - Use `FetchContent` to retrieve OpenMesh on demand (!749)
 - Introduce FetchContent fallbacks for systems without internet access (!765)
 - Refactor installation of the waLBerla Python module to latest standards (!769)

### Infrastructure

 - Completely overhaul the continuous integration and testing system (!737)
 - Introduce a brand-new logo (!764)
 - Introduce the Doxygen Awesome CSS theme (!764)

### Feature Updates

 - Refactored parallel IO interface (!742)
 - Patches for mesh refinement in 2D (!752, !753)

### Apps & Showcases

 - Add new Kelvin-Helmholtz-Instability showcase (!741)

### Bugfixes

 - Fix index-out-of-bounds errors in communication schemes with sparse stencils (!734)
 - Modernize `StreamRAII` and make GPU communication schemes safe to copy (!758)

### Removals

 - Remove the `pe` module (!719, !740)
 - Remove deployment to conda-forge (!733)


## [7.1] - 2025-04-11

### Build System

 - Bump minimum required CMake version to 3.24
 - Add support for clang-mode of the Fujitsu C++ compiler (`FCC -nclang`)
 - Remove support for PGI and NEC SXI compilers
 - Introduce qualified export targets (`walberla::<module>`) and deprecate unqualified waLBerla module targets

### Modules

#### Core

 - Add `DeviceSynchronize` timing policy which synchronizes with GPUs before time measurements

#### GPU

 - Add support for AMD HIP / ROCm
 - Add generic aliases for CUDA/HIP runtime API functions
 - Minor improvements to `UniformGpuScheme`.

#### Blockforest

 - Allow blocks to be removed during the refinement process when a user-defined criterion is fulfilled,
   for example, when blocks are entirely inside an object.

#### Field

 - Improve SIMD support, especially data alignment with SVE
 - Change default data layout from AoS (zyxf) to SoA (fzyx) in all data creation functions

#### LBM & Code Generation

 - Introduce new `lbm_generated` module providing and supporting automatically generated implementations
   of lattice Boltzmann methods on uniform and refined grids, for CPU and GPU targets
   - Integration of a new mesh refinement procedure (described in [this bachelor's thesis](https://www10.cs.fau.de/publications/theses/2021/Bachelor_HennigFrederik.pdf))
   - Adaptation of this mesh refinement procedure for GPUs
 - Add code generation for the partially saturated cells method (published: [doi:10.1177/10943420241313385](https://doi.org/10.1177/10943420241313385))
 - Stability checker now supports custom Functor as checking criterium

#### Mesa-PD

 - Refactor load balancing to remove interdependency with `pe` module

#### Python-Bindings

 - Replace `pycuda` with `cupy` for representing GPU arrays

#### VTK

 - Introduce OverlappingAMR format in VTKWriter
 - Allow one file per process (instead of one file per block) for unstructured VTKWriter


### Applications

#### Showcases

 - Add *Fluidized Bed* showcase using the PSM method
 - Add *Antidunes* showcase (published: [doi:10.1017/jfm.2023.262](https://doi.org/10.1017/jfm.2023.262))
 - Feature extensions to the *Particle Packing* showcase
 - Add FlowAroundSphere showcase, which shows complex phenomenon of the drag crisis
   (published in chapter 6 of [doi:10.25593/open-fau-1432](https://doi.org/10.25593/open-fau-1432))
 - Added Thermocapillary showcase, which shows interaction of the Allen-Cahn phasefield model
   under the influence of a temperature gradient.
   The results are published at [doi:10.1016/j.jcp.2024.113337](https://doi.org/10.1016/j.jcp.2024.113337)
   and in chapter 8 of [doi:10.25593/open-fau-1432](https://doi.org/10.25593/open-fau-1432)

#### Benchmarks

 - Add mass advection benchmarks for the free-surface LBM
 - Add *Zalesak's Rotating Disk* benchmark for the free-surface LBM
 - Add `NonUniformGridCPU` and `NonUniformGridGPU` benchmarks for new mesh refinement algorithms on GPU and CPU hardware
 - Add adapted forms of the UniformGridGPU and UniformGridCPU benchmarks using code generation.
   New results of these benchmarks in large scales are published in chapter 9 of [doi:10.25593/open-fau-1432](https://doi.org/10.25593/open-fau-1432)


### Deprecations and Removals

 - Deprecated `pe` module, slated for removal in the next release
 - Removed `gui` module


## [6.1] - 2022-07-25
### Added
- Free-surface LBM extension:
  - Add implementation
  - Add several showcases
  - Add several tests
- LBM - MESA_PD coupling:
  - Add partially saturated cells method (PSM)
  - Add fluidized bed showcase
  - Add virtual mass stabilization technique for light particles
  - Add support for more shapes, e.g., convex polyhedron
- MESA_PD:
   - Add extensive application for dense particle packing generation
- AMD - HIP support
  - Support of the ROCm Toolchain and thus AMD HIP as second GPU language
  - All CUDA related files, namespaces, folders etc are renamed to gpu.
  - Include "GPUWrapper.h" to use general GPU functions cudaMalloc -> gpuMalloc
  - WALBERLA_BUILD_WITH_HIP and WALBERLA_BUILD_WITH_GPU_SUPPORT as new CMake variables introduced

### Changed
- Update and extend phase-field LBM showcases
- Allow access to PDF centering information (for being used in generated LBM kernels)
- Adapt code generation backend to be compatible with pystencils 1.0 and lbmpy 1.0
- Required minimum dependencies:
  - C++17-compliant compiler
  - CMake 3.14
  - pybind 2.6.2
  - lbmpy 1.0
  - pystencils 1.0

### Deprecated
- GUI

## [5.1] - 2020-04-09
### Added
- Add new tutorials and showcases
- Extend MESA-PD functionalities, including several molecular dynamics models
- Fluid-particle coupling with MESA-PD: functionalities, tests, benchmark scenarios

### Changed
- Update to C++17
- Update CUDA compiler support
- Extend Clang-Tidy coverage
- Add closer integration of code generation using pystencils and lbmpy
- Python Coupling now build upon pybind11. Boost.Python is no longer supported
  - lbm module dropped from python coupling due to deprecation for a long time
  - geometry, postprocessing and timeloop dropped from python coupling due to its low usage
  - PEP8-ification of Python API. This means all keyword arguments are now in snake_case and not in CamelCase as before.

### Fixed
- Guo force model for non-SRT, may change simulation results

## [4.1] - 2019-04-19
### Added
- Galerkin coarsening for Multigrid
- LBM-PE-Coupling:
  - new coupling approach for unresolved particle interactions (discrete particle method)
  - adaptive grid refinement for coupled simulations
  - load balancing functionalities for coupled simulations
  - module description
- integrated *pystencils* and *lbmpy* code generation for kernels and pack infos
- new GPU communication, including support for GPUDirect
- load balancing functionality for the pe
- implemented IProbe communication as an alternative to two message communication for unknown size communication
- new creation helpers for BlockForest
- Minor:
   - dynamic load balancing now possible with levels ignored
   - `ExtendedBoundaryHandlingFactory` now uses `ParserUBB` instead of `UBB` so that velocity profiles can be specified as an equation in a parameter file
   - Enabled the body selection functions for PSM coupling method
   - grid_generators now allow range based for loops

### Changed
- A compiler with full C++14 support is now required
- All Boost usage has been replaced with the corresponding standard library functionality, except for Boost.Python (used for the `python_coupling` module), Boost.PropertyTree (used in `config::configToBoostPropertyTree`) and Boost.Graph (used by `math::EquationSystem`). This usually means you need to replace `boost::` with `std::` in your code and change some `#include`s.
- API changes in blockforest::PhantomBlockForest, blockforest::loadbalancing, pe::amr::weight_assignment
- API change for vtk::VTKOutput::getFilenames
- made SendBuffer memory access more high level
- PE coupling:
   - changed body mapping functions: removed most of them, added mapping-decider function, accomodated changes to test cases, added new mapping test case
   - changed pe coupling mapping functions interfaces, added new mapping functions, adapted test cases and benchmarks
   - change in lubrication correction functionality to not require the lattice model but use the dynamic viscosity directly
- PE:
   - rebased Union on BodyStorage
   - `pe::Union`, `boundary::BoundaryHandling` and `boundary::BoundaryHandlingCollection` are now variadic templates instead of taking a tuple of bodies/boundaries/handlers. This means that you need to replace `std::tuple<A,B>` with `A,B` in these cases.
   - using smart pointers for all memory management
   - made setMass protected
   - extended DEM collision model with dt
   - pe::createBlockForest changed to support a variable number of processes
   - changed BodyStatistics to use shared_ptr instead of reference

### Removed
- Remove dependency resolution from Singleton
- from PE
   - Node
   - PtrVector
   - contacts from RigidBody
   - attached bodies
   - attachables

### Fixed
- Fix implict/explict naming in pe::cr

### Deprecated
- all dynamic level-wise balance functions (use the more general ones, without "level-wise")
