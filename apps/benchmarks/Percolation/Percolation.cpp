//======================================================================================================================
//
//  This file is part of waLBerla. waLBerla is free software: you can
//  redistribute it and/or modify it under the terms of the GNU General Public
//  License as published by the Free Software Foundation, either version 3 of
//  the License, or (at your option) any later version.
//
//  waLBerla is distributed in the hope that it will be useful, but WITHOUT
//  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
//  for more details.
//
//  You should have received a copy of the GNU General Public License along
//  with waLBerla (see COPYING.txt). If not, see <http://www.gnu.org/licenses/>.
//
//! \file Percolation.cpp
//! \ingroup lbm_mesapd_coupling
//! \author Samuel Kemmler <samuel.kemmler@fau.de>
//
//======================================================================================================================

#include "walberla/blockforest/Initialization.h"
#include "walberla/blockforest/communication/UniformBufferedScheme.h"

#include "walberla/core/DataTypes.h"
#include "walberla/core/Environment.h"
#include "walberla/core/grid_generator/SCIterator.h"
#include "walberla/core/logging/all.h"
#include "walberla/core/timing/RemainingTimeLogger.h"

#include "walberla/field/vtk/all.h"

#include "walberla/geometry/InitBoundaryHandling.h"

#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
#   include "walberla/gpu/DeviceSelectMPI.h"
#   include "walberla/gpu/communication/UniformGPUScheme.h"
#endif

#include "walberla/lbm/PerformanceLogger.h"
#include "walberla/lbm/vtk/all.h"

#include "walberla/lbm_generated/communication/UniformGeneratedPdfPackInfo.h"
#include "walberla/lbm_generated/field/AddToStorage.h"
#include "walberla/lbm_generated/field/PdfField.h"
#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
#   include "walberla/lbm_generated/gpu/AddToStorage.h"
#   include "walberla/lbm_generated/gpu/GPUPdfField.h"
#   include "walberla/lbm_generated/gpu/UniformGeneratedGPUPdfPackInfo.h"
#endif

#include "walberla/lbm_mesapd_coupling/DataTypesCodegen.h"
#include "walberla/lbm_mesapd_coupling/partially_saturated_cells_method/codegen/PSMSweepCollection.h"
#include "walberla/lbm_mesapd_coupling/utility/ParticleSelector.h"

#include "mesa_pd/data/DataTypes.h"
#include "mesa_pd/data/ParticleAccessorWithShape.h"
#include "mesa_pd/data/ParticleStorage.h"
#include "mesa_pd/data/ShapeStorage.h"
#include "mesa_pd/data/shape/Sphere.h"
#include "mesa_pd/domain/BlockForestDomain.h"
#include "mesa_pd/mpi/SyncNextNeighbors.h"
#include "mesa_pd/vtk/ParticleVtkOutput.h"

#include "walberla/sqlite/SQLite.h"

#include "walberla/vtk/all.h"

#include "LBM_InfoHeader.h"
#include "PSMSweep.h"

namespace percolation
{

///////////
// USING //
///////////

using namespace walberla;
using namespace lbm_mesapd_coupling::psm::gpu;

using flag_t      = walberla::uint8_t;
using FlagField_T = FlagField< flag_t >;

using StorageSpecification_T = lbm::LBMStorageSpecification;
using PdfField_T             = lbm_generated::PdfField< StorageSpecification_T >;
#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
using GPUPdfField_T = lbm_generated::GPUPdfField< StorageSpecification_T >;
#endif
using BoundaryCollection_T   = lbm::LBMBoundaryCollection< FlagField_T >;
using SweepCollection_T      = lbm::LBMSweepCollection;

///////////
// FLAGS //
///////////

const FlagUID Fluid_Flag("Fluid");

//////////
// MAIN //
//////////

//*******************************************************************************************************************
/*!\brief Benchmark of a percolation setup
 *
 * This code can be used as a percolation (useParticles=true) or as a channel flow (useParticles=false) benchmark.
 * A constant inflow from west is applied and a pressure boundary condition is set at the east.
 * For the percolation, mono-sized fixed spherical particles are generated on a structured grid with an offset for
 * every second particle layer in flow direction to avoid channels in flow direction. The flow is described by Darcy's
 * law. For the channel flow, the flow is described by the Hagen–Poiseuille equation.
 *
 * The domain is either periodic or bounded by (no slip) walls in the vertical directions (y and z).
 *
 * For the percolation, the PSM is used in combination with a two-way coupling, but no particle dynamics.
 * For the channel flow, only the LBM is used.
 *
 * The parameters can be changed via the input file.
 *
 */
//*******************************************************************************************************************
int main(int argc, char** argv)
{
   Environment env(argc, argv);
   auto cfgFile = env.config();
   if (!cfgFile) { WALBERLA_ABORT("Usage: " << argv[0] << " path-to-configuration-file \n"); }

#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
   gpu::selectDeviceBasedOnMpiRank();
#endif

   WALBERLA_LOG_INFO_ON_ROOT("waLBerla revision: " << std::string(WALBERLA_GIT_SHA1).substr(0, 8));
   WALBERLA_LOG_INFO_ON_ROOT("compiler flags: " << std::string(WALBERLA_COMPILER_FLAGS));
   WALBERLA_LOG_INFO_ON_ROOT("build machine: " << std::string(WALBERLA_BUILD_MACHINE));
   WALBERLA_LOG_INFO_ON_ROOT(*cfgFile);

   // Read config file
   Config::BlockHandle numericalSetup = cfgFile->getBlock("NumericalSetup");
   const uint_t numXBlocks            = numericalSetup.getParameter< uint_t >("numXBlocks");
   const uint_t numYBlocks            = numericalSetup.getParameter< uint_t >("numYBlocks");
   const uint_t numZBlocks            = numericalSetup.getParameter< uint_t >("numZBlocks");
   WALBERLA_CHECK_EQUAL(numXBlocks * numYBlocks * numZBlocks, uint_t(MPIManager::instance()->numProcesses()),
                        "When using GPUs, the number of blocks ("
                           << numXBlocks * numYBlocks * numZBlocks << ") has to match the number of MPI processes ("
                           << uint_t(MPIManager::instance()->numProcesses()) << ")");
   const bool periodicInY                 = numericalSetup.getParameter< bool >("periodicInY");
   const bool periodicInZ                 = numericalSetup.getParameter< bool >("periodicInZ");
   const uint_t numXCellsPerBlock         = numericalSetup.getParameter< uint_t >("numXCellsPerBlock");
   const uint_t numYCellsPerBlock         = numericalSetup.getParameter< uint_t >("numYCellsPerBlock");
   const uint_t numZCellsPerBlock         = numericalSetup.getParameter< uint_t >("numZCellsPerBlock");
   const bool sendDirectlyFromGPU         = numericalSetup.getParameter< bool >("sendDirectlyFromGPU");
   const bool useCommunicationHiding      = numericalSetup.getParameter< bool >("useCommunicationHiding");
   const bool syncBarriers                = numericalSetup.getParameter< bool >("syncBarriers");
   const Vector3< uint_t > frameWidth     = numericalSetup.getParameter< Vector3< uint_t > >("frameWidth");
   const uint_t timeSteps                 = numericalSetup.getParameter< uint_t >("timeSteps");
   const bool useParticles                = numericalSetup.getParameter< bool >("useParticles");
   const real_t particleDiameter          = numericalSetup.getParameter< real_t >("particleDiameter");
   const real_t particleGenerationSpacing = numericalSetup.getParameter< real_t >("particleGenerationSpacing");
   const Vector3< real_t > generationDomainFraction =
      numericalSetup.getParameter< Vector3< real_t > >("generationDomainFraction");
   const Vector3< real_t > generationDomainOffset =
      numericalSetup.getParameter< Vector3< real_t > >("generationDomainOffset");
   const Vector3< uint_t > generationPointOfReferenceOffset =
      numericalSetup.getParameter< Vector3< uint_t > >("generationPointOfReferenceOffset");
   const bool useParticleOffset = numericalSetup.getParameter< bool >("useParticleOffset");
   const Vector3< uint_t > particleSubBlockSize =
      numericalSetup.getParameter< Vector3< uint_t > >("particleSubBlockSize");
   const real_t uInflow        = numericalSetup.getParameter< real_t >("uInflow");
   const real_t relaxationRate = numericalSetup.getParameter< real_t >("relaxationRate");
   if ((periodicInY && numYBlocks == 1) || (periodicInZ && numZBlocks == 1))
   {
      WALBERLA_LOG_WARNING_ON_ROOT("Using only 1 block in periodic dimensions can lead to unexpected behavior.")
   }
   const real_t viscosity = lbm::collision_model::viscosityFromOmega(relaxationRate);
   WALBERLA_LOG_DEVEL_VAR_ON_ROOT(viscosity)

   Config::BlockHandle outputSetup      = cfgFile->getBlock("Output");
   const uint_t vtkSpacing              = outputSetup.getParameter< uint_t >("vtkSpacing");
   const std::string vtkFolder          = outputSetup.getParameter< std::string >("vtkFolder");
   const uint_t performanceLogFrequency = outputSetup.getParameter< uint_t >("performanceLogFrequency");

   ///////////////////////////
   // BLOCK STRUCTURE SETUP //
   ///////////////////////////

   const bool periodicInX                     = false;
   shared_ptr< StructuredBlockForest > blocks = blockforest::createUniformBlockGrid(
      numXBlocks, numYBlocks, numZBlocks, numXCellsPerBlock, numYCellsPerBlock, numZCellsPerBlock, 1_r, uint_t{0},
      false, false, periodicInX, periodicInY, periodicInZ, // periodicity
      false);

   auto simulationDomain = blocks->getDomain();

   ////////////
   // MesaPD //
   ////////////

   auto rpdDomain = std::make_shared< mesa_pd::domain::BlockForestDomain >(blocks->getBlockForestPointer());

   // Init data structures
   auto ps                  = walberla::make_shared< mesa_pd::data::ParticleStorage >(1);
   auto ss                  = walberla::make_shared< mesa_pd::data::ShapeStorage >();
   using ParticleAccessor_T = mesa_pd::data::ParticleAccessorWithShape;
   auto accessor            = walberla::make_shared< ParticleAccessor_T >(ps, ss);
   auto sphereShape         = ss->create< mesa_pd::data::Sphere >(particleDiameter * 0.5_r);

   // Create spheres
   if (useParticles && particleGenerationSpacing > 0_r)
   {
      // Ensure that generation domain is computed correctly
      WALBERLA_CHECK_FLOAT_EQUAL(simulationDomain.xMin(), 0_r);
      WALBERLA_CHECK_FLOAT_EQUAL(simulationDomain.yMin(), 0_r);
      WALBERLA_CHECK_FLOAT_EQUAL(simulationDomain.zMin(), 0_r);

      auto generationDomain = math::AABB::createFromMinMaxCorner(
         math::Vector3< real_t >(simulationDomain.xMax() * (1_r - generationDomainFraction[0]) / 2_r,
                                 simulationDomain.yMax() * (1_r - generationDomainFraction[1]) / 2_r,
                                 simulationDomain.zMax() * (1_r - generationDomainFraction[2]) / 2_r) +
            generationDomainOffset,
         math::Vector3< real_t >(simulationDomain.xMax() * (1_r + generationDomainFraction[0]) / 2_r,
                                 simulationDomain.yMax() * (1_r + generationDomainFraction[1]) / 2_r,
                                 simulationDomain.zMax() * (1_r + generationDomainFraction[2]) / 2_r) +
            generationDomainOffset);
      real_t particleOffset = particleGenerationSpacing / 2_r;
      for (auto pt :
           grid_generator::SCGrid(generationDomain, generationDomain.center() + generationPointOfReferenceOffset,
                                  particleGenerationSpacing))
      {
         // Offset every second particle layer in flow direction to avoid channels in flow direction
         if (useParticleOffset &&
             uint_t(round(math::abs(generationDomain.center()[0] - pt[0]) / (particleGenerationSpacing))) % uint_t{2} !=
                uint_t{0})
         {
            pt = pt + Vector3(0_r, particleOffset, particleOffset);
         }
         if (rpdDomain->isContainedInProcessSubdomain(uint_c(mpi::MPIManager::instance()->rank()), pt))
         {
            mesa_pd::data::Particle&& p = *ps->create();
            p.setPosition(pt);
            p.setInteractionRadius(particleDiameter * 0.5_r);
            p.setOwner(mpi::MPIManager::instance()->rank());
            p.setShapeID(sphereShape);
            p.setType(0);
         }
      }
   }

   ///////////////////////
   // ADD DATA TO BLOCKS //
   ////////////////////////

   // Setting initial PDFs to nan helps to detect bugs in the initialization/BC handling
   // Depending on WALBERLA_BUILD_WITH_GPU_SUPPORT, pdfFieldCPUGPUID is either a CPU or a CPU field
   const StorageSpecification_T StorageSpec = StorageSpecification_T();
#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
   BlockDataID pdfFieldID = lbm_generated::addPdfFieldToStorage(blocks, "pdf field (fzyx)", StorageSpec, 1);
   BlockDataID BFieldID   = field::addToStorage< BField_T >(blocks, "B field");
   BlockDataID pdfFieldCPUGPUID =
      lbm_generated::addGPUPdfFieldToStorage< PdfField_T >(blocks, pdfFieldID, StorageSpec, "pdf field GPU");
   BlockDataID densityFieldGPUID =
      walberla::gpu::addGPUFieldToStorage< walberla::gpu::GPUField< real_t > >(blocks, "density field GPU", uint_t{1});
   BlockDataID velFieldGPUID =
      walberla::gpu::addGPUFieldToStorage< walberla::gpu::GPUField< real_t > >(blocks, "velocity field GPU", uint_t{3});
#else
   BlockDataID pdfFieldCPUGPUID = lbm_generated::addPdfFieldToStorage(blocks, "pdf field (fzyx)", StorageSpec, 1);
#endif
   BlockDataID densityFieldID = field::addToStorage< DensityField_T >(blocks, "density field", 0_r, field::fzyx);
   BlockDataID velFieldID  = field::addToStorage< VelocityField_T >(blocks, "velocity field", 0_r, field::fzyx);
   BlockDataID flagFieldID = field::addFlagFieldToStorage< FlagField_T >(blocks, "flag field");

   // Synchronize particles between the blocks for the correct mapping of ghost particles
   mesa_pd::mpi::SyncNextNeighbors syncNextNeighborFunc;
   syncNextNeighborFunc(*ps, *rpdDomain);

   // Assemble boundary block string
   std::string boundariesBlockString = " Boundaries"
                                       "{"
                                       "Border { direction W;    walldistance -1;  flag UBB; }"
                                       "Border { direction E;    walldistance -1;  flag FixedDensity; }";

   if (!periodicInY)
   {
      boundariesBlockString += "Border { direction S;    walldistance -1;  flag NoSlip; }"
                               "Border { direction N;    walldistance -1;  flag NoSlip; }";
   }

   if (!periodicInZ)
   {
      boundariesBlockString += "Border { direction T;    walldistance -1;  flag NoSlip; }"
                               "Border { direction B;    walldistance -1;  flag NoSlip; }";
   }

   boundariesBlockString += "}";
   WALBERLA_ROOT_SECTION()
   {
      std::ofstream boundariesFile("boundaries.prm");
      boundariesFile << boundariesBlockString;
      boundariesFile.close();
   }
   WALBERLA_MPI_BARRIER()

   auto boundariesCfgFile = Config();
   boundariesCfgFile.readParameterFile("boundaries.prm");
   auto boundariesConfig = boundariesCfgFile.getBlock("Boundaries");
   geometry::initBoundaryHandling< FlagField_T >(*blocks, flagFieldID, boundariesConfig);
   geometry::setNonBoundaryCellsToDomain< FlagField_T >(*blocks, flagFieldID, Fluid_Flag);
   BoundaryCollection_T boundaryCollection(blocks, flagFieldID, pdfFieldCPUGPUID, Fluid_Flag, uInflow, 0_r,
                                           0_r, 1_r, 1_r);

   ///////////////
   // TIME LOOP //
   ///////////////

   // Map particles into the fluid domain
   SweepCollection_T sweepCollection(blocks, pdfFieldCPUGPUID, densityFieldID, velFieldID, relaxationRate, frameWidth);
   ParticleAndVolumeFractionSoA_T< Weighting > particleAndVolumeFractionSoA(blocks, relaxationRate);
   PSMSweepCollection psmSweepCollection(blocks, accessor, lbm_mesapd_coupling::RegularParticlesSelector(),
                                         particleAndVolumeFractionSoA, particleSubBlockSize);
   pystencils::PSMSweep PSMSweep(particleAndVolumeFractionSoA.BsFieldID, particleAndVolumeFractionSoA.BFieldID,
                                 particleAndVolumeFractionSoA.particleForcesFieldID,
                                 particleAndVolumeFractionSoA.particleVelocitiesFieldID, pdfFieldCPUGPUID,
                                 relaxationRate, frameWidth);
   pystencils::PSM_MacroSetter pdfSetter(particleAndVolumeFractionSoA.BsFieldID, particleAndVolumeFractionSoA.BFieldID,
                                         particleAndVolumeFractionSoA.particleVelocitiesFieldID, pdfFieldCPUGPUID,
                                         1.0_r, 0_r, 0_r, 0_r);

   if (useParticles)
   {
      for (auto blockIt = blocks->begin(); blockIt != blocks->end(); ++blockIt)
      {
         psmSweepCollection.particleMappingSweep(&(*blockIt));
      }
   }

   // Initialize PDFs
   for (auto blockIt = blocks->begin(); blockIt != blocks->end(); ++blockIt)
   {
      // pdfSetter requires particle velocities at cell centers
      if (useParticles) { psmSweepCollection.setParticleVelocitiesSweep(&(*blockIt)); }
      pdfSetter(&(*blockIt));
   }

   WcTimingPool timeloopTiming;

   // Setup of the LBM communication for synchronizing the pdf field between neighboring blocks
#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
   gpu::communication::UniformGPUScheme< Stencil_T > communication(blocks, 0, false);
   communication.addPackInfo(
      make_shared< lbm_generated::UniformGeneratedGPUPdfPackInfo< GPUPdfField_T > >(pdfFieldCPUGPUID));
#else
   walberla::blockforest::communication::UniformBufferedScheme< Stencil_T > communication(blocks);
   communication.addPackInfo(
      std::make_shared< lbm_generated::UniformGeneratedPdfPackInfo< PdfField_T > >(pdfFieldCPUGPUID));
#endif

   SweepTimeloop timeloop(blocks->getBlockStorage(), timeSteps);

   timeloop.addFuncBeforeTimeStep(RemainingTimeLogger(timeloop.getNrOfTimeSteps()), "Remaining Time Logger");

#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
   pystencils::PSM_MacroGetter getterSweep(
      particleAndVolumeFractionSoA.BsFieldID, particleAndVolumeFractionSoA.BFieldID, densityFieldGPUID,
      particleAndVolumeFractionSoA.particleVelocitiesFieldID, pdfFieldCPUGPUID, velFieldGPUID);
#else
   pystencils::PSM_MacroGetter getterSweep(
      particleAndVolumeFractionSoA.BsFieldID, particleAndVolumeFractionSoA.BFieldID, densityFieldID,
      particleAndVolumeFractionSoA.particleVelocitiesFieldID, pdfFieldCPUGPUID, velFieldID);
#endif
   // VTK output
   if (vtkSpacing != uint_t{0})
   {
      // Spheres
      auto particleVtkOutput = make_shared< mesa_pd::vtk::ParticleVtkOutput >(ps);
      particleVtkOutput->addOutput< mesa_pd::data::SelectParticleUid >("uid");
      particleVtkOutput->addOutput< mesa_pd::data::SelectParticleLinearVelocity >("velocity");
      particleVtkOutput->addOutput< mesa_pd::data::SelectParticleInteractionRadius >("radius");
      // Limit output to process-local spheres
      particleVtkOutput->setParticleSelector([sphereShape](const mesa_pd::data::ParticleStorage::iterator& pIt) {
         return pIt->getShapeID() == sphereShape &&
                !(mesa_pd::data::particle_flags::isSet(pIt->getFlags(), mesa_pd::data::particle_flags::GHOST));
      });
      auto particleVtkWriter = vtk::createVTKOutput_PointData(particleVtkOutput, "particles", vtkSpacing, vtkFolder);
      timeloop.addFuncBeforeTimeStep(vtk::writeFiles(particleVtkWriter), "VTK (sphere data)");

      // Fields
      auto pdfFieldVTK = vtk::createVTKOutput_BlockData(blocks, "fluid", vtkSpacing, 0, false, vtkFolder);

      pdfFieldVTK->addBeforeFunction(communication.getCommunicateFunctor());

      pdfFieldVTK->addBeforeFunction([&]() {
         for (auto& block : *blocks)
            getterSweep(&block);
#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
         gpu::fieldCpy< DensityField_T, gpu::GPUField< real_t > >(blocks, densityFieldID, densityFieldGPUID);
         gpu::fieldCpy< VelocityField_T, gpu::GPUField< real_t > >(blocks, velFieldID, velFieldGPUID);
         gpu::fieldCpy< BField_T, BFieldGPU_T >(blocks, BFieldID, particleAndVolumeFractionSoA.BFieldID);
#endif
      });

      pdfFieldVTK->addCellDataWriter(make_shared< field::VTKWriter< VelocityField_T > >(velFieldID, "Velocity"));
      pdfFieldVTK->addCellDataWriter(make_shared< field::VTKWriter< DensityField_T > >(densityFieldID, "Density"));
#ifdef WALBERLA_BUILD_WITH_GPU_SUPPORT
      pdfFieldVTK->addCellDataWriter(make_shared< field::VTKWriter< BField_T > >(BFieldID, "OverlapFraction"));
#else
      pdfFieldVTK->addCellDataWriter(
         make_shared< field::VTKWriter< BField_T > >(particleAndVolumeFractionSoA.BFieldID, "OverlapFraction"));
#endif
      pdfFieldVTK->addCellDataWriter(make_shared< field::VTKWriter< FlagField_T > >(flagFieldID, "FlagField"));

      timeloop.addFuncBeforeTimeStep(vtk::writeFiles(pdfFieldVTK), "VTK (fluid field data)");
   }

   if (vtkSpacing != uint_t{0}) { vtk::writeDomainDecomposition(blocks, "domain_decomposition", vtkFolder); }

   // Add performance logging
   lbm::PerformanceLogger< FlagField_T > performanceLogger(blocks, flagFieldID, Fluid_Flag, performanceLogFrequency);
   if (performanceLogFrequency > 0)
   {
      timeloop.addFuncAfterTimeStep(performanceLogger, "Evaluate performance logging");
   }

   // If syncBarriers is true, MPI_BARRIERs are used before communication to prevent load imbalances being included in
   // the measurements. If useCommunicationHiding is false as well, MPI_BARRIERs are used before the LBM/PSM sweeps.
   if (useCommunicationHiding)
   {
      timeloop.add() << BeforeFunction(communication.getStartCommunicateFunctor(), "LBM Communication (start)")
                     << Sweep(deviceSyncWrapper(boundaryCollection.getSweep()), "Boundary Handling");
   }
   else
   {
      if (syncBarriers)
      {
         timeloop.addFuncBeforeTimeStep([&]() { WALBERLA_MPI_BARRIER(); }, "MPI_BARRIER for load imbalances 0");
      }
      timeloop.add() << BeforeFunction(communication.getCommunicateFunctor(), "LBM Communication")
                     << Sweep(deviceSyncWrapper(boundaryCollection.getSweep()), "Boundary Handling");
   }

   if (useParticles)
   {
      if (useCommunicationHiding)
      {
         timeloop.add() << Sweep(deviceSyncWrapper(psmSweepCollection.particleMappingSweep), "Particle mapping");
         timeloop.add() << Sweep(deviceSyncWrapper(psmSweepCollection.setParticleVelocitiesSweep),
                                 "Set particle velocities");
         if (syncBarriers)
         {
            timeloop.add() << Sweep(deviceSyncWrapper(PSMSweep.getInnerSweep()), "PSM inner sweep")
                           << AfterFunction([&]() { WALBERLA_MPI_BARRIER(); }, "MPI_BARRIER for load imbalances 0");
         }
         else { timeloop.add() << Sweep(deviceSyncWrapper(PSMSweep.getInnerSweep()), "PSM inner sweep"); }
         timeloop.add() << BeforeFunction(communication.getWaitFunctor(), "LBM Communication (wait)")
                        << Sweep(deviceSyncWrapper(PSMSweep.getOuterSweep()), "PSM outer sweep");
         timeloop.add() << Sweep(deviceSyncWrapper(psmSweepCollection.reduceParticleForcesSweep),
                                 "Reduce particle forces");
      }
      else
      {
         timeloop.add() << Sweep(deviceSyncWrapper(psmSweepCollection.particleMappingSweep), "Particle mapping");
         timeloop.add() << Sweep(deviceSyncWrapper(psmSweepCollection.setParticleVelocitiesSweep),
                                 "Set particle velocities");
         if (syncBarriers)
         {
            timeloop.add() << BeforeFunction([&]() { WALBERLA_MPI_BARRIER(); }, "MPI_BARRIER for load imbalances 1")
                           << Sweep(deviceSyncWrapper(PSMSweep.getSweep()), "PSM sweep");
         }
         else { timeloop.add() << Sweep(deviceSyncWrapper(PSMSweep.getSweep()), "PSM sweep"); }
         timeloop.add() << Sweep(deviceSyncWrapper(psmSweepCollection.reduceParticleForcesSweep),
                                 "Reduce particle forces");
      }
   }
   else
   {
      if (useCommunicationHiding)
      {
         if (syncBarriers)
         {
            timeloop.add() << Sweep(deviceSyncWrapper(sweepCollection.streamCollide(SweepCollection_T::INNER)),
                                    "LBM inner sweep")
                           << AfterFunction([&]() { WALBERLA_MPI_BARRIER(); }, "MPI_BARRIER for load imbalances 0");
         }
         else
         {
            timeloop.add() << Sweep(deviceSyncWrapper(sweepCollection.streamCollide(SweepCollection_T::INNER)),
                                    "LBM inner sweep");
         }
         timeloop.add() << BeforeFunction(communication.getWaitFunctor(), "LBM Communication (wait)")
                        << Sweep(deviceSyncWrapper(sweepCollection.streamCollide(SweepCollection_T::OUTER)),
                                 "LBM outer sweep");
      }
      else
      {
         if (syncBarriers)
         {
            timeloop.add() << BeforeFunction([&]() { WALBERLA_MPI_BARRIER(); }, "MPI_BARRIER for load imbalances 1")
                           << Sweep(deviceSyncWrapper(sweepCollection.streamCollide()), "LBM sweep");
         }
         else { timeloop.add() << Sweep(deviceSyncWrapper(sweepCollection.streamCollide()), "LBM sweep"); }
      }
   }

   for (uint_t timeStep = 0; timeStep < timeSteps; ++timeStep)
   {
      timeloop.singleStep(timeloopTiming);
   }
   timeloopTiming.logResultOnRoot();
   auto timeloopTimingReduced = timeloopTiming.getReduced();

   // Write parameters and performance results in sqlite database
   WALBERLA_ROOT_SECTION()
   {
      // Use DB_FILE environment variable if set
      std::string dbFile;
      if (std::getenv("DB_FILE") != nullptr) { dbFile = std::getenv("DB_FILE"); }
      else
      {
         if (useParticles) { dbFile = "percolation_benchmark.sqlite3"; }
         else { dbFile = "channel_flow_benchmark.sqlite3"; }
      }

      std::map< std::string, int > integerProperties;
      std::map< std::string, double > realProperties;
      std::map< std::string, std::string > stringProperties;

      integerProperties["numXBlocks"]                = int(numXBlocks);
      integerProperties["numYBlocks"]                = int(numYBlocks);
      integerProperties["numZBlocks"]                = int(numZBlocks);
      integerProperties["numXCellsPerBlock"]         = int(numXCellsPerBlock);
      integerProperties["numYCellsPerBlock"]         = int(numYCellsPerBlock);
      integerProperties["numZCellsPerBlock"]         = int(numZCellsPerBlock);
      integerProperties["timeSteps"]                 = int(timeSteps);
      integerProperties["sendDirectlyFromGPU"]       = int(sendDirectlyFromGPU);
      integerProperties["useCommunicationHiding"]    = int(useCommunicationHiding);
      integerProperties["communicationHidingXWidth"] = int(frameWidth[0]);
      integerProperties["communicationHidingYWidth"] = int(frameWidth[1]);
      integerProperties["communicationHidingZWidth"] = int(frameWidth[2]);
      integerProperties["useParticles"]              = int(useParticles);
      integerProperties["numParticles"]              = int(ps->size());
      integerProperties["particleSubBlockXSize"]     = int(particleSubBlockSize[0]);
      integerProperties["particleSubBlockYSize"]     = int(particleSubBlockSize[1]);
      integerProperties["particleSubBlockZSize"]     = int(particleSubBlockSize[2]);

      realProperties["particleDiameter"]          = double(particleDiameter);
      realProperties["particleGenerationSpacing"] = double(particleGenerationSpacing);

      performanceLogger.getBestResultsForSQLOnRoot(integerProperties, realProperties, stringProperties);

      auto runId = sqlite::storeRunInSqliteDB(dbFile, integerProperties, stringProperties, realProperties);
      sqlite::storeTimingPoolInSqliteDB(dbFile, runId, *timeloopTimingReduced, "Timeloop");
   }

   return EXIT_SUCCESS;
}

} // namespace percolation

int main(int argc, char** argv) { percolation::main(argc, argv); }
