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
//! \file BlockDataIOTest.cpp
//! \ingroup field
//! \author Florian Schornbaum <florian.schornbaum@fau.de>
//! \author Christoph Schwarzmeier <christoph.schwarzmeier@fau.de>
//
//======================================================================================================================

#include "walberla/blockforest/BlockForestEvaluation.h"
#include "walberla/blockforest/SetupBlockForest.h"
#include "walberla/blockforest/StructuredBlockForest.h"
#include "walberla/blockforest/loadbalancing/StaticCurve.h"

#include "walberla/core/debug/TestSubsystem.h"
#include "walberla/core/math/Random.h"
#include "walberla/core/mpi/Environment.h"

#include "walberla/field/AddToStorage.h"
#include "walberla/field/Field.h"

namespace block_data_io_test
{
using namespace walberla;
using walberla::uint8_t;

const SUID & Empty() { static const SUID suid("empty"); return suid; }
const Set< SUID > & None() { static const Set< SUID > set(Set< SUID >::emptySet()); return set; }

static void refinementSelectionFunction(SetupBlockForest& forest)
{
   for (auto & block : forest)
      if (block.getAABB().contains(Vector3< real_t >(real_c(75.0))))
         if (!block.hasFather()) block.setMarker(true);
}

static void workloadMemorySUIDAssignmentFunction(SetupBlockForest& forest)
{
   for (auto & block : forest)
   {
      block.setMemory(memory_t{1});
      block.setWorkload(workload_t{1});
      if (block.getAABB().contains(Vector3< real_t >(real_c(25.0)))) block.addState(Empty());
   }
}

void test(const bool forceSerialIO)
{
   using FieldType = field::GhostLayerField<double, 2>;

   SetupBlockForest sforest;

   sforest.addRefinementSelectionFunction(refinementSelectionFunction);
   sforest.addWorkloadMemorySUIDAssignmentFunction(workloadMemorySUIDAssignmentFunction);

   AABB domain(0, 0, 0, 100, 100, 100);

   sforest.init(domain, uint_c(2), uint_c(2), uint_c(2), true, false, false);

   sforest.balanceLoad(blockforest::StaticLevelwiseCurveBalance(true), uint_c(MPIManager::instance()->numProcesses()));

   auto sbf = make_shared< StructuredBlockForest >(
      make_shared< BlockForest >(uint_c(MPIManager::instance()->rank()), sforest, true), uint_c(10), uint_c(8),
      uint_c(14));

   blockforest::BlockForestEvaluation evaluation(sbf->getBlockForest());
   WALBERLA_LOG_INFO_ON_ROOT("BlockForest:\n" << evaluation.toString())

   // auto originalFieldId = field::addToStorage< FieldType >( sbf, "OriginalField", 0.0, field::fzyx, uint_t{3}, false,
   // None, Empty );
   auto dataHandling    = make_shared< field::DefaultBlockDataHandling< FieldType > >(sbf, uint_c(3), 0.0, field::fzyx);
   auto originalFieldId = sbf->addBlockData(dataHandling, "OriginalField", None(), Empty());

   math::seedRandomGenerator(numeric_cast< std::mt19937::result_type >(MPIManager::instance()->rank()));

   for (auto it = sbf->begin(None(), Empty()); it != sbf->end(); ++it)
   {
      auto field = it->getData< FieldType >(originalFieldId);

      for (auto dataIt = field->begin(); dataIt != field->end(); ++dataIt)
         *dataIt = math::realRandom< FieldType::value_type >();
   }

   forceSerialIO ? sbf->saveBlockData("block.data", originalFieldId, true) : sbf->saveBlockData("blockMPIIO.data", originalFieldId, false);
      
   WALBERLA_MPI_BARRIER()

   auto readFieldId = forceSerialIO ? sbf->loadBlockData("block.data", dataHandling, "ReadField", true, None(), Empty()) : sbf->loadBlockData("blockMPIIO.data", dataHandling, "ReadField", false, None(), Empty());

   for (auto it = sbf->begin(None(), Empty()); it != sbf->end(); ++it)
   {
      auto originalField = it->getData< FieldType >(originalFieldId);
      auto readField     = it->getData< FieldType >(readFieldId);

      auto readIt = readField->begin();
      for (auto origIt = originalField->begin(); origIt != originalField->end(); ++origIt, ++readIt)
         WALBERLA_CHECK_IDENTICAL(*origIt, *readIt)
   }
}

} // namespace block_data_io_test

int main(int argc, char* argv[])
{
   walberla::debug::enterTestMode();

   walberla::mpi::Environment mpiEnv(argc, argv);

   // test with MPI_WORLD_COMM
   walberla::MPIManager::instance()->useWorldComm();
   block_data_io_test::test(true);
   block_data_io_test::test(false);

   // test with Cartesian MPI communicator
   // this is tested additionally because some versions of OpenMPI are known to produce segmentation faults when using
   // MPI-IO with a 3D Cartesian MPI communicator; for those OpenMPI versions, serial I/O is used instead
   if (walberla::MPIManager::instance()->numProcesses() == 8)
   {
      walberla::MPIManager::instance()->resetMPI();

      walberla::MPIManager::instance()->createCartesianComm(walberla::uint_c(2), walberla::uint_c(2),
                                                            walberla::uint_c(2), false, false, false);
      block_data_io_test::test(true);
      block_data_io_test::test(false);
   }
}
