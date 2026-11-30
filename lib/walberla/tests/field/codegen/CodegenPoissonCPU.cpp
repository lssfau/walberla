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
//! \file CodegenPoisson.cpp
//! \author Markus Holzer <markus.holzer@fau.de>
//
//======================================================================================================================

#include "Poisson.h"
#include "walberla/blockforest/Initialization.h"
#include "walberla/blockforest/communication/UniformBufferedScheme.h"

#include "walberla/core/Environment.h"
#include "walberla/core/debug/TestSubsystem.h"
#include "walberla/core/math/Constants.h"

#include "walberla/field/AddToStorage.h"
#include "walberla/field/communication/PackInfo.h"

#include "walberla/stencil/D2Q9.h"
#include "walberla/timeloop/SweepTimeloop.h"

#include "walberla/vtk/VTKOutput.h"


using namespace walberla;

using ScalarField_T = GhostLayerField<real_t, 1>;

// U with Dirichlet Boundary
void initU( const shared_ptr< StructuredBlockStorage > & blocks, const BlockDataID & srcId )
{
   for( auto block = blocks->begin(); block != blocks->end(); ++block )
   {
      if( blocks->atDomainYMaxBorder( *block ) )
      {
         ScalarField_T * src = block->getData< ScalarField_T >( srcId );
         CellInterval xyz = src->xyzSizeWithGhostLayer();
         xyz.yMin() = xyz.yMax();
         for(const auto& cell : xyz)
         {
            const Vector3< real_t > p = blocks->getBlockLocalCellCenter( *block, cell );
            src->get( cell ) = std::sin( math::pi * p[0] ) * std::sinh( math::pi * p[1] );
         }
      }
   }
}

// right hand side
void initF( const shared_ptr< StructuredBlockStorage > & blocks, const BlockDataID & fId )
{
   for( auto block = blocks->begin(); block != blocks->end(); ++block )
   {
      ScalarField_T * f = block->getData< ScalarField_T >( fId );
      CellInterval xyz = f->xyzSize();
      for(const auto& cell : xyz)
      {
         f->get( cell ) = real_c(0.0);
      }
   }
}

void testPoisson()
{

   const uint_t xCells = uint_t{100};
   const uint_t yCells = uint_t{100};
   const real_t xSize = real_c(1.0);
   const real_t ySize = real_c(1.0);
   const real_t dx = xSize / real_c( xCells + uint_t{1} );
   const real_t dy = ySize / real_c( yCells + uint_t{1} );

   // Create blocks
   shared_ptr< StructuredBlockForest > blocks = blockforest::createUniformBlockGrid (
           math::AABB( real_c(0.5) * dx, real_c(0.5) * dy, real_c(0.0),
                       xSize - real_c(0.5) * dx, ySize - real_c(0.5) * dy, dx ),
           uint_t{1} , uint_t{1},  uint_t{1},  // number of blocks in x,y,z direction
           xCells, yCells, uint_t{1},          // how many cells per block (x,y,z)
           false,                              // one block per process - "false" means all blocks to one process
           false, false, false );              // no periodicity


   BlockDataID fieldID = field::addToStorage<ScalarField_T>(blocks, "Field", real_c(0.0));
   initU( blocks, fieldID );

   BlockDataID fId = field::addToStorage< ScalarField_T >( blocks, "f", real_c(0.0));
   initF( blocks, fId );

   using CommScheme = blockforest::communication::UniformBufferedScheme<stencil::D2Q9>;
   using Packing = field::communication::PackInfo<ScalarField_T>;
   CommScheme commScheme(blocks);
   commScheme.addDataToCommunicate( make_shared<Packing>(fieldID) );

   // Create Timeloop
   const uint_t numberOfTimesteps = uint_t{10000};
   SweepTimeloop timeloop ( blocks, numberOfTimesteps );

   // Registering the sweep
   timeloop.add() << BeforeFunction(  commScheme, "Communication" )
                  << Sweep( pystencils::Poisson(fId, fieldID, dx*dx, dy*dy), "Poisson Kernel" );

   timeloop.run();

   auto firstBlock = blocks->begin();
   auto f = firstBlock->getData<ScalarField_T>( fieldID );
   WALBERLA_CHECK_LESS(f->get(50,99,0) - std::sin( math::pi  * 0.5 ) * std::sinh( math::pi * 0.99 ), 0.01)
}


int main( int argc, char ** argv )
{
   mpi::Environment env( argc, argv );
   debug::enterTestMode();

   testPoisson();

   return EXIT_SUCCESS;
}
