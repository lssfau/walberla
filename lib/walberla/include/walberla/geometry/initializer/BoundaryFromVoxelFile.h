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
//! \file BoundaryFromVoxelFile.h
//! \ingroup geometry
//! \author Christian Godenschwager <christian.godenschwager@fau.de>
//
//======================================================================================================================

#pragma once

#include "Initializer.h"
#include "BoundarySetter.h"

#include "walberla/geometry/structured/VoxelFileReader.h"

#include "walberla/boundary/Boundary.h"

#include "walberla/core/Abort.h"
#include "walberla/core/DataTypes.h"
#include "walberla/core/cell/Cell.h"
#include "walberla/core/cell/CellInterval.h"
#include "walberla/core/cell/CellVector.h"
#include "walberla/core/config/Config.h"
#include "walberla/core/mpi/Broadcast.h"
#include "walberla/core/mpi/BufferDataTypeExtensions.h"

#include "walberla/domain_decomposition/BlockStorage.h"
#include "walberla/domain_decomposition/IBlock.h"
#include "walberla/domain_decomposition/IBlockID.h"
#include "walberla/domain_decomposition/StructuredBlockStorage.h"

#include "walberla/field/FlagField.h"

#include <map>
#include <utility>
#include <vector>


namespace walberla {
namespace geometry {
namespace initializer {


struct IBlockIDPtrCompare {
   bool operator()( const IBlockID * lhs, const IBlockID * rhs ) const;
};

using CellIntervalMap = std::map<const IBlockID *, CellInterval, IBlockIDPtrCompare>;
using CellIntervalDataMap = std::map<const IBlockID *, std::pair<CellInterval, std::vector<uint8_t>>, IBlockIDPtrCompare>;


//*******************************************************************************************************************
/*! Sets boundary conditions using information obtained from a voxel file.

\verbatim
{
    file    pathToVoxelFile.dat;
    offset  <5,5,5>;

    Flag
    {
       value 2;
       <NameOfBoundary> {}

    }
}
\endverbatim
*
* \ingroup geometry
*/
//*******************************************************************************************************************
template <typename BoundaryHandlerT>
class BoundaryFromVoxelFile : public Initializer
{
public:
   BoundaryFromVoxelFile( const StructuredBlockStorage & structuredBlockStorage, BlockDataID & boundaryHandlerID );

// Suppressed because waLBerla relies on templated polymorphic interfaces (see Issue 305).
// NOLINTNEXTLINE(portability-template-virtual-member-function)
   void init( BlockStorage & blockStorage, const Config::BlockHandle & blockHandle ) override;


protected:

   CellIntervalMap getIntersectedCellIntervals( const std::string & geometryFile, const Cell & offset ) const;

   BlockDataID                    boundaryHandlerID_;
   const StructuredBlockStorage & structuredBlockStorage_;
};




CellIntervalDataMap readCellIntervalsOnRoot( const std::string & geometryFile, const Cell & offset,
                                             const CellIntervalMap & cellIntervals );

CellVector findCellsWithFlag( const CellInterval & cellInterval, const std::vector<uint8_t> & data, uint8_t flag );


} // namespace initializer
} // namespace geometry
} // namespace walberla

#include "BoundaryFromVoxelFile.impl.h"
