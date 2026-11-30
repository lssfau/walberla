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
//! \file BoundaryFromBody.h
//! \ingroup geometry
//! \author Michael Kuron <mkuron@icp.uni-stuttgart.de>
//
//======================================================================================================================

#pragma once

#include "BoundarySetter.h"

#include "walberla/geometry/initializer/Initializer.h"

#include "walberla/boundary/Boundary.h"
#include "walberla/boundary/BoundaryHandling.h"

#include "walberla/core/Abort.h"
#include "walberla/core/DataTypes.h"
#include "walberla/core/config/Config.h"

#include "walberla/domain_decomposition/BlockStorage.h"
#include "walberla/domain_decomposition/IBlock.h"
#include "walberla/domain_decomposition/StructuredBlockStorage.h"

#include <string>


namespace walberla {
namespace geometry {
namespace initializer {



//*******************************************************************************************************************
/*! Initializes a boundary handler using a Body
*   (works for both boundary handlings and boundary handling collections).
*
* Configuration file syntax:
 \verbatim
     Body
     {
        shape sphere;
        radius 2.0;
        midpoint < 3,7,5>;
        <FlagUID> {  <boundaryConfiguration>   }
     }
 \endverbatim

* The available bodies are sphere, cylinder, torus, ellipsoid and box
* for configuration options see BodyFromConfig.h
*
* \ingroup geometry
*/
//*******************************************************************************************************************
template <typename BoundaryHandlerT>
class BoundaryFromBody : public Initializer
{
public:
   BoundaryFromBody( StructuredBlockStorage & structuredBlockStorage, BlockDataID & boundaryHandlerID );


   /*************************************************************************************************************//**
   * Sets the boundary using information from a config-block
   *
   * The body parameters and the parameters for the boundary are read from configuration.
   *
   *****************************************************************************************************************/
// Suppressed because waLBerla relies on templated polymorphic interfaces (see Issue 305).
// NOLINTNEXTLINE(portability-template-virtual-member-function)
   void init( BlockStorage & , const Config::BlockHandle & blockHandle ) override { return init(blockHandle); }
   void init( const Config::BlockHandle & blockHandle );


   /*************************************************************************************************************//**
   * Function for manually setting a boundary condition on a Body
   *****************************************************************************************************************/

   template< typename Body >
   void init( const Body & body, const BoundaryUID & uid, const shared_ptr<BoundaryConfiguration> & bcConfig );
   template< typename Body >
   void init( const Body & body, const FlagUID & uid );

protected:
   template< typename Body >
   void init( const Body & body, BoundarySetter<BoundaryHandlerT> & boundarySetter );

   StructuredBlockStorage & structuredBlockStorage_;
   BlockDataID boundaryHandlerID_;
};



} // namespace initializer
} // namespace geometry
} // namespace walberla

#include "BoundaryFromBody.impl.h"
