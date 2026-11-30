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
//! \file IntersectionRatioTest.cpp
//! \ingroup lbm
//! \author Christian Godenschwager <christian.godenschwager@fau.de>
//
//======================================================================================================================

#include "walberla/core/DataTypes.h"
#include "walberla/core/debug/TestSubsystem.h"

#include "walberla/lbm/geometry/IntersectionRatio.h"
#include "walberla/geometry/bodies/Sphere.h"
#include "walberla/geometry/bodies/AABBBody.h"

#include <random>


namespace walberla {

void testPointUnitSphere( const math::Vector3<real_t> & p )
{
   static const geometry::Sphere UNIT_SPHERE( math::Vector3<real_t>( 0, 0, 0 ), 1_r );
   static const real_t EPSILON = 1e-4_r;

   real_t q = lbm::intersectionRatioBisection( UNIT_SPHERE, p, -p, EPSILON );
   
   Vector3<real_t> intersectionPoint = p + (-p) * q;
   real_t intersectionRadius = intersectionPoint.length();

   WALBERLA_CHECK_LESS( std::fabs( intersectionRadius - 1_r ), EPSILON );

   q = lbm::intersectionRatioSphere( UNIT_SPHERE, p, -p );
   
   intersectionPoint = p + ( -p ) * q;
   intersectionRadius = intersectionPoint.length();
   
   WALBERLA_CHECK_LESS( std::fabs( intersectionRadius - 1_r ), EPSILON );
   
   q = lbm::intersectionRatio( UNIT_SPHERE, p, -p, EPSILON );
   
   intersectionPoint = p + ( -p ) * q;
   intersectionRadius = intersectionPoint.length();
   
   WALBERLA_CHECK_LESS( std::fabs( intersectionRadius - 1_r ), EPSILON );
}

void testUnitSphere()
{
   testPointUnitSphere( Vector3<real_t>(  1,  1,  1 ) );
   testPointUnitSphere( Vector3<real_t>(  1,  1, -1 ) );
   testPointUnitSphere( Vector3<real_t>(  1, -1,  1 ) );
   testPointUnitSphere( Vector3<real_t>(  1, -1, -1 ) );
   testPointUnitSphere( Vector3<real_t>( -1,  1,  1 ) );
   testPointUnitSphere( Vector3<real_t>( -1,  1, -1 ) );
   testPointUnitSphere( Vector3<real_t>( -1, -1,  1 ) );
   testPointUnitSphere( Vector3<real_t>( -1, -1, -1 ) );
}

void testAABB()
{

   static const math::Vector3<real_t> ZERO( 0_r, 0_r, 0_r );
   static const math::Vector3<real_t> UNIT( 1_r, 1_r, 1_r );
   static const real_t EPSILON = 1e-4_r;

   std::mt19937 randomEngine;

   std::vector<math::AABB> testAABBs;
   testAABBs.emplace_back( -UNIT, UNIT );
   testAABBs.emplace_back(  ZERO, UNIT );
   testAABBs.emplace_back( -UNIT, ZERO );

   for( auto aabbIt = testAABBs.begin(); aabbIt != testAABBs.end(); ++aabbIt )
   {
      const math::AABB outerAABB = aabbIt->getScaled( 2_r );
      std::vector< std::pair< Vector3<real_t>, Vector3<real_t> > > testPoints;

      for( int i = 0; i < 100; ++i )
      {
         Vector3<real_t> outerPoint, innerPoint;
         do { outerPoint = outerAABB.randomPoint( randomEngine ); } while( aabbIt->contains( outerPoint ) );
         innerPoint = aabbIt->randomPoint( randomEngine );
         testPoints.emplace_back( outerPoint, innerPoint - outerPoint );
      }
      
      for( auto const &[fluidPoint, direction] : testPoints )
      {
         real_t q = lbm::intersectionRatio( *aabbIt, fluidPoint, direction, EPSILON );
         Vector3<real_t> intersectionPoint = fluidPoint + direction * q;
         WALBERLA_CHECK_LESS( std::fabs( aabbIt->sqSignedDistance( intersectionPoint ) ), EPSILON * EPSILON );

         q = lbm::intersectionRatioBisection( *aabbIt, fluidPoint, direction, EPSILON );
         intersectionPoint = fluidPoint + direction * q;
         WALBERLA_CHECK_LESS( std::fabs( aabbIt->sqSignedDistance( intersectionPoint ) ), EPSILON * EPSILON );
      }
   }

}

int main( int /*argc*/, char ** /*argv*/ )
{   
   testUnitSphere();
   testAABB();

   return EXIT_SUCCESS;
}

} // namespace walberla



int main( int argc, char ** argv ) {

   walberla::debug::enterTestMode();

   return walberla::main( argc, argv );
}



