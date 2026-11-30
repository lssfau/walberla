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
//! \file
//! \author Sebastian Eibl <sebastian.eibl@fau.de>
//! \author Christoph Rettinger <christoph.rettinger@fau.de>
//
//======================================================================================================================

//======================================================================================================================
//
//  THIS FILE IS GENERATED - PLEASE CHANGE THE TEMPLATE !!!
//
//======================================================================================================================

#pragma once

#include <mesa_pd/common/ParticleFunctions.h>
#include <mesa_pd/data/DataTypes.h>
#include <mesa_pd/data/IAccessor.h>

#include <walberla/core/logging/Logging.h>

#include <vector>

namespace walberla {
namespace mesa_pd {
namespace kernel {

/**
 * Advanced DEM kernel
 *
 * This model is a linearized version of
 * Edward Biegert, Bernhard Vowinckel, Eckart Meiburg
 * A collision model for grain-resolving simulations of flows over dense, mobile, polydisperse granular sediment beds
 * https://doi.org/10.1016/j.jcp.2017.03.035
 *
 * \code
 * const walberla::id_t& getUid(const size_t p_idx) const;
 *
 * const walberla::mesa_pd::Vec3& getPosition(const size_t p_idx) const;
 *
 * const walberla::mesa_pd::Vec3& getLinearVelocity(const size_t p_idx) const;
 *
 * walberla::mesa_pd::Vec3& getForceRef(const size_t p_idx);
 *
 * const walberla::mesa_pd::Vec3& getAngularVelocity(const size_t p_idx) const;
 *
 * walberla::mesa_pd::Vec3& getTorqueRef(const size_t p_idx);
 *
 * const uint_t& getType(const size_t p_idx) const;
 *
 * const std::map<walberla::id_t, walberla::mesa_pd::Vec3>& getContactHistory(const size_t p_idx) const;
 * void setContactHistory(const size_t p_idx, const std::map<walberla::id_t, walberla::mesa_pd::Vec3>& v);
 *
 * \endcode
 * \ingroup mesa_pd_kernel
 */
class LinearSpringDashpot
{
public:
   LinearSpringDashpot(const uint_t numParticleTypes);
   LinearSpringDashpot(const LinearSpringDashpot& other) = default;
   LinearSpringDashpot(LinearSpringDashpot&& other) = default;
   LinearSpringDashpot& operator=(const LinearSpringDashpot& other) = default;
   LinearSpringDashpot& operator=(LinearSpringDashpot&& other) = default;

   template <typename Accessor>
   void operator()(const size_t p_idx1,
                   const size_t p_idx2,
                   Accessor& ac,
                   const Vec3& contactPoint,
                   const Vec3& contactNormal,
                   const real_t& penetrationDepth,
                   const real_t& dt) const;

   real_t calcCoefficientOfRestitution(const size_t type1,
                                       const size_t type2,
                                       const real_t effectiveMass);

   real_t calcCollisionTime(const size_t type1,
                            const size_t type2,
                            const real_t effectiveMass);

   void setStiffnessAndDamping(const size_t type1,
                               const size_t type2,
                               const real_t coefficientOfRestitution,
                               const real_t collisionTime,
                               const real_t kappa,
                               const real_t effectiveMass);

   
   /// assumes this parameter is symmetric
   void setStiffnessN(const size_t type1, const size_t type2, const real_t& val);
   /// assumes this parameter is symmetric
   void setStiffnessT(const size_t type1, const size_t type2, const real_t& val);
   /// assumes this parameter is symmetric
   void setDampingN(const size_t type1, const size_t type2, const real_t& val);
   /// assumes this parameter is symmetric
   void setDampingT(const size_t type1, const size_t type2, const real_t& val);
   /// assumes this parameter is symmetric
   void setFrictionCoefficientStatic(const size_t type1, const size_t type2, const real_t& val);
   /// assumes this parameter is symmetric
   void setFrictionCoefficientDynamic(const size_t type1, const size_t type2, const real_t& val);

   
   real_t getStiffnessN(const size_t type1, const size_t type2) const;
   real_t getStiffnessT(const size_t type1, const size_t type2) const;
   real_t getDampingN(const size_t type1, const size_t type2) const;
   real_t getDampingT(const size_t type1, const size_t type2) const;
   real_t getFrictionCoefficientStatic(const size_t type1, const size_t type2) const;
   real_t getFrictionCoefficientDynamic(const size_t type1, const size_t type2) const;
private:
   uint_t numParticleTypes_;
   
   std::vector<real_t> stiffnessN_ {};
   std::vector<real_t> stiffnessT_ {};
   std::vector<real_t> dampingN_ {};
   std::vector<real_t> dampingT_ {};
   std::vector<real_t> frictionCoefficientStatic_ {};
   std::vector<real_t> frictionCoefficientDynamic_ {};
};

inline LinearSpringDashpot::LinearSpringDashpot(const uint_t numParticleTypes)
{
   numParticleTypes_ = numParticleTypes;
   
   stiffnessN_.resize(numParticleTypes * numParticleTypes, 0_r);
   stiffnessT_.resize(numParticleTypes * numParticleTypes, 0_r);
   dampingN_.resize(numParticleTypes * numParticleTypes, 0_r);
   dampingT_.resize(numParticleTypes * numParticleTypes, 0_r);
   frictionCoefficientStatic_.resize(numParticleTypes * numParticleTypes, 0_r);
   frictionCoefficientDynamic_.resize(numParticleTypes * numParticleTypes, 0_r);
}


inline void LinearSpringDashpot::setStiffnessN(const size_t type1, const size_t type2, const real_t& val)
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   stiffnessN_[numParticleTypes_*type1 + type2] = val;
   stiffnessN_[numParticleTypes_*type2 + type1] = val;
}
inline void LinearSpringDashpot::setStiffnessT(const size_t type1, const size_t type2, const real_t& val)
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   stiffnessT_[numParticleTypes_*type1 + type2] = val;
   stiffnessT_[numParticleTypes_*type2 + type1] = val;
}
inline void LinearSpringDashpot::setDampingN(const size_t type1, const size_t type2, const real_t& val)
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   dampingN_[numParticleTypes_*type1 + type2] = val;
   dampingN_[numParticleTypes_*type2 + type1] = val;
}
inline void LinearSpringDashpot::setDampingT(const size_t type1, const size_t type2, const real_t& val)
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   dampingT_[numParticleTypes_*type1 + type2] = val;
   dampingT_[numParticleTypes_*type2 + type1] = val;
}
inline void LinearSpringDashpot::setFrictionCoefficientStatic(const size_t type1, const size_t type2, const real_t& val)
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   frictionCoefficientStatic_[numParticleTypes_*type1 + type2] = val;
   frictionCoefficientStatic_[numParticleTypes_*type2 + type1] = val;
}
inline void LinearSpringDashpot::setFrictionCoefficientDynamic(const size_t type1, const size_t type2, const real_t& val)
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   frictionCoefficientDynamic_[numParticleTypes_*type1 + type2] = val;
   frictionCoefficientDynamic_[numParticleTypes_*type2 + type1] = val;
}


inline real_t LinearSpringDashpot::getStiffnessN(const size_t type1, const size_t type2) const
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   WALBERLA_ASSERT_FLOAT_EQUAL( stiffnessN_[numParticleTypes_*type1 + type2],
                                stiffnessN_[numParticleTypes_*type2 + type1],
                                "parameter matrix for stiffnessN not symmetric!");
   return stiffnessN_[numParticleTypes_*type1 + type2];
}
inline real_t LinearSpringDashpot::getStiffnessT(const size_t type1, const size_t type2) const
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   WALBERLA_ASSERT_FLOAT_EQUAL( stiffnessT_[numParticleTypes_*type1 + type2],
                                stiffnessT_[numParticleTypes_*type2 + type1],
                                "parameter matrix for stiffnessT not symmetric!");
   return stiffnessT_[numParticleTypes_*type1 + type2];
}
inline real_t LinearSpringDashpot::getDampingN(const size_t type1, const size_t type2) const
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   WALBERLA_ASSERT_FLOAT_EQUAL( dampingN_[numParticleTypes_*type1 + type2],
                                dampingN_[numParticleTypes_*type2 + type1],
                                "parameter matrix for dampingN not symmetric!");
   return dampingN_[numParticleTypes_*type1 + type2];
}
inline real_t LinearSpringDashpot::getDampingT(const size_t type1, const size_t type2) const
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   WALBERLA_ASSERT_FLOAT_EQUAL( dampingT_[numParticleTypes_*type1 + type2],
                                dampingT_[numParticleTypes_*type2 + type1],
                                "parameter matrix for dampingT not symmetric!");
   return dampingT_[numParticleTypes_*type1 + type2];
}
inline real_t LinearSpringDashpot::getFrictionCoefficientStatic(const size_t type1, const size_t type2) const
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   WALBERLA_ASSERT_FLOAT_EQUAL( frictionCoefficientStatic_[numParticleTypes_*type1 + type2],
                                frictionCoefficientStatic_[numParticleTypes_*type2 + type1],
                                "parameter matrix for frictionCoefficientStatic not symmetric!");
   return frictionCoefficientStatic_[numParticleTypes_*type1 + type2];
}
inline real_t LinearSpringDashpot::getFrictionCoefficientDynamic(const size_t type1, const size_t type2) const
{
   WALBERLA_ASSERT_LESS( type1, numParticleTypes_ );
   WALBERLA_ASSERT_LESS( type2, numParticleTypes_ );
   WALBERLA_ASSERT_FLOAT_EQUAL( frictionCoefficientDynamic_[numParticleTypes_*type1 + type2],
                                frictionCoefficientDynamic_[numParticleTypes_*type2 + type1],
                                "parameter matrix for frictionCoefficientDynamic not symmetric!");
   return frictionCoefficientDynamic_[numParticleTypes_*type1 + type2];
}

template <typename Accessor>
inline void LinearSpringDashpot::operator()(const size_t p_idx1,
                                            const size_t p_idx2,
                                            Accessor& ac,
                                            const Vec3& contactPoint,
                                            const Vec3& contactNormal,
                                            const real_t& penetrationDepth,
                                            const real_t& dt) const
{
   static_assert(std::is_base_of_v<data::IAccessor, Accessor>, "please provide a valid accessor");

   if (p_idx1 != p_idx2)
   {

      WALBERLA_ASSERT_FLOAT_EQUAL(math::sqrLength(contactNormal), 1_r);

      real_t delta = -penetrationDepth;
      if (delta < 0_r) return;


      const Vec3 relVel ( -(getVelocityAtWFPoint(p_idx1, ac, contactPoint) - getVelocityAtWFPoint(p_idx2, ac, contactPoint)) );
      const Vec3 relVelN( math::dot(relVel, contactNormal) * contactNormal );
      const Vec3 relVelT( relVel - relVelN );


      // calculate the normal force based on a linear spring-dashpot force model
      Vec3 fN = getStiffnessN(ac.getType(p_idx1), ac.getType(p_idx2)) * delta * contactNormal +
                getDampingN(ac.getType(p_idx1), ac.getType(p_idx2)) * relVelN;


      // get further collision properties from the contact history or initialize them
      Vec3 tangentialSpringDisplacement( 0_r );
      real_t impactVelocityMagnitude(0_r);
      bool isSticking = false;
      auto contactHistory = ac.getOldContactHistoryRef(p_idx1).find(ac.getUid(p_idx2)); //TODO assert symmetry
      if(contactHistory != ac.getOldContactHistoryRef(p_idx1).end())
      {
         // get infos from the contact history
         tangentialSpringDisplacement = contactHistory->second.getTangentialSpringDisplacement();
         isSticking = contactHistory->second.getIsSticking();
         impactVelocityMagnitude = contactHistory->second.getImpactVelocityMagnitude();

      }else
      {
         // new contact: initialize values
         impactVelocityMagnitude = relVel.length();
      }

      //TODO: move to own tangential displacement integration kernel
      Vec3 rotatedTangentialDisplacement = tangentialSpringDisplacement - contactNormal * (contactNormal * tangentialSpringDisplacement);
      Vec3 newTangentialSpringDisplacement = rotatedTangentialDisplacement.sqrLength() <= 0_r ? // avoid division by zero
                                             Vec3(0_r) :
                                             ( rotatedTangentialDisplacement * std::sqrt((tangentialSpringDisplacement.sqrLength() / rotatedTangentialDisplacement.sqrLength())));
      newTangentialSpringDisplacement = newTangentialSpringDisplacement + dt * relVelT;

      // calculate the tangential force based on a linear spring-dashpot force model
      const real_t stiffnessT = getStiffnessT(ac.getType(p_idx1), ac.getType(p_idx2));
      const real_t dampingT = getDampingT(ac.getType(p_idx1), ac.getType(p_idx2));
      Vec3 fTLS = stiffnessT * newTangentialSpringDisplacement +
                  dampingT * relVelT;

      const Vec3 t = fTLS.getNormalizedIfNotZero(); // tangential unit vector

      // calculate friction force
      const real_t fFrictionAbsStatic = getFrictionCoefficientStatic(ac.getType(p_idx1), ac.getType(p_idx2)) * fN.length(); // sticking, rolling
      const real_t fFrictionAbsDynamic = getFrictionCoefficientDynamic(ac.getType(p_idx1), ac.getType(p_idx2)) * fN.length(); // sliding

      const real_t tangentialVelocityThreshold = 1e-8_r;

      real_t fFrictionAbs;
      if( isSticking && relVelT.length() < tangentialVelocityThreshold && fTLS.length() < fFrictionAbsStatic  )
      {
         fFrictionAbs = fFrictionAbsStatic;
      }
      else if( isSticking && fTLS.length() < fFrictionAbsDynamic )
      {
         // sticking
         fFrictionAbs = fFrictionAbsDynamic;
      }
      else
      {
         // slipping
         fFrictionAbs = fFrictionAbsDynamic;

         isSticking = false;

         // reset displacement vector
         if(stiffnessT > 0_r ) newTangentialSpringDisplacement = ( fFrictionAbs * t - dampingT * relVelT ) / stiffnessT;

         // if tangential force falls below coulomb limit, we are back in sticking
         if( fTLS.length() < fFrictionAbsDynamic )
         {
            isSticking = true;
         }
      }

      const real_t fTabs( std::min( fTLS.length(), fFrictionAbs) );
      const Vec3   fT   ( fTabs * t );

      // TODO check if tangential spring displacement is same for symmetric case
      // TODO: check why exactly this critical section is needed
      auto& ch1 = ac.getNewContactHistoryRef(p_idx1)[ac.getUid(p_idx2)];
      ch1.setTangentialSpringDisplacement(newTangentialSpringDisplacement);
      ch1.setIsSticking(isSticking);
      ch1.setImpactVelocityMagnitude(impactVelocityMagnitude);

      auto& ch2 = ac.getNewContactHistoryRef(p_idx2)[ac.getUid(p_idx1)];
      ch2.setTangentialSpringDisplacement(newTangentialSpringDisplacement);
      ch2.setIsSticking(isSticking);
      ch2.setImpactVelocityMagnitude(impactVelocityMagnitude);

      // Add normal force at contact point
      addForceAtWFPosAtomic( p_idx1, ac,  fN, contactPoint );
      addForceAtWFPosAtomic( p_idx2, ac, -fN, contactPoint );

      // Add tangential force at contact point
      addForceAtWFPosAtomic( p_idx1, ac,  fT, contactPoint );
      addForceAtWFPosAtomic( p_idx2, ac, -fT, contactPoint );

   }
}

inline real_t LinearSpringDashpot::calcCoefficientOfRestitution(const size_t type1,
                                                                const size_t type2,
                                                                const real_t effectiveMass)
{
   auto a = 0.5_r * getDampingN(type1, type2) / effectiveMass;
   return std::exp(-a * math::pi / std::sqrt(getStiffnessN(type1, type2) / effectiveMass - a*a));
}

inline real_t LinearSpringDashpot::calcCollisionTime(const size_t type1,
                                                     const size_t type2,
                                                     const real_t effectiveMass)
{
   auto a = 0.5_r * getDampingN(type1, type2) / effectiveMass;
   return math::pi / std::sqrt( getStiffnessN(type1, type2)/effectiveMass - a*a);
}

inline void LinearSpringDashpot::setStiffnessAndDamping(const size_t type1,
                                                        const size_t type2,
                                                        const real_t coefficientOfRestitution,
                                                        const real_t collisionTime,
                                                        const real_t kappa,
                                                        const real_t effectiveMass)
{
   const real_t lnDryResCoeff = std::log(coefficientOfRestitution);

   setStiffnessN(type1, type2, effectiveMass * ( math::pi * math::pi + lnDryResCoeff * lnDryResCoeff ) / (collisionTime * collisionTime) );
   setDampingN  (type1, type2, - 2_r * effectiveMass * lnDryResCoeff / collisionTime );

   setStiffnessT(type1, type2, kappa * getStiffnessN(type1, type2) );
   setDampingT  (type1, type2, std::sqrt(kappa) * getDampingN(type1, type2) );
}

} //namespace kernel
} //namespace mesa_pd
} //namespace walberla