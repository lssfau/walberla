#pragma once

#include "walberla/lbm_mesapd_coupling/amr/BlockInfo.h"

namespace walberla {
namespace lbm_mesapd_coupling  {
namespace amr {

/*
 * Result from the workload evaluation as described in
 *  Rettinger, Ruede - "Dynamic Load Balancing Techniques for Particulate Flow Simulations", 2019, Computation
 */
inline real_t fittedLBMWeightEvaluationFunction(const BlockInfo& blockInfo)
{
   uint_t Ce = blockInfo.numberOfCells;
   uint_t F  = blockInfo.numberOfFluidCells;
   real_t weight = real_t(7.597476065046571e-06) * real_c(Ce) + real_t(8.95723566283202e-05) * real_c(F) + -0.1526111388616016_r;
   return std::max(weight,0_r);
}
inline real_t fittedBHWeightEvaluationFunction(const BlockInfo& blockInfo)
{
   uint_t Ce = blockInfo.numberOfCells;
   uint_t NB = blockInfo.numberOfNearBoundaryCells;
   real_t weight = real_t(1.3067711379655123e-07) * real_c(Ce) + 0.0007289549127205142_r * real_c(NB) + -0.1575698071795788_r;
   return std::max(weight,0_r);
}
inline real_t fittedRPDWeightEvaluationFunction(const BlockInfo& blockInfo)
{
   uint_t Pl = blockInfo.numberOfLocalParticles;
   uint_t Pg = blockInfo.numberOfGhostParticles;
   uint_t Sc = blockInfo.numberOfRPDSubCycles;
   real_t cPlPg2 = real_t(2.402288635599054e-05);
   real_t cPl    = 0.00040932622363097144_r;
   real_t cPg    = 0.0007268941363125683_r;
   real_t c      = real_t(2.01883028312316e-19);
   real_t weight = real_c(Sc) * ( cPlPg2 * real_c(Pl+Pg) * real_c(Pl+Pg) + cPl * real_c(Pl) + cPg * real_c(Pg) + c );
   return std::max(weight,0_r);
}
inline real_t fittedCoup1WeightEvaluationFunction(const BlockInfo& blockInfo)
{
   uint_t Ce = blockInfo.numberOfCells;
   uint_t F  = blockInfo.numberOfFluidCells;
   uint_t Pl = blockInfo.numberOfLocalParticles;
   uint_t Pg = blockInfo.numberOfGhostParticles;
   real_t weight = real_t(5.610203409278647e-06) * real_c(Ce) + real_t(-7.257635845636656e-07) * real_c(F) + 0.02049703546054693_r * real_c(Pl) + 0.04248208493809902_r * real_c(Pg) + -0.26609470510074784_r;
   return std::max(weight,0_r);
}
inline real_t fittedCoup2WeightEvaluationFunction(const BlockInfo& blockInfo)
{
   uint_t Ce = blockInfo.numberOfCells;
   uint_t F  = blockInfo.numberOfFluidCells;
   uint_t Pl = blockInfo.numberOfLocalParticles;
   uint_t Pg = blockInfo.numberOfGhostParticles;
   real_t weight = real_t(7.198479654682179e-06) * real_c(Ce) + real_t(1.178247475854302e-06) * real_c(F) + -0.0026401549115124628_r * real_c(Pl) + 0.008459646786179298_r * real_c(Pg) + -0.001077320113275954_r;
   return std::max(weight,0_r);
}
inline real_t fittedTotalWeightEvaluationFunction(const BlockInfo& blockInfo)
{
   return fittedLBMWeightEvaluationFunction(blockInfo) + fittedBHWeightEvaluationFunction(blockInfo) +
          fittedRPDWeightEvaluationFunction(blockInfo) + fittedCoup1WeightEvaluationFunction(blockInfo) +
          fittedCoup2WeightEvaluationFunction(blockInfo);
}

} //namespace amr
} //namespace lbm_mesapd_coupling
} //namespace walberla

