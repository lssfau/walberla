#pragma once
#include "walberla/core/DataTypes.h"
#include "walberla/core/logging/Logging.h"

#include "walberla/gpu/FieldIndexing.h"

#include "walberla/field/SwapableCompare.h"
#include "walberla/domain_decomposition/BlockDataID.h"
#include "walberla/domain_decomposition/IBlock.h"
#include "walberla/domain_decomposition/StructuredBlockStorage.h"

namespace walberla {

class GameOfLifeSweepCUDA
{
 public:
   GameOfLifeSweepCUDA( BlockDataID gpuFieldSrcID, BlockDataID gpuFieldDstID )
      : gpuFieldSrcID_( gpuFieldSrcID ), gpuFieldDstID_( gpuFieldDstID ){}

   void operator() ( IBlock * block );

 private:
   BlockDataID gpuFieldSrcID_;
   BlockDataID gpuFieldDstID_;
};


__global__ void gameOfLifeKernel(gpu::FieldAccessor<real_t> src, gpu::FieldAccessor<real_t> dst  );


} // namespace walberla
