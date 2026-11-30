#include "walberla/blockforest/all.h"

#include "walberla/core/all.h"

#include "walberla/field/all.h"

#include "gen/GeometryKernels.hpp"
#include "walberla/v8/Sweep.hpp"

#include "walberla/v8/Testing.hpp"
#include "walberla/v8/testing/Testutils.hpp"

using namespace walberla;
using namespace walberla::v8;

using Int64Field = field::GhostLayerField< int64_t, 3 >;
using RealField  = field::GhostLayerField< double, 3 >;

int main(int argc, char** argv)
{
   Environment env{ argc, argv };

   auto blocks = blockforest::createUniformBlockGrid(2, 2, 2, 4, 4, 4, real_c(1.2));

   auto intFieldId  = field::addToStorage< Int64Field >(blocks, "intField");
   auto realFieldId = field::addToStorage< RealField >(blocks, "realField");

   sweep::SerialSweeper sweeper{ blocks };

   {
      CellCentersGlobal cellCenters{ blocks, realFieldId };
      sweeper.sweep(cellCenters);

      sweeper.sweep([&](IBlock& block) {
         RealField& outp = *block.getData< RealField >(realFieldId);
         sweeper.forAllCells([&](Cell c) {
            Vector3< double > desired = blocks->getBlockLocalCellCenter(block, c);

            testing::assert_close(outp.get(c, 0), desired[0]);
            testing::assert_close(outp.get(c, 1), desired[1]);
            testing::assert_close(outp.get(c, 2), desired[2]);
         });
      });
   }

   {
      CellCentersLocal cellCenters{ blocks, realFieldId };
      sweeper.sweep(cellCenters);

      sweeper.sweep([&](IBlock& block) {
         RealField& outp = *block.getData< RealField >(realFieldId);
         AABB blockAbb = block.getAABB();
         sweeper.forAllCells([&](Cell c) {
            Vector3< double > desired = blocks->getBlockLocalCellCenter(block, c) - blockAbb.min();

            testing::assert_close(outp.get(c, 0), desired[0]);
            testing::assert_close(outp.get(c, 1), desired[1]);
            testing::assert_close(outp.get(c, 2), desired[2]);
         });
      });
   }

   {
    CellIndicesLocal localIndices{ intFieldId };
      sweeper.sweep(localIndices);

      sweeper.sweep([&](IBlock& block) {
         Int64Field& outp = *block.getData< Int64Field >(intFieldId);
         sweeper.forAllCells([&](Cell c) {
            testing::assert_equal(outp.get(c, 0), int64_t{c[0]});
            testing::assert_equal(outp.get(c, 1), int64_t{c[1]});
            testing::assert_equal(outp.get(c, 2), int64_t{c[2]});
         });
      });
   }

   {
    CellIndicesGlobal glocalIndices{ blocks, intFieldId };
      sweeper.sweep(glocalIndices);

      sweeper.sweep([&](IBlock& block) {
         Int64Field& outp = *block.getData< Int64Field >(intFieldId);
         sweeper.forAllCells([&](Cell c) {
            Cell globalCell{ c };
            blocks->transformBlockLocalToGlobalCell(globalCell, block);

            testing::assert_equal(outp.get(c, 0), int64_t{globalCell[0]});
            testing::assert_equal(outp.get(c, 1), int64_t{globalCell[1]});
            testing::assert_equal(outp.get(c, 2), int64_t{globalCell[2]});
         });
      });
   }

   /* The same with cell intervals */

   CellInterval ci { Cell {1, 2, 1}, Cell (3, 3, 2) };

   {
      CellCentersGlobal cellCenters{ blocks, realFieldId };
      sweeper.sweep([&](IBlock * b){ cellCenters.runOnCellInterval(b, ci); });

      sweeper.sweep([&](IBlock& block) {
         RealField& outp = *block.getData< RealField >(realFieldId);
         sweep::forAllCells(sweep::exectag::Serial{}, ci, [&](Cell c) {
            Vector3< double > desired = blocks->getBlockLocalCellCenter(block, c);

            testing::assert_close(outp.get(c, 0), desired[0]);
            testing::assert_close(outp.get(c, 1), desired[1]);
            testing::assert_close(outp.get(c, 2), desired[2]);
         });
      });
   }

   {
      CellCentersLocal cellCenters{ blocks, realFieldId };
      sweeper.sweep([&](IBlock * b){ cellCenters.runOnCellInterval(b, ci); });

      sweeper.sweep([&](IBlock& block) {
         RealField& outp = *block.getData< RealField >(realFieldId);
         AABB blockAbb = block.getAABB();
         sweep::forAllCells(sweep::exectag::Serial{}, ci, [&](Cell c) {
            Vector3< double > desired = blocks->getBlockLocalCellCenter(block, c) - blockAbb.min();

            testing::assert_close(outp.get(c, 0), desired[0]);
            testing::assert_close(outp.get(c, 1), desired[1]);
            testing::assert_close(outp.get(c, 2), desired[2]);
         });
      });
   }

   {
    CellIndicesLocal localIndices{ intFieldId };
      sweeper.sweep([&](IBlock * b){ localIndices.runOnCellInterval(b, ci); });

      sweeper.sweep([&](IBlock& block) {
         Int64Field& outp = *block.getData< Int64Field >(intFieldId);
         sweep::forAllCells(sweep::exectag::Serial{}, ci, [&](Cell c) {
            testing::assert_equal(outp.get(c, 0), int64_t{c[0]});
            testing::assert_equal(outp.get(c, 1), int64_t{c[1]});
            testing::assert_equal(outp.get(c, 2), int64_t{c[2]});
         });
      });
   }

   {
    CellIndicesGlobal glocalIndices{ blocks, intFieldId };
    sweeper.sweep([&](IBlock * b){ glocalIndices.runOnCellInterval(b, ci); });

      sweeper.sweep([&](IBlock& block) {
         Int64Field& outp = *block.getData< Int64Field >(intFieldId);
         sweep::forAllCells(sweep::exectag::Serial{}, ci, [&](Cell c) {
            Cell globalCell{ c };
            blocks->transformBlockLocalToGlobalCell(globalCell, block);

            testing::assert_equal(outp.get(c, 0), int64_t{globalCell[0]});
            testing::assert_equal(outp.get(c, 1), int64_t{globalCell[1]});
            testing::assert_equal(outp.get(c, 2), int64_t{globalCell[2]});
         });
      });
   }

   return EXIT_SUCCESS;
}