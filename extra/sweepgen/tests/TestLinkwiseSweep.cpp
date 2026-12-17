#include "walberla/blockforest/Initialization.h"
#include "walberla/core/DataTypes.h"
#include "walberla/core/mpi/Environment.h"
#include "walberla/field/AddToStorage.h"
#include "walberla/field/FlagField.h"
#include "walberla/field/FlagUID.h"
#include "walberla/stencil/D2Q9.h"
#include "walberla/stencil/D3Q19.h"
#include "walberla/v8/Testing.hpp"
#include "walberla/v8/memory/MemoryTags.hpp"
#include "walberla/v8/sweep/ExecutionTags.hpp"
#include "walberla/v8/sweep/Sweeper.hpp"
#include "walberla/v8/testing/Testutils.hpp"

#include "gen/TestLinkwiseSweep.hpp"

namespace {
using namespace walberla;
using namespace walberla::v8;
using namespace walberla::v8::boltzmann;

void test2DOperator() {
  using Lattice_T = Lattice<int64_t, stencil::D2Q9, memtag::host>;
  using FlagField_T = field::FlagField<uint8_t>;

  auto blocks =
      blockforest::createUniformBlockGrid(1, 1, 1, 4, 4, 1, real_t{1.0}, true);

  Lattice_T f{*blocks, 1, 0};
  auto flagsId = field::addFlagFieldToStorage<FlagField_T>(blocks, "flags");

  const field::FlagUID boundaryId{ "boundary" };
  const field::FlagUID fluidId{ "fluid" };

  for (auto &b : *blocks) {
    auto &flags = *b.getData<FlagField_T>(flagsId);
    flags.registerFlag(fluidId);
    flags.registerFlag(boundaryId);

    sweep::forAllCells(exectag::Serial{}, *blocks, [&](Cell c) {
      for (cell_idx_t q = 0; q < cell_idx_c(Lattice_T::Q); ++q) {
        if (c == Cell{1, 1, 0}) {
          field::addFlag(flags(c), flags.getFlag(boundaryId));
        } else {
          field::addFlag(flags(c), flags.getFlag(fluidId));
        }
      }
    });
  }

  auto set = gen::test_2d_operator::set_sparseFactory{blocks, f}
                 .fromFlagField<FlagField_T>(flagsId, boundaryId, fluidId);

  for (auto &b : *blocks) {
    set(&b);
    f.advance(b);
    LatticeView fView{f, b};

    sweep::forAllCells(exectag::Serial{}, *blocks, [&](Cell c) {
      for (cell_idx_t q = 0; q < cell_idx_c(Lattice_T::Q); ++q) {
        if (c == Cell{1, 1, 0}) {
          testing::assert_equal(fView(c, q), int64_t{q});
        } else {
          testing::assert_equal(fView(c, q), int64_t{0});
        }
      }
    });
  }
}

void test3DOperator() {
  using Lattice_T = Lattice<int64_t, stencil::D3Q19, memtag::host>;
  using FlagField_T = field::FlagField<uint8_t>;

  auto blocks =
      blockforest::createUniformBlockGrid(1, 1, 1, 4, 4, 4, real_t{1.0}, true);

  Lattice_T f{*blocks, 1, 0};
  auto flagsId = field::addFlagFieldToStorage<FlagField_T>(blocks, "flags");

  const field::FlagUID boundaryId{ "boundary" };
  const field::FlagUID fluidId{ "fluid" };

  for (auto &b : *blocks) {
    auto &flags = *b.getData<FlagField_T>(flagsId);
    flags.registerFlag(fluidId);
    flags.registerFlag(boundaryId);

    sweep::forAllCells(exectag::Serial{}, *blocks, [&](Cell c) {
      for (cell_idx_t q = 0; q < cell_idx_c(Lattice_T::Q); ++q) {
        if (c == Cell{1, 1, 1}) {
          field::addFlag(flags(c), flags.getFlag(boundaryId));
        } else {
          field::addFlag(flags(c), flags.getFlag(fluidId));
        }
      }
    });
  }

  auto set = gen::test_3d_operator::set_sparseFactory{blocks, f}
                 .fromFlagField<FlagField_T>(flagsId, boundaryId, fluidId);

  for (auto &b : *blocks) {
    set(&b);
    f.advance(b);
    LatticeView fView{f, b};

    sweep::forAllCells(exectag::Serial{}, *blocks, [&](Cell c) {
      for (cell_idx_t q = 0; q < cell_idx_c(Lattice_T::Q); ++q) {
        if (c == Cell{1, 1, 1}) {
          testing::assert_equal(fView(c, q), int64_t{q});
        } else {
          testing::assert_equal(fView(c, q), int64_t{0});
        }
      }
    });
  }
}

} // namespace

int main(int argc, char **argv) {
  walberla::mpi::Environment env{argc, argv};

  return walberla::v8::testing::TestsRunner( //
             {
                 {"test2DOperator", &test2DOperator},
                 {"test3DOperator", &test3DOperator}
             })
      .run(argc, argv);
}
