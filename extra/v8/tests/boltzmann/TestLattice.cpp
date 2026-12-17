//   SPDX-License-Identifier: GPL-3.0-or-later
//   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#include "walberla/blockforest/Initialization.h"
#include "walberla/core/math/IntegerFactorization.h"
#include "walberla/core/mpi/Environment.h"
#include "walberla/field/Layout.h"
#include "walberla/stencil/D3Q19.h"
#include "walberla/v8/boltzmann/Lattice.hpp"
#include "walberla/v8/boltzmann/LatticePackInfo.hpp"
#include "walberla/v8/domain/GridGeometry.hpp"
#include "walberla/v8/memory/MemoryTags.hpp"
#include "walberla/v8/sweep/ExecutionTags.hpp"
#include "walberla/v8/sweep/Sweeper.hpp"
#include "walberla/v8/testing/Testutils.hpp"
#include <type_traits>

namespace {

using namespace walberla;

void testLatticeAPI() {
  auto blocks =
      blockforest::createUniformBlockGrid(2, 2, 2, 4, 6, 8, 1.,
                                          /* oneBlockPerProcess */ false);

  using namespace v8::boltzmann;

  {

    Lattice<double, stencil::D3Q19, v8::memtag::host> f{*blocks};

    v8::testing::assert_equal(f.numGhostLayers(), size_t{0});
    v8::testing::assert_equal(f.layout(), field::Layout::fzyx);

    for (auto &b : *blocks) {
      auto t = f.timestep(b);
      v8::testing::assert_equal(t, cell_idx_t{0});

      f.advance(b);
      v8::testing::assert_equal(f.timestep(b), cell_idx_t{1});

      f.advance(b);
      v8::testing::assert_equal(f.timestep(b), cell_idx_t{0});
    }
  }

  //  Check buffer system setup
  {
    //  ZYXF, no ghost layers
    Lattice<double, stencil::D3Q19, v8::memtag::host> f{*blocks, 0, 0.,
                                                        field::zyxf};
    auto bsys = f.bufferSystem();
    auto bIndexing = bsys.indexing();

    v8::testing::assert_range_equal(
        bIndexing.shape(),
        std::array{size_t{4}, size_t{6}, size_t{8}, size_t{19}});

    // Check that EsoTwist padding is part of allocated region (+ padding for
    // alignment in x direction)
    v8::testing::assert_range_equal(
        bIndexing.allocShape(),
        std::array{size_t{5}, size_t{7}, size_t{9}, size_t{19}});
  }

  {
    //  FZYX, one ghost layer
    Lattice<double, stencil::D3Q19, v8::memtag::stdmem > f{*blocks, 1, 0.,
                                                        field::fzyx};
    auto bsys = f.bufferSystem();
    auto bIndexing = bsys.indexing();

    v8::testing::assert_range_equal(
        bIndexing.shape(),
        std::array{size_t{4}, size_t{6}, size_t{8}, size_t{19}});

    // Check that EsoTwist padding is part of allocated region (+ padding for
    // alignment in x direction)
    v8::testing::assert_range_equal(
        bIndexing.allocShape(),
        std::array{size_t{7}, size_t{9}, size_t{11}, size_t{19}});
  }

  {
    //  ZYXF, two ghost layers
    Lattice<double, stencil::D3Q19, v8::memtag::host> f{*blocks, 2, 0.,
                                                        field::zyxf};
    auto bsys = f.bufferSystem();
    auto bIndexing = bsys.indexing();

    v8::testing::assert_range_equal(
        bIndexing.allocShape(),
        std::array{size_t{9}, size_t{11}, size_t{13}, size_t{19}});
  }
}

void testStreaming() {
  using namespace v8;
  using namespace v8::boltzmann;

  using memtag_t =
      std::conditional_t<memtag::has_gpu, memtag::unified, memtag::host>;
  using Stencil = stencil::D3Q19;
  using Lattice_T = Lattice<uint64_t, Stencil, memtag_t>;

  using comm_memtag_t =
      std::conditional_t<memtag::has_gpu, memtag::device, memtag::host>;

  static_assert(walberla::v8::halo_exchange::packinfo_interface::IPackInfo<
                LatticeStreamingPackInfo<Lattice_T, exectag::Serial>,
                exectag::Serial>);

  mpi::MPIManager::instance()->useWorldComm();

  Vector3<size_t> numBlocks =
      math::getFactors3D(uint_c(mpi::MPIManager::instance()->numProcesses()));
  auto blocks = blockforest::createUniformBlockGrid(
      numBlocks[0], numBlocks[1], numBlocks[2], 4, 4, 4, 1.,
      /* oneBlockPerProcess */
      true,
      /* periodic */ true, true, true);

  Lattice_T f{*blocks};

  auto he = HaloExchange::create<Stencil, comm_memtag_t>(blocks)
                .sync(syncStreamingPdfs(f))
                .build();

  using XTag = std::conditional_t<v8::exectag::has_gpu, v8::exectag::GPU,
                                  v8::exectag::Serial>;
  auto xtag = XTag{};

  auto cellCode = [] WALBERLA_HOST_DEVICE(Cell c, cell_idx_t i) -> uint64_t {
    return (static_cast<uint64_t>(c.z()) << 24) | //
           (static_cast<uint64_t>(c.y()) << 16) | //
           (static_cast<uint64_t>(c.x()) << 8) |  //
           static_cast<uint64_t>(i);
  };

  for (auto &b : *blocks) {

    LatticeView fView{f, b};
    const domain::BlockGeometry bGeom{*blocks, b};

    sweep::forAllCells(xtag, *blocks, [=] WALBERLA_HOST_DEVICE(Cell c) {
      const Cell cGlobal = bGeom.local2global(c);

      for (cell_idx_t q = 0; q < cell_idx_c(Stencil::Q); ++q) {
        fView.post(c, q) = cellCode(cGlobal, q);
      }
    });

    f.advance(b);
  }

  xtag.sync();
  he();

  const domain::BlockforestGeometry bfGeom{*blocks};

  for (auto &b : *blocks) {
    LatticeView fView{f, b};
    const domain::BlockGeometry bGeom{*blocks, b};

    sweep::forAllCells(v8::exectag::Serial{}, *blocks, [=](Cell c) {
      const Cell cGlobal = bGeom.local2global(c);

      for (cell_idx_t q = 0; q < cell_idx_c(Stencil::Q); ++q) {
        const stencil::Direction dir{Stencil::dir[static_cast<size_t>(q)]};
        const Cell srcCell = bfGeom.periodicWrap(cGlobal - dir);
        v8::testing::assert_equal(fView(c, q), cellCode(srcCell, q));
      }
    });
  }

  //  Perform another streaming step and check again
  for (auto &b : *blocks) {

    LatticeView fView{f, b};

    sweep::forAllCells(xtag, *blocks, [=] WALBERLA_HOST_DEVICE(Cell c) {
      stdlib::array< uint64_t , Stencil::Q > pdfs;

      for (size_t q = 0; q < Stencil::Q; ++q) {
        pdfs[q] = fView(c, cell_idx_c(q));
      }

      for (size_t q = 0; q < Stencil::Q; ++q) {
        fView.post(c, cell_idx_c(q)) = pdfs[q];
      }
    });

    f.advance(b);
  }

  xtag.sync();
  he();

  for (auto &b : *blocks) {
    LatticeView fView{f, b};
    const domain::BlockGeometry bGeom{*blocks, b};

    sweep::forAllCells(v8::exectag::Serial{}, *blocks, [=](Cell c) {
      const Cell cGlobal = bGeom.local2global(c);

      for (cell_idx_t q = 0; q < cell_idx_c(Stencil::Q); ++q) {
        const stencil::Direction dir{Stencil::dir[static_cast<size_t>(q)]};
        const Cell srcCell = bfGeom.periodicWrap(cGlobal - dir - dir);
        v8::testing::assert_equal(fView(c, q), cellCode(srcCell, q));
      }
    });
  }
}

} // namespace

int main(int argc, char **argv) {
  walberla::mpi::Environment env{argc, argv};

  return walberla::v8::testing::TestsRunner(
             {
                 {"testLatticeAPI", &testLatticeAPI},
                 {"testStreaming", &testStreaming},
             })
      .run(argc, argv);
}
