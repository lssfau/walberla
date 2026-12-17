//   SPDX-License-Identifier: GPL-3.0-or-later
//   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#pragma once

#include "./Lattice.hpp"
#include "walberla/v8/StencilRanges.hpp"
#include "walberla/v8/halo_exchange/HaloExchange.hpp"
#include "walberla/v8/sweep/ExecutionTags.hpp"
#include "walberla/v8/sweep/Sweeper.hpp"
#include <stdexcept>

namespace walberla::v8::boltzmann {

template <ILattice TLattice, sweep::ExecTag XTag>
class LatticeStreamingPackInfo {
public:
  using LatticeType = TLattice;
  using Stencil = LatticeType::Stencil;
  using value_type = typename LatticeType::value_type;

  explicit LatticeStreamingPackInfo(const LatticeType &lattice)
      : lattice_{lattice} {}

  void pack(const IBlock &srcBlock, stencil::Direction commDir,
            stdlib::span<value_type> buffer, XTag xtag) const {
    const ConstLatticeView srcView{lattice_, srcBlock};

    {
      const CellInterval srcRegion{srcView.slices().borderSlice(commDir, 1)};

      sweep::forAllCells(xtag, srcRegion, [=] WALBERLA_HOST_DEVICE(Cell cell) {
        const Cell rc{cell - srcRegion.min()};

        const auto subdirs = stencil_ranges::subdirections<Stencil>(commDir);
        const size_t valuesPerCell{subdirs.size()};
        const size_t segmentStart{
            valuesPerCell *
            uint_c(rc.x() +
                   cell_idx_c(srcRegion.xSize()) *
                       (rc.y() + cell_idx_c(srcRegion.ySize()) * rc.z()))};

        for (size_t i = 0; i < subdirs.size(); ++i) {
          const auto q = subdirs[i];
          buffer[segmentStart + i] = srcView.post(cell, q, srcView.t() - 1);
        }
      });
    }
  }

  void unpack(IBlock &dstBlock, stencil::Direction commDir,
              stdlib::span<const value_type> buffer, XTag xtag) const {
    const LatticeView dstView{lattice_, dstBlock};
    const CellInterval dstRegion{
        dstView.slices().ghostSlice(stencil::inverseDir[commDir], 1)};

    sweep::forAllCells(xtag, dstRegion, [=] WALBERLA_HOST_DEVICE(Cell cell) {
      const Cell rc{cell - dstRegion.min()};

      const auto subdirs = stencil_ranges::subdirections<Stencil>(commDir);
      const size_t valuesPerCell{subdirs.size()};
      const size_t segmentStart{
          valuesPerCell *
          uint_c(rc.x() +
                 cell_idx_c(dstRegion.xSize()) *
                     (rc.y() + cell_idx_c(dstRegion.ySize()) * rc.z()))};

      for (size_t i = 0; i < subdirs.size(); ++i) {
        const auto q = subdirs[i];
        dstView.post(cell, q, dstView.t() - 1) = buffer[segmentStart + i];
      }
    });
  }

  void localCopy(const IBlock &srcBlock, stencil::Direction commDir,
                 IBlock &dstBlock, XTag xtag) const {
    const ConstLatticeView srcView{lattice_, srcBlock};
    const CellInterval srcRegion{srcView.slices().borderSlice(commDir, 1)};

    const LatticeView dstView{lattice_, dstBlock};
    const CellInterval dstRegion{
        dstView.slices().ghostSlice(stencil::inverseDir[commDir], 1)};

    sweep::forAllCellPairs(
        xtag, srcRegion, dstRegion,
        [=] WALBERLA_HOST_DEVICE(Cell srcCell, Cell dstCell) {
          for (cell_idx_t q : stencil_ranges::subdirections<Stencil>(commDir)) {
            dstView.post(dstCell, q, dstView.t() - 1) =
                srcView.post(srcCell, q, srcView.t() - 1);
          }
        });
  }

  size_t packetSize(stencil::Direction commDir) const {
    size_t numCells{lattice_.slices().borderSlice(commDir, 1).numCells()};
    return numCells * stencil_ranges::subdirections<Stencil>(commDir).size();
  }

private:
  LatticeType lattice_;
};

/**
 * @brief Halo Exchange Synchronizer that communicates only populations moving
 * across block boundaries.
 * @ingroup v8core-boltzmann
 *
 * Register with a `HaloExchange` instance to communicate populations moving
 * across block boundaries.
 *
 * @attention This synchronizer communicates the post-collision populations of a
 * previously concluded collision operation. For this to work correctly invoke
 * the halo exchange procedure immediately after calling `Lattice::advance` on
 * each block.
 *
 * **Example:**
 *
 * ```
 * auto he = HaloExchange::create<Stencil, MemTag>(blocks)
 *             .sync(syncStreamingPdfs(f))
 *             .build();
 *
 * // Collide + Advance
 * for(auto& b: *blocks) { collide(f, b); f.advance(b); }
 *
 * // Halo Exchange immediately after
 * he();
 * ```
 */
template <ILattice TLattice>
  requires(std::same_as<typename TLattice::memory_tag, memtag::stdmem> ||
           std::same_as<typename TLattice::memory_tag, memtag::host>)
auto syncStreamingPdfs(const TLattice &lattice) {
  return LatticeStreamingPackInfo<TLattice, sweep::exectag::Serial>{lattice};
}

#if defined(WALBERLA_BUILD_WITH_GPU_SUPPORT)
template <ILattice TLattice>
  requires(std::same_as<typename TLattice::memory_tag, memtag::device> ||
           std::same_as<typename TLattice::memory_tag, memtag::unified>)
auto syncStreamingPdfs(const TLattice &lattice) {
  return LatticeStreamingPackInfo<TLattice, sweep::exectag::GPU>{lattice};
}
#endif

} // namespace walberla::v8::boltzmann
