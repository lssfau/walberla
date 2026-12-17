//   SPDX-License-Identifier: GPL-3.0-or-later
//   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#pragma once

#include <algorithm>
#include <concepts>
#include <type_traits>

#include "walberla/blockforest/StructuredBlockForest.h"
#include "walberla/core/DeviceSupport.h"
#include "walberla/domain_decomposition/IBlock.h"
#include "walberla/stencil/Directions.h"
#include "walberla/v8/Stdlib.hpp"

#include "walberla/v8/data/Boxes.hpp"
#include "walberla/v8/memory/BufferSystem.hpp"
#include "walberla/v8/memory/Field.hpp"
#include "walberla/v8/memory/MemoryTags.hpp"

#include "walberla/field/Layout.h"

#include WALBERLA_STDLIB(array)

namespace walberla::v8::boltzmann {

namespace detail {
template <typename TStencil> struct EsoTwistIndexing {
private:
  static consteval auto _compute_offsets(bool pre) {
    stdlib::array<stdlib::array<cell_idx_t, 3>, TStencil::Q> offsets{};
    const cell_idx_t pre_factor = pre ? -1 : 1;
    for (size_t i = 0; i < TStencil::Q; ++i) {
      const stencil::Direction dir{TStencil::dir[i]};

      offsets[i][0] = std::max({0, pre_factor * stencil::cx[dir]});

      if constexpr (TStencil::D >= 2) {
        offsets[i][1] = std::max({0, pre_factor * stencil::cy[dir]});
      } else {
        offsets[i][1] = 0;
      }

      if constexpr (TStencil::D >= 3) {
        offsets[i][2] = std::max({0, pre_factor * stencil::cz[dir]});
      } else {
        offsets[i][2] = 0;
      }
    }

    return offsets;
  }

  static consteval auto _compute_inverse_idcs() {
    stdlib::array<cell_idx_t, TStencil::Q> inv_idcs{};
    for (size_t i = 0; i < TStencil::Q; ++i) {
      inv_idcs[i] = static_cast<cell_idx_t>(
          TStencil::idx
              [stencil::inverseDir[TStencil::dir[static_cast<size_t>(i)]]]);
    }
    return inv_idcs;
  }

  //  Note:
  //  Offset and inverse index lookup tables must be `consteval` initialized
  //  to work on GPU since we can't access the global arrays of the `stencil`
  //  module in GPU memory

  stdlib::array<stdlib::array<cell_idx_t, 3>, TStencil::Q> offsets_pre_{
      _compute_offsets(true)};
  stdlib::array<stdlib::array<cell_idx_t, 3>, TStencil::Q> offsets_post_{
      _compute_offsets(false)};

  stdlib::array<cell_idx_t, TStencil::Q> inverse_idcs_{_compute_inverse_idcs()};

public:
  constexpr EsoTwistIndexing() = default;

  constexpr stdlib::array<cell_idx_t, 3> offsetsPre(const cell_idx_t f) const {
    return offsets_pre_[static_cast<size_t>(f)];
  }

  constexpr stdlib::array<cell_idx_t, 3> offsetsPost(const cell_idx_t f) const {
    return offsets_post_[static_cast<size_t>(f)];
  }

  constexpr cell_idx_t indexPre(const cell_idx_t f, const cell_idx_t t) const {
    const cell_idx_t is_ts_odd{t & 1};
    const cell_idx_t f_inv{inverse_idcs_[static_cast<size_t>(f)]};
    return f + is_ts_odd * (f_inv - f);
  }

  constexpr cell_idx_t indexPost(const cell_idx_t f, const cell_idx_t t) const {
    const cell_idx_t is_ts_odd{t & 1};
    const cell_idx_t f_inv{inverse_idcs_[static_cast<size_t>(f)]};
    return f_inv + is_ts_odd * (f - f_inv);
  }
};

} // namespace detail

/**
 * @brief LBM Lattice data structure, backed by the Esoteric Twist streaming
 * pattern
 * @ingroup v8core-boltzmann
 *
 * `Lattice` is the primary data structure for lattice Boltzmann simulations,
 * providing storage and streaming for the LBM's discrete populations.
 * The `Lattice` class implements the streaming step as an implicit operation
 * using the Esoteric Twist streaming pattern @cite Geier2017.
 *
 * ### Construction
 * 
 * `Lattice` takes three template parameters: its PDF element type, its underlying
 * LBM velocity set as a stencil type, and a memory tag controlling the placement of
 * its buffers.
 *
 * Create a lattice on an existing blockforest via its constructor:
 *
 * ```
 * Lattice< double, stencil::D3Q19, memtag::host > f{ *blocks };
 * ```
 *
 * ### Access to Populations & Lattice States
 *
 * Use `LatticeView` to access a lattice's populations on any given block.
 * `LatticeView` has accessors for two lattice states: pre-collision and post-collision.
 *
 * Pre-collision accesses are the default; they are written using the call-operator:
 *
 * ```
 * LatticeView fView { f, block };
 * f(cell, i) = // ...
 * ```
 *
 * Use pre-collision accesses to manipulate the pre-collision state of a lattice,
 * or to load the input populations to a collision operator.
 *
 * Post-collision accesses are available via `LatticeView::post` and provide access
 * to a cell's post-collision state. They are mostly used to write back the result of
 * a collision operator:
 *
 * ```
 * f.post(cell, i) = // post-collision value ...
 * ```
 *
 * A lattice in post-collision state is switched to the pre-collision state for the next timestep
 * by calling `Lattice::advance` on each block.
 * This flips the internal Esoteric Twist timestep counter.
 * This is where the streaming step happens; implicitly via the EsoTwist access pattern.
 *
 * @attention Writing to `f.post` will overwrite the cell's pre-collision state.
 * Don't use pre-collision accessors to a cell between writing to `f.post` and calling `Lattice::advance`.
 *
 * ### Halo Exchange
 *
 * Use `boltzmann::syncStreamingPdfs` with a `HaloExchange` synchronizer to communicate
 * populations streaming between blocks.
 *
 * @warning
 * Although `Lattice` supports ghost layers no halo exchange synchronizer
 * for its ghost layers is implemented yet.
 * Through EsoTwist the exchange of streaming populations does not require ghost layers.
 */
template <typename TElement, typename TStencil, memory::MemTag TMemTag>
  requires(std::semiregular<std::remove_cv_t<TElement>>)
class Lattice {
public:
  using Self = Lattice<TElement, TStencil, TMemTag>;

  using element_type = TElement;
  using value_type = std::remove_cv_t<element_type>;
  static constexpr bool IS_CONST = std::is_const_v<element_type>;

  using memory_tag = TMemTag;

  using BufferSystemType = memory::BufferSystem<element_type, 4, memory_tag>;

  using Stencil = TStencil;
  static constexpr size_t D = TStencil::D;
  static constexpr size_t Q = TStencil::Q;
  static constexpr size_t fSize = Q;

  using TimestepBoxes =
      data::Boxes<std::conditional_t<IS_CONST, const cell_idx_t, cell_idx_t>>;

  template <typename = void>
    requires(!IS_CONST)
  Lattice(StructuredBlockForest &blocks, uint_t numGhostLayers = 0,
          value_type initValue = value_type{},
          field::Layout layout = field::Layout::fzyx)
      : numGhostLayers_{numGhostLayers}, layout_{layout},
        bufferSystem_{createBufferSystem(blocks)}, timesteps_(blocks) {
    auto init =
        memory::initializers::BufferInitializer_T<memory_tag, value_type>{
            initValue};

    for (auto &b : blocks) {
      auto bView = bufferSystem_.view(b);
      init(bView);
    }
  }

  template <typename = void>
    requires(IS_CONST)
  Lattice(const Lattice<value_type, Stencil, memory_tag> &other)
      : numGhostLayers_{other.numGhostLayers()}, layout_{other.layout()},
        bufferSystem_{other.bufferSystem()}, timesteps_(other.timesteps_) {}

  size_t numGhostLayers() const { return numGhostLayers_; }

  field::Layout layout() const { return layout_; }

  const BufferSystemType &bufferSystem() const { return bufferSystem_; }

  memory::FieldSlices slices() const {
    const auto &indexing = bufferSystem_.indexing();
    std::array<size_t, 3> fieldShape{indexing.shape()[0], indexing.shape()[1],
                                     indexing.shape()[2]};
    return {fieldShape, numGhostLayers_};
  }

  cell_idx_t timestep(const IBlock &block) const {
    return timesteps_.get(block);
  }

  /**
   * @brief Advance the timestep counter of this lattice on the given block.
   *
   * Move to the next Esoteric Twist pre-collision state by incrementing the
   * time step modulus. Call this function immediately after a collision
   * operation to facilitate the streaming step.
   */
  template <typename = void>
    requires(!IS_CONST)
  void advance(IBlock &block) {
    cell_idx_t &ts = timesteps_.get(block);
    ts = (ts + 1) & 1;
  }

private:
  size_t numGhostLayers_;
  field::Layout layout_;
  BufferSystemType bufferSystem_;
  TimestepBoxes timesteps_;

  BufferSystemType createBufferSystem(StructuredBlockForest &blocks);
};

/**
 * @brief Interface concept for `boltzmann::Lattice`
 * @ingroup v8core-boltzmann
 *
 * Use this concept to constrain type parameters to instantiations of
 * `boltzmann::Lattice`.
 */
template <typename TLattice>
concept ILattice =
    std::same_as<TLattice, Lattice<typename TLattice::element_type,
                                   typename TLattice::Stencil,
                                   typename TLattice::memory_tag>>;

template <typename TElement, typename TStencil, memory::MemTag TMemTag>
  requires(std::semiregular<std::remove_cv_t<TElement>>)
inline typename Lattice<TElement, TStencil, TMemTag>::BufferSystemType
Lattice<TElement, TStencil, TMemTag>::createBufferSystem(
    StructuredBlockForest &blocks) {
  constexpr size_t RANK{4};

  const stdlib::array<size_t, RANK> shape{
      blocks.getNumberOfXCellsPerBlock(),
      blocks.getNumberOfYCellsPerBlock(),
      blocks.getNumberOfZCellsPerBlock(),
      Q,
  };

  const stdlib::array<size_t, RANK> allocShape{
      shape[0] + 2 * numGhostLayers_ + 1,
      shape[1] + 2 * numGhostLayers_ + 1,
      shape[2] + 2 * numGhostLayers_ + 1,
      Q,
  };

  const stdlib::array<size_t, RANK> offsets{
      numGhostLayers_,
      numGhostLayers_,
      numGhostLayers_,
      0,
  };

  stdlib::array<size_t, RANK> linearizationOrder{};
  bool addPaddingForAlignment{false};

  switch (layout_) {
  case field::fzyx: {
    linearizationOrder = {0, 1, 2, 3};
    addPaddingForAlignment = true;
    break;
  }

  case field::zyxf: {
    linearizationOrder = {3, 0, 1, 2};
    addPaddingForAlignment = false;
    break;
  }
  }

  return BufferSystemType::create(blocks, shape)
      .allocShape(allocShape)
      .allocOffsets(offsets)
      .linearizationOrder(linearizationOrder)
      .addLinePaddingForAlignment(addPaddingForAlignment)
      .build();
}

/**
 * @brief View into a Lattice
 * @ingroup v8core-boltzmann
 *
 * @warning This view reflects the Lattice timestep state *at the time of its
 * creation*. Calls to `Lattice::advance` will not change the view's timestep
 * counter. To reflect an updated lattice state, either create a new view
 * or set the explicit timestep paramter to `LatticeView::operator()` and
 * `LatticeView::post`.
 *
 */
template <typename TElement, typename TStencil, memory::MemTag TMemTag>
  requires(std::semiregular<std::remove_cv_t<TElement>>)
class LatticeView {
public:
  using element_type = TElement;
  using value_type = std::remove_cv_t<element_type>;
  using reference_type = element_type &;
  using memory_tag = TMemTag;

  static constexpr bool IS_CONST = std::is_const_v<element_type>;

  using Stencil = TStencil;
  static constexpr size_t D = TStencil::D;
  static constexpr size_t Q = TStencil::Q;

  static constexpr size_t F_SIZE = Q;

  using BufferViewType = memory::BufferView<element_type, 4, memory_tag>;

  using NonConstLatticeType = Lattice<value_type, Stencil, memory_tag>;
  using ConstLatticeType = Lattice<const value_type, Stencil, memory_tag>;

  WALBERLA_HOST LatticeView(const NonConstLatticeType &lat, IBlock &block)
      : LatticeView(lat.bufferSystem().view(block), lat.numGhostLayers(),
                    lat.layout(), lat.timestep(block)) {}

  template <typename = void>
    requires(IS_CONST)
  WALBERLA_HOST LatticeView(const NonConstLatticeType &lat, const IBlock &block)
      : LatticeView(lat.bufferSystem().view(block), lat.numGhostLayers(),
                    lat.layout(), lat.timestep(block)) {}

  template <typename = void>
    requires(IS_CONST)
  WALBERLA_HOST LatticeView(const ConstLatticeType &lat, const IBlock &block)
      : LatticeView(lat.bufferSystem().view(block), lat.numGhostLayers(),
                    lat.layout(), lat.timestep(block)) {}

  WALBERLA_HOST_DEVICE size_t numGhostLayers() const { return numGhostLayers_; }

  WALBERLA_HOST_DEVICE field::Layout layout() const { return layout_; }

  WALBERLA_HOST_DEVICE const BufferViewType &bufferView() const {
    return bufferView_;
  }

  WALBERLA_HOST_DEVICE stdlib::span<const size_t, BufferViewType::RANK>
  shape() const {
    return bufferView_.shape();
  }

  WALBERLA_HOST_DEVICE stdlib::span<const size_t, BufferViewType::RANK>
  allocShape() const {
    return bufferView_.allocShape();
  }

  WALBERLA_HOST_DEVICE stdlib::span<const size_t, BufferViewType::RANK>
  allocOffsets() const {
    return bufferView_.allocOffsets();
  }

  WALBERLA_HOST_DEVICE stdlib::span<const size_t, BufferViewType::RANK>
  strides() const {
    return bufferView_.strides();
  }

  WALBERLA_HOST memory::FieldSlices slices() const {
    const auto &indexing = bufferView_.indexing();
    std::array<size_t, 3> fieldShape{indexing.shape()[0], indexing.shape()[1],
                                     indexing.shape()[2]};
    return {fieldShape, numGhostLayers_};
  }

  WALBERLA_HOST_DEVICE
  cell_idx_t timestep() const { return timestep_; }

  WALBERLA_HOST_DEVICE
  cell_idx_t t() const { return timestep_; }

  WALBERLA_HOST_DEVICE
  reference_type operator()(Cell c, cell_idx_t f) const {
    return (*this)(c.x(), c.y(), c.z(), f, timestep());
  }

  WALBERLA_HOST_DEVICE
  reference_type operator()(Cell c, cell_idx_t f, cell_idx_t timestep) const {
    return (*this)(c.x(), c.y(), c.z(), f, timestep);
  }

  WALBERLA_HOST_DEVICE
  reference_type operator()(cell_idx_t x, cell_idx_t y, cell_idx_t z,
                            cell_idx_t f) const {
    return (*this)(x, y, z, f, timestep());
  }

  WALBERLA_HOST_DEVICE
  reference_type operator()(cell_idx_t x, cell_idx_t y, cell_idx_t z,
                            cell_idx_t f, cell_idx_t timestep) const {
    constexpr detail::EsoTwistIndexing<Stencil> etIndexing;

    const cell_idx_t fEffective{etIndexing.indexPre(f, timestep)};
    const auto offsets{etIndexing.offsetsPre(f)};
    return bufferView_(x + offsets[0], y + offsets[1], z + offsets[2],
                       fEffective);
  }

  WALBERLA_HOST_DEVICE
  reference_type post(Cell c, cell_idx_t f) const {
    return post(c.x(), c.y(), c.z(), f, timestep());
  }

  WALBERLA_HOST_DEVICE
  reference_type post(Cell c, cell_idx_t f, cell_idx_t timestep) const {
    return post(c.x(), c.y(), c.z(), f, timestep);
  }

  WALBERLA_HOST_DEVICE
  reference_type post(cell_idx_t x, cell_idx_t y, cell_idx_t z,
                      cell_idx_t f) const {
    return post(x, y, z, f, timestep());
  }

  WALBERLA_HOST_DEVICE
  reference_type post(cell_idx_t x, cell_idx_t y, cell_idx_t z, cell_idx_t f,
                      cell_idx_t timestep) const {
    constexpr detail::EsoTwistIndexing<Stencil> etIndexing;

    const cell_idx_t fEffective{etIndexing.indexPost(f, timestep)};
    const auto offsets{etIndexing.offsetsPost(f)};
    return bufferView_(x + offsets[0], y + offsets[1], z + offsets[2],
                       fEffective);
  }

private:
  LatticeView(BufferViewType bufferView, size_t numGhostLayers,
              field::Layout layout, cell_idx_t timestep)
      : bufferView_{std::move(bufferView)}, numGhostLayers_{numGhostLayers},
        layout_{layout}, timestep_(timestep) {}

  BufferViewType bufferView_;
  size_t numGhostLayers_;
  field::Layout layout_;
  cell_idx_t timestep_;
};

/**
 * @brief Interface concept for `boltzmann::LatticeView`
 * @ingroup v8core-boltzmann
 *
 * Use this concept to constrain type parameters to instantiations of
 * `boltzmann::LatticeView`.
 */
template <typename TView>
concept ILatticeView = std::same_as<
    TView, LatticeView<typename TView::element_type, typename TView::Stencil,
                       typename TView::memory_tag>>;

template <std::semiregular TValue, typename TStencil, memory::MemTag TMemTag>
using ConstLatticeView = LatticeView<const TValue, TStencil, TMemTag>;

// View type aliases

template <ILattice TLattice>
using LatticeViewType =
    LatticeView<typename TLattice::element_type, typename TLattice::Stencil,
                typename TLattice::memory_tag>;

template <ILattice TLattice>
using ConstLatticeViewType =
    LatticeView<const typename TLattice::value_type, typename TLattice::Stencil,
                typename TLattice::memory_tag>;

// Deduction Guides for LatticeView

template <typename LatticeType>
LatticeView(const LatticeType &, IBlock &)
    -> LatticeView<typename LatticeType::element_type,
                   typename LatticeType::Stencil,
                   typename LatticeType::memory_tag>;

template <typename LatticeType>
LatticeView(const LatticeType &, const IBlock &)
    -> LatticeView<const typename LatticeType::value_type,
                   typename LatticeType::Stencil,
                   typename LatticeType::memory_tag>;

} // namespace walberla::v8::boltzmann
