//   SPDX-License-Identifier: GPL-3.0-or-later
//   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#pragma once

#include "walberla/blockforest/StructuredBlockForest.h"
#include "walberla/domain_decomposition/BlockDataID.h"
#include <concepts>
#include <type_traits>

namespace walberla::v8::data {

namespace detail {
template <typename T> struct Box {
  //  Blockforest wants block data instances to be comparable. Why? It's a
  //  mystery...
  bool operator==(const Box &other) const { return this == &other; }

  T val_;
};
} // namespace detail

/**
 * @brief System of data boxes storing one instance of data on each block
 * @ingroup v8core-data
 *
 * Use `Boxes` to store and refer to objects of a type `T` associated with
 * each block of a block forest.
 *
 * **Example:**
 *
 * ```
 * using walberla::v8::data;
 *
 * // Create a system of boxes of a custom type `A`:
 * Boxes< A > aBoxes{ *blocks, A() };
 *
 * // Later, access data on each block:
 * for(auto& b : *blocks) {
 *   A& a = aBoxes.get(b);
 * }
 * ```
 *
 * **Const-Correctness:** `Boxes` honors the `const`-qualifier of its type
 * parameter `T` and will only allow non-writing accesses if `T` is `const`. To
 * ensure read-only access, convert a `Boxes` object to a `const` version of
 * itself:
 *
 * ```
 * Boxes< const A > aBoxesConst = aBoxes;
 * ```
 */
template <typename T> class Boxes {
  using BoxType = detail::Box<std::remove_cv_t<T>>;

public:
  using element_type = T;
  using value_type = std::remove_cv_t<element_type>;
  using reference_type = element_type &;
  using const_reference_type = const value_type &;
  static constexpr bool IS_CONST = std::is_const_v<element_type>;

  using IDType =
      std::conditional_t<IS_CONST, domain_decomposition::ConstBlockDataID,
                         domain_decomposition::BlockDataID>;

  //  Non-const to const copy constructor
  template <typename = void>
    requires(IS_CONST)
  Boxes(const Boxes<value_type> &other) : id_{other.id()} {}

  /**
   * @brief Create a box system by default-constructing `T` on each
   * block
   */
  template <typename = void>
    requires(!IS_CONST && std::default_initializable<value_type>)
  Boxes(blockforest::StructuredBlockForest &blocks)
      : id_{blocks.addBlockData<BoxType>(
            [](IBlock *const) { return new BoxType{.val_ = value_type()}; })} {}

  /**
   * @brief Create a box system by copy-constructing instances of `T` from
   * the given `original` on each block
   */
  template <typename = void>
    requires(!IS_CONST)
  Boxes(blockforest::StructuredBlockForest &blocks,
            const value_type &original)
      : id_{blocks.addBlockData<BoxType>([&original](IBlock *const) {
          return new BoxType{.val_ = original};
        })} {}

  /**
   * @brief Retrieve a reference to the data item on the given block
   */
  reference_type get(IBlock &block) const {
    return block.uncheckedFastGetData<BoxType>(id_)->val_;
  }

  /**
   * @brief Retrieve a `const` reference to the data item on the given block
   */
  const_reference_type get(const IBlock &block) const {
    return block.uncheckedFastGetData<BoxType>(id_)->val_;
  }

  IDType id() const { return id_; }

private:
  IDType id_;
};

}; // namespace walberla::v8::data