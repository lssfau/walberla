//   SPDX-License-Identifier: GPL-3.0-or-later
//   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

#include "walberla/blockforest/Initialization.h"
#include "walberla/core/mpi/Environment.h"
#include "walberla/v8/data/Boxes.hpp"
#include "walberla/v8/testing/Testutils.hpp"
#include <concepts>
#include <utility>

namespace {
void testBoxesAPI() {
  using namespace walberla;

  auto blocks =
      blockforest::createUniformBlockGrid(2, 2, 2, 4, 4, 4, 1.,
                                          /* oneBlockPerProcess */ false);

  struct A {
    A(uint64_t v) : val{v} {}
    A() = default;

    uint64_t val{13};
  };

  using namespace walberla::v8::data;
  Boxes<A> aBoxes{*blocks};

  for (auto &b : *blocks) {
    A &a = aBoxes.get(b);
    v8::testing::assert_equal(a.val, 13UL);

    a.val = b.getId().getID();
  }

  Boxes<const A> aBoxesConst = aBoxes;

  for (auto &b : *blocks) {
    const A &a = aBoxesConst.get(b);
    v8::testing::assert_equal(a.val, b.getId().getID());
  }

  Boxes<A> aBoxes2{*blocks, A(42UL)};

  for (auto &b : *blocks) {
    A &a = aBoxes2.get(b);
    v8::testing::assert_equal(a.val, 42UL);
  }
}

void testConstCorrectness() {
  struct A {
    A(uint64_t v) : val{v} {}
    A() = default;

    uint64_t val{13};
  };

  using namespace walberla::domain_decomposition;
  using namespace walberla::v8::data;

  using BoxesType = Boxes<A>;
  using ConstBoxesType = Boxes<const A>;

  using BlockRef = IBlock &;
  using ConstBlockRef = const IBlock &;

  static_assert(std::convertible_to<BoxesType, ConstBoxesType>);
  static_assert(!std::convertible_to<ConstBoxesType, BoxesType>);

  static_assert(std::convertible_to<decltype(std::declval<BoxesType &>().get(
                                        std::declval<BlockRef>())),
                                    A &>);
  static_assert(
      !std::convertible_to<decltype(std::declval<ConstBoxesType &>().get(
                               std::declval<BlockRef>())),
                           A &>);
  static_assert(!std::convertible_to<decltype(std::declval<BoxesType &>().get(
                                         std::declval<ConstBlockRef>())),
                                     A &>);
  static_assert(
      !std::convertible_to<decltype(std::declval<ConstBoxesType &>().get(
                               std::declval<ConstBlockRef>())),
                           A &>);
}

} // namespace

int main(int argc, char **argv) {
  walberla::mpi::Environment env{argc, argv};

  return walberla::v8::testing::TestsRunner(
             {
                 {"testBoxesAPI", &testBoxesAPI},
                 {"testConstCorrectness", &testConstCorrectness},
             })
      .run(argc, argv);
}
