#include <debug.h>
#include <matpack.h>
#include <matpack_mdspan_helpers_eigen.h>

#include <algorithm>
#include <complex>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <ranges>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace matpack {
static_assert(std::random_access_iterator<left_mditer<strided_view_t<Numeric, 1>>>);
static_assert(std::random_access_iterator<left_mditer<strided_view_t<Numeric, 2>>>);
static_assert(std::random_access_iterator<left_mditer<strided_view_t<Numeric, 9>>>);
static_assert(std::random_access_iterator<elemwise_mditer<strided_view_t<Numeric, 1>>>);
static_assert(std::random_access_iterator<elemwise_mditer<strided_view_t<Numeric, 2>>>);
static_assert(std::random_access_iterator<elemwise_mditer<strided_view_t<Numeric, 9>>>);

static_assert(strided_view_t<Numeric, 10>::is_strided);
static_assert(not strided_view_t<Numeric, 10>::is_const);
static_assert(strided_view_t<const Numeric, 10>::is_const);
static_assert(not strided_view_t<Numeric, 10>::is_exhaustive);
static_assert(strided_view_t<Numeric, 10>::is_unique);

static_assert(std::random_access_iterator<left_mditer<view_t<Numeric, 1>>>);
static_assert(std::random_access_iterator<left_mditer<view_t<Numeric, 2>>>);
static_assert(std::random_access_iterator<left_mditer<view_t<Numeric, 9>>>);
static_assert(std::random_access_iterator<elemwise_mditer<view_t<Numeric, 1>>>);
static_assert(std::random_access_iterator<elemwise_mditer<view_t<Numeric, 2>>>);
static_assert(std::random_access_iterator<elemwise_mditer<view_t<Numeric, 9>>>);

static_assert(view_t<Numeric, 10>::is_strided);
static_assert(not view_t<Numeric, 10>::is_const);
static_assert(view_t<const Numeric, 10>::is_const);
static_assert(view_t<Numeric, 10>::is_exhaustive);
static_assert(view_t<Numeric, 10>::is_unique);

// Const views and const data give const views only, also by explicit construction
static_assert(not std::is_constructible_v<view_t<Numeric, 2>, const view_t<Numeric, 2>&>);
static_assert(not std::is_constructible_v<view_t<Numeric, 2>, const data_t<Numeric, 2>&>);
static_assert(not std::is_constructible_v<strided_view_t<Numeric, 2>, const strided_view_t<Numeric, 2>&>);
static_assert(not std::is_constructible_v<strided_view_t<Numeric, 2>, const view_t<Numeric, 2>&>);
static_assert(not std::is_constructible_v<strided_view_t<Numeric, 2>, const data_t<Numeric, 2>&>);
static_assert(std::is_convertible_v<const view_t<Numeric, 2>&, view_t<const Numeric, 2>>);
static_assert(std::is_convertible_v<const data_t<Numeric, 2>&, view_t<const Numeric, 2>>);
static_assert(std::is_convertible_v<const strided_view_t<Numeric, 2>&, strided_view_t<const Numeric, 2>>);
static_assert(std::is_convertible_v<const view_t<Numeric, 2>&, strided_view_t<const Numeric, 2>>);

// Mutable views and data give mutable views
static_assert(std::is_convertible_v<view_t<Numeric, 2>&, view_t<Numeric, 2>>);
static_assert(std::is_convertible_v<data_t<Numeric, 2>&, view_t<Numeric, 2>>);
static_assert(std::is_convertible_v<strided_view_t<Numeric, 2>&, strided_view_t<Numeric, 2>>);
static_assert(std::is_convertible_v<view_t<Numeric, 2>&, strided_view_t<Numeric, 2>>);
static_assert(std::is_convertible_v<data_t<Numeric, 2>&, strided_view_t<Numeric, 2>>);

// Views copy and move trivially, like std::span
static_assert(std::is_trivially_constructible_v<view_t<Numeric, 2>, view_t<Numeric, 2>&>);
static_assert(std::is_trivially_move_constructible_v<view_t<Numeric, 2>>);
static_assert(std::is_trivially_copy_constructible_v<view_t<const Numeric, 2>>);
static_assert(std::is_trivially_constructible_v<strided_view_t<Numeric, 2>, strided_view_t<Numeric, 2>&>);
static_assert(std::is_trivially_move_constructible_v<strided_view_t<Numeric, 2>>);
static_assert(std::is_trivially_copy_constructible_v<strided_view_t<const Numeric, 2>>);
}  // namespace matpack
namespace {
void test_type_access() {
  using matpack::left_mdsel_t;
  using matpack::strided_view_t;
  using matpack::view_t;

  // selection routines

  // 1

  {
    static_assert(std::same_as<left_mdsel_t<int, 1, true, int>, int&>);
    static_assert(std::same_as<left_mdsel_t<const int, 1, true, int>, const int&>);

    static_assert(std::same_as<left_mdsel_t<int, 1, true, Range>, view_t<int, 1>>);
    static_assert(std::same_as<left_mdsel_t<const int, 1, true, Range>, view_t<const int, 1>>);

    static_assert(std::same_as<left_mdsel_t<int, 1, true, StridedRange>, strided_view_t<int, 1>>);
    static_assert(std::same_as<left_mdsel_t<const int, 1, true, StridedRange>, strided_view_t<const int, 1>>);

    static_assert(std::same_as<left_mdsel_t<int, 1, true, Joker>, view_t<int, 1>>);
    static_assert(std::same_as<left_mdsel_t<const int, 1, true, Joker>, view_t<const int, 1>>);
  }

  // 2

  {
    static_assert(std::same_as<left_mdsel_t<const int, 2, true, int, int>, const int&>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, int, int>, int&>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, int, Joker>, view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, int, Joker>, view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, int, Range>, view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, int, Range>, view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, int, StridedRange>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, int, StridedRange>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Joker, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Joker, int>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Joker, Joker>, view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Joker, Joker>, view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Joker, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Joker, Range>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Joker, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Joker, StridedRange>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Range, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Range, int>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Range, Joker>, view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Range, Joker>, view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Range, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Range, Range>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, Range, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, Range, StridedRange>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, StridedRange, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, StridedRange, int>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, StridedRange, Joker>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, StridedRange, Joker>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 2, true, StridedRange, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, StridedRange, Range>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 2, true, StridedRange, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 2, true, StridedRange, StridedRange>, strided_view_t<int, 2>>);
  }

  // 3

  {
    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, int, int>, const int&>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, int, int>, int&>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, int, Joker>, view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, int, Joker>, view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, int, Range>, view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, int, Range>, view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, int, StridedRange>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, int, StridedRange>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, Joker, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Joker, int>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, Joker, Joker>, view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Joker, Joker>, view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, Joker, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Joker, Range>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, int, Joker, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Joker, StridedRange>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, Range, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Range, int>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, Range, Joker>, view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Range, Joker>, view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, Range, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Range, Range>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, int, Range, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, Range, StridedRange>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, int, StridedRange, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, StridedRange, int>, strided_view_t<int, 1>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, int, StridedRange, Joker>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, StridedRange, Joker>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, int, StridedRange, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, StridedRange, Range>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, int, StridedRange, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, int, StridedRange, StridedRange>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, int, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, int, int>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, int, Joker>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, int, Joker>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, int, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, int, Range>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Joker, int, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, int, StridedRange>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, Joker, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Joker, int>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, Joker, Joker>, view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Joker, Joker>, view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, Joker, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Joker, Range>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Joker, Joker, StridedRange>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Joker, StridedRange>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, Range, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Range, int>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, Range, Joker>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Range, Joker>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, Range, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Range, Range>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Joker, Range, StridedRange>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, Range, StridedRange>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Joker, StridedRange, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, StridedRange, int>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Joker, StridedRange, Joker>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, StridedRange, Joker>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Joker, StridedRange, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, StridedRange, Range>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Joker, StridedRange, StridedRange>,
                               strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Joker, StridedRange, StridedRange>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, int, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, int, int>, strided_view_t<int, 1>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, int, Joker>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, int, Joker>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, int, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, int, Range>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Range, int, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, int, StridedRange>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, Joker, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Joker, int>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, Joker, Joker>, view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Joker, Joker>, view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, Joker, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Joker, Range>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Range, Joker, StridedRange>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Joker, StridedRange>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, Range, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Range, int>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, Range, Joker>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Range, Joker>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, Range, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Range, Range>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Range, Range, StridedRange>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, Range, StridedRange>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Range, StridedRange, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, StridedRange, int>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Range, StridedRange, Joker>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, StridedRange, Joker>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, Range, StridedRange, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, StridedRange, Range>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, Range, StridedRange, StridedRange>,
                               strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, Range, StridedRange, StridedRange>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, StridedRange, int, int>, strided_view_t<const int, 1>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, int, int>, strided_view_t<int, 1>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, int, Joker>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, int, Joker>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, int, Range>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, int, Range>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, int, StridedRange>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, int, StridedRange>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Joker, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Joker, int>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Joker, Joker>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Joker, Joker>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Joker, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Joker, Range>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Joker, StridedRange>,
                               strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Joker, StridedRange>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Range, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Range, int>, strided_view_t<int, 2>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Range, Joker>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Range, Joker>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Range, Range>, strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Range, Range>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, StridedRange, Range, StridedRange>,
                               strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, Range, StridedRange>, strided_view_t<int, 3>>);

    static_assert(
        std::same_as<left_mdsel_t<const int, 3, true, StridedRange, StridedRange, int>, strided_view_t<const int, 2>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, StridedRange, int>, strided_view_t<int, 2>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, StridedRange, StridedRange, Joker>,
                               strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, StridedRange, Joker>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, StridedRange, StridedRange, Range>,
                               strided_view_t<const int, 3>>);
    static_assert(std::same_as<left_mdsel_t<int, 3, true, StridedRange, StridedRange, Range>, strided_view_t<int, 3>>);

    static_assert(std::same_as<left_mdsel_t<const int, 3, true, StridedRange, StridedRange, StridedRange>,
                               strided_view_t<const int, 3>>);
    static_assert(
        std::same_as<left_mdsel_t<int, 3, true, StridedRange, StridedRange, StridedRange>, strided_view_t<int, 3>>);
  }

  // Matpack named types

  Joker        j{};
  Range        r{0, 1};
  StridedRange sr{0, 1, 1};

  // 1

  {
    Vector x{};

    static_assert(std::same_as<decltype(x[0]), Numeric&>);
    static_assert(std::same_as<decltype(x[j]), VectorView>);
    static_assert(std::same_as<decltype(x[r]), VectorView>);
    static_assert(std::same_as<decltype(x[sr]), StridedVectorView>);
    static_assert(std::same_as<decltype(*x.begin()), Numeric&>);
    static_assert(std::same_as<decltype(*x.elem_begin()), Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), Numeric&>);
    static_assert(std::same_as<decltype(*x.elem_end()), Numeric&>);
  }

  {
    const Vector x{};

    static_assert(std::same_as<decltype(x[0]), const Numeric&>);
    static_assert(std::same_as<decltype(x[j]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[r]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[sr]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(*x.begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.elem_begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.elem_end()), const Numeric&>);
  }

  {
    Vector        b{};
    const Vector& x = b;

    static_assert(std::same_as<decltype(x[0]), const Numeric&>);
    static_assert(std::same_as<decltype(x[j]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[r]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[sr]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(*x.begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.elem_begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.elem_end()), const Numeric&>);
  }

  {
    Matrix x{};

    static_assert(std::same_as<decltype(x[0]), VectorView>);
    static_assert(std::same_as<decltype(x[j]), MatrixView>);
    static_assert(std::same_as<decltype(x[r]), MatrixView>);
    static_assert(std::same_as<decltype(x[sr]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, 0]), Numeric&>);
    static_assert(std::same_as<decltype(x[j, j]), MatrixView>);
    static_assert(std::same_as<decltype(x[r, r]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr, sr]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, j]), VectorView>);
    static_assert(std::same_as<decltype(x[j, r]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r, sr]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr, 0]), StridedVectorView>);

    static_assert(std::same_as<decltype(x[0, r]), VectorView>);
    static_assert(std::same_as<decltype(x[j, sr]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r, 0]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[sr, j]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, sr]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[j, 0]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[r, j]), MatrixView>);
    static_assert(std::same_as<decltype(x[sr, r]), StridedMatrixView>);

    static_assert(std::same_as<decltype(*x.begin()), VectorView>);
    static_assert(std::same_as<decltype(*x.elem_begin()), Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), VectorView>);
    static_assert(std::same_as<decltype(*x.elem_end()), Numeric&>);
  }

  {
    Matrix     b{};
    MatrixView x = b;

    static_assert(std::same_as<decltype(x[0]), VectorView>);
    static_assert(std::same_as<decltype(x[j]), MatrixView>);
    static_assert(std::same_as<decltype(x[r]), MatrixView>);
    static_assert(std::same_as<decltype(x[sr]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, 0]), Numeric&>);
    static_assert(std::same_as<decltype(x[j, j]), MatrixView>);
    static_assert(std::same_as<decltype(x[r, r]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr, sr]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, j]), VectorView>);
    static_assert(std::same_as<decltype(x[j, r]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r, sr]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr, 0]), StridedVectorView>);

    static_assert(std::same_as<decltype(x[0, r]), VectorView>);
    static_assert(std::same_as<decltype(x[j, sr]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r, 0]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[sr, j]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, sr]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[j, 0]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[r, j]), MatrixView>);
    static_assert(std::same_as<decltype(x[sr, r]), StridedMatrixView>);

    static_assert(std::same_as<decltype(*x.begin()), VectorView>);
    static_assert(std::same_as<decltype(*x.elem_begin()), Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), VectorView>);
    static_assert(std::same_as<decltype(*x.elem_end()), Numeric&>);
  }

  {
    Matrix            b{};
    StridedMatrixView x = b;

    static_assert(std::same_as<decltype(x[0]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[j]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, 0]), Numeric&>);
    static_assert(std::same_as<decltype(x[j, j]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r, r]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr, sr]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, j]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[j, r]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r, sr]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr, 0]), StridedVectorView>);

    static_assert(std::same_as<decltype(x[0, r]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[j, sr]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[r, 0]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[sr, j]), StridedMatrixView>);

    static_assert(std::same_as<decltype(x[0, sr]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[j, 0]), StridedVectorView>);
    static_assert(std::same_as<decltype(x[r, j]), StridedMatrixView>);
    static_assert(std::same_as<decltype(x[sr, r]), StridedMatrixView>);

    static_assert(std::same_as<decltype(*x.begin()), StridedVectorView>);
    static_assert(std::same_as<decltype(*x.elem_begin()), Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), StridedVectorView>);
    static_assert(std::same_as<decltype(*x.elem_end()), Numeric&>);
  }

  {
    Matrix          b{};
    ConstMatrixView x = b;

    static_assert(std::same_as<decltype(x[0]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[r]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, 0]), const Numeric&>);
    static_assert(std::same_as<decltype(x[j, j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, j]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, 0]), StridedConstVectorView>);

    static_assert(std::same_as<decltype(x[0, r]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[sr, j]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, sr]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[j, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[r, j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, r]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(*x.begin()), ConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), ConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_end()), const Numeric&>);
  }

  {
    Matrix                 b{};
    StridedConstMatrixView x = b;

    static_assert(std::same_as<decltype(x[0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[j]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, 0]), const Numeric&>);
    static_assert(std::same_as<decltype(x[j, j]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, j]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[j, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, 0]), StridedConstVectorView>);

    static_assert(std::same_as<decltype(x[0, r]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[j, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[sr, j]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, sr]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[j, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[r, j]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, r]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(*x.begin()), StridedConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), StridedConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_end()), const Numeric&>);
  }

  {
    const Matrix x{};

    static_assert(std::same_as<decltype(x[0]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[r]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, 0]), const Numeric&>);
    static_assert(std::same_as<decltype(x[j, j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, j]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, 0]), StridedConstVectorView>);

    static_assert(std::same_as<decltype(x[0, r]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[sr, j]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, sr]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[j, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[r, j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, r]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(*x.begin()), ConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), ConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_end()), const Numeric&>);
  }

  {
    const Matrix  b{};
    const Matrix& x = b;

    static_assert(std::same_as<decltype(x[0]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[r]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, 0]), const Numeric&>);
    static_assert(std::same_as<decltype(x[j, j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, sr]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, j]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j, r]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, 0]), StridedConstVectorView>);

    static_assert(std::same_as<decltype(x[0, r]), ConstVectorView>);
    static_assert(std::same_as<decltype(x[j, sr]), StridedConstMatrixView>);
    static_assert(std::same_as<decltype(x[r, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[sr, j]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(x[0, sr]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[j, 0]), StridedConstVectorView>);
    static_assert(std::same_as<decltype(x[r, j]), ConstMatrixView>);
    static_assert(std::same_as<decltype(x[sr, r]), StridedConstMatrixView>);

    static_assert(std::same_as<decltype(*x.begin()), ConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_begin()), const Numeric&>);
    static_assert(std::same_as<decltype(*x.end()), ConstVectorView>);
    static_assert(std::same_as<decltype(*x.elem_end()), const Numeric&>);
  }
}

void test_view() {
  {
    Vector x{1, 2, 3, 4, 5, 6, 7, 8};

    if (not(x[0] != 0 and x[2] != 0 and x[4] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0 and x[5] != 0)) arts::user_error("{:B}", x);

    VectorView v = x[Range(0, 3)];
    v            = 0;

    if (not(x[0] == 0 and x[2] == 0 and x[4] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] == 0 and x[3] != 0 and x[5] != 0)) arts::user_error("{:B}", x);

    if (&x[2] != &v[2]) arts::user_error("Pointing error (Vector and views)");
  }

  {
    Vector x{1, 2, 3, 4, 5, 6, 7, 8};

    if (not(x[0] != 0 and x[2] != 0 and x[4] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0 and x[5] != 0)) arts::user_error("{:B}", x);

    StridedVectorView v = x[StridedRange(0, 3, 2)];
    v                   = 0;

    if (not(x[0] == 0 and x[2] == 0 and x[4] == 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0 and x[5] != 0)) arts::user_error("{:B}", x);

    if (&x[2] != &v[1]) arts::user_error("Pointing error (Vector and strided views)");
  }

  {
    std::array<Index, 3> exts{5, 5, 5};
    const Size           N = matpack::mdsize(exts);
    Tensor3              x = matpack::uniform_grid(1, N, 1.0).reshape(exts);

    if (not(x[0] != 0 and x[2] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0)) arts::user_error("{:B}", x);

    Tensor3View v = x[Range(0, 3)];
    v             = 0;

    if (not(x[0] == 0 and x[2] == 0)) arts::user_error("{:B}", x);
    if (not(x[1] == 0 and x[3] != 0)) arts::user_error("{:B}", x);

    if (x[2].base::data_handle() != v[2].base::data_handle()) arts::user_error("Pointing error (Tensor3 and views)");
    if (x[2].base::data_handle() == x[1].base::data_handle()) arts::user_error("Pointing error (Tensor3 and views)");
  }

  {
    std::array<Index, 3> exts{5, 5, 5};
    const Size           N = matpack::mdsize(exts);
    Tensor3              x = matpack::uniform_grid(1, N, 1.0).reshape(exts);

    if (not(x[0] != 0 and x[2] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0)) arts::user_error("{:B}", x);

    StridedTensor3View v = x[StridedRange(0, 3, 2)];
    v                    = 0;

    if (not(x[0] == 0 and x[2] == 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0)) arts::user_error("{:B}", x);

    if (x[2].base::data_handle() != v[1].base::data_handle())
      arts::user_error("Pointing error (Tensor3 and strided views)");
    if (x[2].base::data_handle() == x[1].base::data_handle())
      arts::user_error("Pointing error (Tensor3 and strided views)");
  }

  {
    std::array<Index, 3> exts{5, 5, 5};
    const Size           N  = matpack::mdsize(exts);
    Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
    ComplexTensor3       x(xt.shape());
    stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

    if (not(x[0] != 0 and x[2] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0)) arts::user_error("{:B}", x);

    ComplexTensor3View v = x[Range(0, 2)];
    v                    = 0;

    if (not(x[0] == 0 and x[2] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] == 0 and x[3] != 0)) arts::user_error("{:B}", x);

    if (x[2].base::data_handle() != v[2].base::data_handle())
      arts::user_error("Pointing error (ComplexTensor3 and views)");
    if (x[2].base::data_handle() == x[1].base::data_handle())
      arts::user_error("Pointing error (ComplexTensor3 and views)");
  }

  {
    std::array<Index, 3> exts{5, 5, 5};
    const Size           N  = matpack::mdsize(exts);
    Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
    ComplexTensor3       x(xt.shape());
    stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

    if (not(x[0] != 0 and x[2] != 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0)) arts::user_error("{:B}", x);

    StridedComplexTensor3View v = x[StridedRange(0, 2, 2)];
    v                           = 0;

    if (not(x[0] == 0 and x[2] == 0)) arts::user_error("{:B}", x);
    if (not(x[1] != 0 and x[3] != 0)) arts::user_error("{:B}", x);

    if (x[2].base::data_handle() != v[1].base::data_handle())
      arts::user_error("Pointing error (ComplexTensor3 and views)");
    if (x[2].base::data_handle() == x[1].base::data_handle())
      arts::user_error("Pointing error (ComplexTensor3 and views)");
  }

  {
    std::array<Index, 3> exts{5, 5, 5};
    const Size           N = matpack::mdsize(exts);
    ComplexTensor3 x(matpack::uniform_grid(1, N, 1.0).reshape(exts), matpack::uniform_grid(2, N, 1.0).reshape(exts));
    StridedTensor3View xr{x.real()};
    StridedTensor3View xi{x.imag()};

    if (not(xr[0] != 0 and xr[2] != 0)) arts::user_error("real {:B}", x);
    if (not(xr[1] != 0 and xr[3] != 0)) arts::user_error("real {:B}", x);
    if (not(xi[0] != 0 and xi[2] != 0)) arts::user_error("imag {:B}", x);
    if (not(xi[1] != 0 and xi[3] != 0)) arts::user_error("imag {:B}", x);

    xr[StridedRange(0, 2, 2)] = 0;
    xi[StridedRange(1, 2, 2)] = 0;

    if (not(xr[0] == 0 and xr[2] == 0)) arts::user_error("real {:B}", x);
    if (not(xr[1] != 0 and xr[3] != 0)) arts::user_error("real {:B}", x);
    if (not(xi[0] != 0 and xi[2] != 0)) arts::user_error("imag {:B}", x);
    if (not(xi[1] == 0 and xi[3] == 0)) arts::user_error("imag {:B}", x);

    if (xr[2].base::data_handle() != xr[StridedRange(0, 3, 2)][1].base::data_handle())
      arts::user_error("Pointing error (ComplexTensor3 real views)");

    if (xi[2].base::data_handle() != xi[StridedRange(0, 3, 2)][1].base::data_handle())
      arts::user_error("Pointing error (ComplexTensor3 imag views)");
  }

  for (Index RIJ = 0; RIJ < 5; RIJ++) {
    for (Index RIK = 0; RIK < 5; RIK++) {
      for (Index IIJ = 0; IIJ < 5; IIJ++) {
        for (Index IIK = 0; IIK < 5; IIK++) {
          std::array<Index, 3> exts{5, 5, 5};
          const Size           N  = matpack::mdsize(exts);
          Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
          ComplexTensor3       x(xt.shape());
          stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

          StridedTensor3View xr{x.real()};
          StridedTensor3View xi{x.imag()};
          ComplexTensor3     y(xr, xi);

          xr[joker, RIJ, RIK] = 0;
          xi[joker, IIJ, IIK] = 0;

          for (Index i = 0; i < 5; i++) {
            for (Index j = 0; j < 5; j++) {
              for (Index k = 0; k < 5; k++) {
                const bool r_zero = (j == RIJ and k == RIK);
                const bool i_zero = (j == IIJ and k == IIK);

                Complex c{r_zero ? 0 : y[i, j, k].real(), i_zero ? 0 : y[i, j, k].imag()};
                if ((x[i, j, k] != c))
                  arts::user_error("Failed at ({0}, {1}, {2}). x[i,j,k] != c. x[{0}, {1}, {2}] := {3}, c := {4}",
                                   i,
                                   j,
                                   k,
                                   x[i, j, k],
                                   c);
              }
            }
          }
        }
      }
    }
  }

  for (Index RII = 0; RII < 5; RII++) {
    for (Index RIK = 0; RIK < 5; RIK++) {
      for (Index III = 0; III < 5; III++) {
        for (Index IIK = 0; IIK < 5; IIK++) {
          std::array<Index, 3> exts{5, 5, 5};
          const Size           N  = matpack::mdsize(exts);
          Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
          ComplexTensor3       x(xt.shape());
          stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

          auto           xr{x.real()};
          auto           xi{x.imag()};
          ComplexTensor3 y(xr, xi);

          xr[RII, joker, RIK] = 0;
          xi[III, joker, IIK] = 0;

          for (Index i = 0; i < 5; i++) {
            for (Index j = 0; j < 5; j++) {
              for (Index k = 0; k < 5; k++) {
                const bool r_zero = (i == RII and k == RIK);
                const bool i_zero = (i == III and k == IIK);

                Complex c{r_zero ? 0 : y[i, j, k].real(), i_zero ? 0 : y[i, j, k].imag()};
                if ((x[i, j, k] != c))
                  arts::user_error("Failed at ({0}, {1}, {2}). x[i,j,k] != c. x[{0}, {1}, {2}] := {3}, c := {4}",
                                   i,
                                   j,
                                   k,
                                   x[i, j, k],
                                   c);
              }
            }
          }
        }
      }
    }
  }

  for (Index RII = 0; RII < 5; RII++) {
    for (Index RIJ = 0; RIJ < 5; RIJ++) {
      for (Index III = 0; III < 5; III++) {
        for (Index IIJ = 0; IIJ < 5; IIJ++) {
          std::array<Index, 3> exts{5, 5, 5};
          const Size           N  = matpack::mdsize(exts);
          Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
          ComplexTensor3       x(xt.shape());
          stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

          auto           xr{x.real()};
          auto           xi{x.imag()};
          ComplexTensor3 y(xr, xi);

          xr[RII, RIJ, joker] = 0;
          xi[III, IIJ, joker] = 0;

          for (Index i = 0; i < 5; i++) {
            for (Index j = 0; j < 5; j++) {
              for (Index k = 0; k < 5; k++) {
                const bool r_zero = (i == RII and j == RIJ);
                const bool i_zero = (i == III and j == IIJ);

                Complex c{r_zero ? 0 : y[i, j, k].real(), i_zero ? 0 : y[i, j, k].imag()};
                if ((x[i, j, k] != c))
                  arts::user_error("Failed at ({0}, {1}, {2}). x[i,j,k] != c. x[{0}, {1}, {2}] := {3}, c := {4}",
                                   i,
                                   j,
                                   k,
                                   x[i, j, k],
                                   c);
              }
            }
          }
        }
      }
    }
  }

  for (Index RII = 0; RII < 5; RII++) {
    for (Index III = 0; III < 5; III++) {
      std::array<Index, 3> exts{5, 5, 5};
      const Size           N  = matpack::mdsize(exts);
      Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
      ComplexTensor3       x(xt.shape());
      stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

      auto           xr{x.real()};
      auto           xi{x.imag()};
      ComplexTensor3 y(xr, xi);

      xr[RII, joker, joker] = 0;
      xi[III, joker, joker] = 0;

      for (Index i = 0; i < 5; i++) {
        for (Index j = 0; j < 5; j++) {
          for (Index k = 0; k < 5; k++) {
            const bool r_zero = (i == RII);
            const bool i_zero = (i == III);

            Complex c{r_zero ? 0 : y[i, j, k].real(), i_zero ? 0 : y[i, j, k].imag()};
            if ((x[i, j, k] != c))
              arts::user_error("Failed at ({0}, {1}, {2}). x[i,j,k] != c. x[{0}, {1}, {2}] := {3}, c := {4}",
                               i,
                               j,
                               k,
                               x[i, j, k],
                               c);
          }
        }
      }
    }
  }

  for (Index RIJ = 0; RIJ < 5; RIJ++) {
    for (Index IIJ = 0; IIJ < 5; IIJ++) {
      std::array<Index, 3> exts{5, 5, 5};
      const Size           N  = matpack::mdsize(exts);
      Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
      ComplexTensor3       x(xt.shape());
      stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

      auto           xr{x.real()};
      auto           xi{x.imag()};
      ComplexTensor3 y(xr, xi);

      xr[joker, RIJ, joker] = 0;
      xi[joker, IIJ, joker] = 0;

      for (Index i = 0; i < 5; i++) {
        for (Index j = 0; j < 5; j++) {
          for (Index k = 0; k < 5; k++) {
            const bool r_zero = (j == RIJ);
            const bool i_zero = (j == IIJ);

            Complex c{r_zero ? 0 : y[i, j, k].real(), i_zero ? 0 : y[i, j, k].imag()};
            if ((x[i, j, k] != c))
              arts::user_error("Failed at ({0}, {1}, {2}). x[i,j,k] != c. x[{0}, {1}, {2}] := {3}, c := {4}",
                               i,
                               j,
                               k,
                               x[i, j, k],
                               c);
          }
        }
      }
    }
  }

  for (Index RIK = 0; RIK < 5; RIK++) {
    for (Index IIK = 0; IIK < 5; IIK++) {
      std::array<Index, 3> exts{5, 5, 5};
      const Size           N  = matpack::mdsize(exts);
      Tensor3              xt = matpack::uniform_grid(1, N, 1.0).reshape(exts);
      ComplexTensor3       x(xt.shape());
      stdr::transform(xt | by_elem, x.elem_begin(), [](auto a) { return Complex{a, a + 1.0}; });

      auto           xr{x.real()};
      auto           xi{x.imag()};
      ComplexTensor3 y(xr, xi);

      xr[joker, joker, RIK] = 0;
      xi[joker, joker, IIK] = 0;

      for (Index i = 0; i < 5; i++) {
        for (Index j = 0; j < 5; j++) {
          for (Index k = 0; k < 5; k++) {
            const bool r_zero = (k == RIK);
            const bool i_zero = (k == IIK);

            Complex c{r_zero ? 0 : y[i, j, k].real(), i_zero ? 0 : y[i, j, k].imag()};
            if ((x[i, j, k] != c))
              arts::user_error("Failed at ({0}, {1}, {2}). x[i,j,k] != c. x[{0}, {1}, {2}] := {3}, c := {4}",
                               i,
                               j,
                               k,
                               x[i, j, k],
                               c);
          }
        }
      }
    }
  }
}

void test_eigen() {
  {
    std::vector<std::complex<Numeric>> x{1, 2, 3, 4, 5, 6, 7, 8};
    ComplexMatrixView                  y{matpack::mdview_t<Complex, 2>{x.data(), std::array{Index{2}, Index{4}}}};
    std::vector<std::complex<Numeric>> copy = x;
    const ComplexMatrixView            test{matpack::mdview_t<Complex, 2>{copy.data(), std::array{Index{2}, Index{4}}}};

    if (not(y == test)) arts::user_error("Error");

    y = 2 * y;

    if (not(y != test)) arts::user_error("Error");
    for (auto& a : copy) a *= 2;
    if (not(y == test)) arts::user_error("Error");

    ComplexMatrix SSS;
    SSS = 2 * y;
  }

  {
    std::vector<std::complex<Numeric>> x{1, 2, 3, 4, 5, 6, 7, 8};
    ComplexVectorView                  y{matpack::mdview_t<Complex, 1>{x.data(), std::array<Index, 1>{8}}};

    const std::complex<Numeric> z = dot(y, y);
    if (z != std::transform_reduce(x.begin(), x.end(), x.begin(), std::complex<Numeric>{0})) arts::user_error("{}", z);
  }

  {
    std::vector<std::complex<Numeric>> x{1, 2, 3, 4, 5, 6, 7, 8};
    ComplexMatrixView                  y{matpack::mdview_t<Complex, 2>{x.data(), std::array{Index{2}, Index{4}}}};
    std::vector<std::complex<Numeric>> copy = x;
    const ComplexMatrixView            test{matpack::mdview_t<Complex, 2>{copy.data(), std::array{Index{2}, Index{4}}}};

    if (not(y == test)) arts::user_error("Error");

    y = 2 * y + y;

    if (not(y != test)) arts::user_error("Error");
    for (auto& a : copy) a = 2.0 * a + a;
    if (not(y == test)) arts::user_error("Error");
  }

  {
    std::vector<std::complex<Numeric>> x{1, 2, 3, 4, 5, 6, 7, 8};
    ComplexMatrixView                  y{matpack::mdview_t<Complex, 2>{x.data(), std::array{Index{2}, Index{4}}}};
    std::vector<std::complex<Numeric>> copy = x;
    const ComplexMatrixView            test{matpack::mdview_t<Complex, 2>{copy.data(), std::array{Index{2}, Index{4}}}};

    if (not(y == test)) arts::user_error("Error");

    y = 2 * y - y;

    if (not(y == test)) arts::user_error("Error");
  }
}

void test_data() {
  matpack::data_t<Numeric, 3> x(4, 2, 3, 2.1);
  arts::print("{}\n\n", x);
  arts::print("{}\n\n", x[0]);
  arts::print("{}\n\n", x[0][0]);
  arts::print("{}\n\n", x[0][0][0]);
  x[0][0][0] += 1;
  arts::print("{}\n\n", x);

  auto y = std::move(x).flatten();
  arts::print("{}\n\n", y);
  arts::print("{}\n\n", x);

  matpack::data_t<Numeric, 1> z;
  z.swap(y);
}

void test_complex() {
  {
    Complex       x{0, 0};
    const Complex y{0, 0};
    if (x != y) arts::user_error("{} {}", x, y);
    if (not(real_val(x) == real_val(y))) arts::user_error("Error");
    if (not(imag_val(x) == imag_val(y))) arts::user_error("Error");
  }

  {
    Complex x{1, 1};
    x = 2 + x;
    if (not(x == (Complex{3, 1}))) arts::user_error("Error");
    x = 2 - x;
    if (not(x == (Complex{-1, -1}))) arts::user_error("Error");
    x = 2 * x;
    if (not(x == (Complex{-2, -2}))) arts::user_error("Error");
    x = 2 / x;
    if (not(x == (Complex{-0.5, 0.5}))) arts::user_error("Error");
  }

  {
    Complex x{1, 1};
    x = x + 2;
    if (not(x == (Complex{3, 1}))) arts::user_error("Error");
    x = x - 2;
    if (not(x == (Complex{1, 1}))) arts::user_error("Error");
    x = x * 2;
    if (not(x == (Complex{2, 2}))) arts::user_error("Error");
    x = x / 2;
    if (not(x == (Complex{1, 1}))) arts::user_error("Error");
  }

  {
    Complex x{1, 1};
    x = 2 + x;
    if (not(x == (Complex{3, 1}))) arts::user_error("Error");
    x = 2 - x;
    if (not(x == (Complex{-1, -1}))) arts::user_error("Error");
    x = 2 * x;
    if (not(x == (Complex{-2, -2}))) arts::user_error("Error");
    x = 2 / x;
    if (not(x == (Complex{-0.5, 0.5}))) arts::user_error("Error");
  }

  {
    Complex x{1, 1};
    x = x + 2;
    if (not(x == (Complex{3, 1}))) arts::user_error("Error");
    x = x - 2;
    if (not(x == (Complex{1, 1}))) arts::user_error("Error");
    x = x * 2;
    if (not(x == (Complex{2, 2}))) arts::user_error("Error");
    x = x / 2;
    if (not(x == (Complex{1, 1}))) arts::user_error("Error");
  }
}

void test_math() {
  {
    Vector x{0, 1, 2, 3, 4};

    if (not(max(x) == 4)) arts::user_error("Error");
    if (not(max(VectorView{x}) == 4)) arts::user_error("Error");
    if (not(max(ConstVectorView{x}) == 4)) arts::user_error("Error");
    if (not(max(StridedVectorView{x}) == 4)) arts::user_error("Error");
    if (not(max(StridedConstVectorView{x}) == 4)) arts::user_error("Error");

    if (not(min(x) == 0)) arts::user_error("min(x) == {}\n {:B,}", min(x), x);
    if (not(min(VectorView{x}) == 0)) arts::user_error("Error");
    if (not(min(ConstVectorView{x}) == 0)) arts::user_error("Error");
    if (not(min(StridedVectorView{x}) == 0)) arts::user_error("Error");
    if (not(min(StridedConstVectorView{x}) == 0)) arts::user_error("Error");

    static_assert(std::random_access_iterator<decltype(x.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(VectorView{x}.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(ConstVectorView{x}.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(StridedVectorView{x}.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(StridedConstVectorView{x}.elem_begin())>);

    static_assert(std::random_access_iterator<decltype(x.begin())>);
    static_assert(std::random_access_iterator<decltype(VectorView{x}.begin())>);
    static_assert(std::random_access_iterator<decltype(ConstVectorView{x}.begin())>);
    static_assert(std::random_access_iterator<decltype(StridedVectorView{x}.begin())>);
    static_assert(std::random_access_iterator<decltype(StridedConstVectorView{x}.begin())>);

    static_assert(std::random_access_iterator<decltype(x.elem_end())>);
    static_assert(std::random_access_iterator<decltype(VectorView{x}.elem_end())>);
    static_assert(std::random_access_iterator<decltype(ConstVectorView{x}.elem_end())>);
    static_assert(std::random_access_iterator<decltype(StridedVectorView{x}.elem_end())>);
    static_assert(std::random_access_iterator<decltype(StridedConstVectorView{x}.elem_end())>);

    static_assert(std::random_access_iterator<decltype(x.end())>);
    static_assert(std::random_access_iterator<decltype(VectorView{x}.end())>);
    static_assert(std::random_access_iterator<decltype(ConstVectorView{x}.end())>);
    static_assert(std::random_access_iterator<decltype(StridedVectorView{x}.end())>);
    static_assert(std::random_access_iterator<decltype(StridedConstVectorView{x}.end())>);
  }

  {
    Matrix x(3, 3, 0);
    if (not(min(x) == 0)) arts::user_error("Error");
    if (not(min(MatrixView{x}) == 0)) arts::user_error("Error");
    if (not(min(ConstMatrixView{x}) == 0)) arts::user_error("Error");

    static_assert(std::random_access_iterator<decltype(x.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.elem_begin())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.elem_begin())>);

    static_assert(std::random_access_iterator<decltype(x.begin())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.begin())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.begin())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.begin())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.begin())>);

    static_assert(std::random_access_iterator<decltype(x.elem_end())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.elem_end())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.elem_end())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.elem_end())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.elem_end())>);

    static_assert(std::random_access_iterator<decltype(x.end())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.end())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.end())>);
    static_assert(std::random_access_iterator<decltype(MatrixView{x}.end())>);
    static_assert(std::random_access_iterator<decltype(ConstMatrixView{x}.end())>);
  }
}

void test_mult() {
  {
    Matrix A(4, 4, 1);
    for (Index i = 0; i < 4; i++)
      for (Index j = 0; j < 4; j++) A[i, j] = static_cast<Numeric>(i);
    const Vector y({1, 2, 3, 4});
    Vector       x(4);
    Vector       eig_x{A * y};
    mult(x, A, y);
    if (eig_x not_eq x) arts::user_error("{} vs {}", eig_x, x);
  }
  {
    ComplexMatrix A(4, 4, 1);
    for (Index i = 0; i < 4; i++)
      for (Index j = 0; j < 4; j++) A[i, j] = {static_cast<Numeric>(i), 2 * static_cast<Numeric>(i)};
    ComplexVector y({1, 2, 3, 4}), x(4);

    ComplexVector eig_x{A * y};
    mult(x, A, y);
    if (eig_x not_eq x) arts::user_error("{} vs {}", eig_x, x);
  }
  {
    // An empty inner dimension makes B * C the zero matrix, so A = alpha * B * C + beta * A = beta * A
    const Matrix B(3, 0), C(0, 2);
    Matrix       A(3, 2, 5.0);
    mult(A, B, C);
    if (A != Matrix(3, 2, 0.0)) arts::user_error("Empty product with beta = 0 gave {:B,}", A);
    A = 5.0;
    mult(A, B, C, 1.0, 2.0);
    if (A != Matrix(3, 2, 10.0)) arts::user_error("Empty product with beta = 2 gave {:B,}", A);

    const ComplexMatrix Bc(3, 0), Cc(0, 2);
    ComplexMatrix       Ac(3, 2, Complex{5.0, 1.0});
    mult(Ac, Bc, Cc);
    if (Ac != ComplexMatrix(3, 2, Complex{0.0})) arts::user_error("Empty complex product with beta = 0 gave {:B,}", Ac);
    Ac = Complex{5.0, 1.0};
    mult(Ac, Bc, Cc, Complex{1.0}, Complex{0.0, 1.0});
    if (Ac != ComplexMatrix(3, 2, Complex{-1.0, 5.0}))
      arts::user_error("Empty complex product with beta = i gave {:B,}", Ac);
  }
}

void test_const_data() {
  {
    constexpr matpack::cdata_t<Numeric, 3> x{1, 2, 3};
    Vector                                 y(x);

    if (x != y) arts::user_error("Bad");
    if ((x[2] != y.back())) arts::user_error("Bad");
    if ((x[0] != y.front())) arts::user_error("Bad");
  }
  {
    constexpr matpack::cdata_t<Numeric, 3, 3> x{2, 3, 4};
    Matrix                                    y(x);

    if (x != y) arts::user_error("Bad");
    if ((x[2, 2] != y[2, 2])) arts::user_error("Bad");
    if ((x[0, 0] != y[0, 0])) arts::user_error("Bad");
  }
}

void test_sorted_grid() {
  {
    const AscendingGrid x{1, 2, 3, 4, 5, 6, 7, 8};
    if (x.size() != 8) arts::user_error("Should be working, just testing existence of size()");
  }
  {
    bool correctly_fails;
    try {
      const AscendingGrid x{1, 2, 3, 4, 5, 6, 7, 8, 8};
      correctly_fails = false;
    } catch (...) { correctly_fails = true; }
    if (not correctly_fails) arts::user_error("Should not be able to initialize with non-ascending grid");
  }
}

void test_lapack_vector_mult() {
  Vector x{1, 2, 3};
  Matrix A = Vector{1, 2, 3, 4, 5, 6, 7, 8, 9}.reshape(3, 3);
  Vector y{0, 0, 0};

  mult(y, A, x);
  if ((y != Vector{14., 32., 50.})) arts::user_error("Bad values:\n{}", y);

  mult(y, A, x, 0.5);
  if ((y != Vector{7., 16., 25.})) arts::user_error("Bad values:\n{}", y);

  mult(y, A, x, 1.0, 1.0);
  if ((y != Vector{21., 48., 75.})) arts::user_error("Bad values:\n{}", y);
}

void test_grid() {
  AscendingGrid x{1, 2, 3, 4, 5, 6, 7, 8};

  arts::print("{}\n", x);

  arts::print("{}\n", x);

  Vector xtmp = std::move(x).vec();
  xtmp.emplace_back(10);
  x = std::move(xtmp);
  arts::print("{}\n", x);

  bool set_low;
  xtmp = std::move(x).vec();
  xtmp.emplace_back(8);
  try {
    x       = std::move(xtmp);
    set_low = true;
  } catch (...) { set_low = false; }
  if (set_low) arts::user_error("Should not be able to set low value");
  xtmp.pop_back();
  x = std::move(xtmp);

  bool set_same;
  xtmp = std::move(x).vec();
  xtmp.emplace_back(xtmp.back());
  try {
    x        = std::move(xtmp);
    set_same = true;
  } catch (...) { set_same = false; }
  if (set_same) arts::user_error("Should not be able to set same value");
  xtmp.pop_back();
  x = std::move(xtmp);

  Vector z{1, 2, 3, 4, 5, 6, 7, 9, 20};
  arts::print("{:B,}\n", x);
  arts::print("{:B,}\n", z);
  arts::print("{}\n", x);
}

void test_einsum() {
  const Size   n = 5, m = 3;
  const Matrix A = matpack::uniform_grid(1.0, n * m, 1.0).reshape(n, m);
  const Vector x = matpack::uniform_grid(1.0, m, 1.0);

  // mat-vec mult
  {
    Vector y0(n), y1(n);

    einsum<"i", "ij", "j">(y0, A, x);
    mult(y1, A, x);
    if (y0 != y1) arts::user_error("{:B,} != {:B,}", y0, y1);
  }

  // mat-vec collaps
  {
    Vector y0(m, 0), y1(m, 0);
    einsum<"j", "ij", "j">(y0, A, x);

    for (Size i = 0; i < n; i++) {
      for (Size j = 0; j < m; j++) { y1[j] += A[i, j] * x[j]; }
    }

    if (y0 != y1) arts::user_error("{:B,} != {:B,}", y0, y1);
  }
}

void test_print() {
  auto test = [](auto... sz) {
    Vector x{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16};
    auto   v = std::move(x).reshape(sz...);
    arts::print("x = np.array(\n{:B,}\n)\n", v);
    arts::print("assert np.all(np.equal(x.shape, (");
    (arts::print("{}, ", sz), ...);
    arts::print(")))\n\n");
  };

  arts::print("import numpy as np\n\n");
  test(16);
  test(4, 4);
  test(2, 2, 4);
  test(2, 4, 2);
  test(2, 2, 2, 2);
  test(2, 2, 4, 1);
  test(1, 2, 2, 4);
  test(2, 2, 1, 2, 2);
}

void test_sort() {
  std::random_device rd;
  std::mt19937       g(rd());
  constexpr Size     N = 100;

  {
    Vector x = matpack::uniform_grid(1.0, N, 1.0);
    stdr::shuffle(x, g);

    arts::println("{:B,}", x);

    matpack::sort(x);
    arts::println("{:B,}", x);
    if (not stdr::is_sorted(x)) arts::user_error("Not sorted: {:B,}", x);
  }

  {
    constexpr Index M = 10;
    Matrix          x = matpack::uniform_grid(1.0, N, 1.0).reshape(N / 10, M);
    stdr::shuffle(x.elem_begin(), x.elem_end(), g);

    arts::println("{:B,}", x);

    for (Index i = 0; i < M; i++) {
      matpack::sort(x, {}, [i](VectorView a) { return a[i]; });
      if (not stdr::is_sorted(x[joker, i])) arts::user_error("Not sorted at pivot {}\n{:B,}", i, x);
      arts::println("{:B,}", x);
    }
  }

  {
    constexpr Index M = 3;
    Tensor3         x = matpack::uniform_grid(1.0, M * M * M, 1.0).reshape(M, M, M);
    stdr::shuffle(x.elem_begin(), x.elem_end(), g);

    arts::println("{:B,}", x);

    for (Index i = 0; i < M; i++) {
      for (Index j = 0; j < M; j++) {
        matpack::sort(x, {}, [i, j](MatrixView a) { return a[i, j]; });
        if (not stdr::is_sorted(x[joker, i, j])) arts::user_error("Not sorted at pivot {} {}\n{:B,}", i, j, x);
        arts::println("{:B,} - pivot {} {}", x, i, j);
      }
    }
  }
}

//! Ranges iterate over the first dimension, so their size must be that extent
void test_range_size() {
  const auto check = [](const auto& x, Size n) {
    if (static_cast<Size>(stdr::size(x)) != n or static_cast<Size>(stdr::distance(x)) != n)
      arts::user_error("Range size {} and distance {} differ from {}", stdr::size(x), stdr::distance(x), n);
  };

  Matrix  m(2, 5, 1.0);
  Tensor3 t(3, 2, 5, 1.0);
  check(Vector(4, 1.0), 4);
  check(m, 2);
  check(MatrixView{m}, 2);
  check(ConstMatrixView{m}, 2);
  check(m[Range(0, 2), Range(1, 3)], 2);
  check(t, 3);
  check(Matrix33{}, 3);

  // lower_bound must search the rows, not the elements
  m[1, 0]       = 3.0;
  const auto it = stdr::lower_bound(ConstMatrixView{m}, 2.0, {}, [](const auto& v) { return v[0]; });
  if (it.pos != 1) arts::user_error("lower_bound over rows found row {}, expected 1", it.pos);
}

void test_diagonal() {
  // The off-diagonal blocks of a 6x6 matrix, written through diagonal, set exactly the elements [i, j] with
  // i - j = 3 and j - i = 3
  Matrix m(6, 6, 0.0);
  diagonal(m[Range(3, 3), Range(0, 3)]) = 1.0;
  diagonal(m[Range(0, 3), Range(3, 3)]) = 2.0;
  for (Index i = 0; i < 6; i++) {
    for (Index j = 0; j < 6; j++) {
      const Numeric expected = i - j == 3 ? 1.0 : (j - i == 3 ? 2.0 : 0.0);
      if (m[i, j] != expected)
        arts::user_error("Diagonals of blocks set [{}, {}] to {}, expected {}", i, j, m[i, j], expected);
    }
  }

  // The full matrix
  Matrix full(3, 3, 0.0);
  diagonal(full) = 4.0;
  for (Index i = 0; i < 3; i++)
    for (Index j = 0; j < 3; j++)
      if (full[i, j] != (i == j ? 4.0 : 0.0)) arts::user_error("Diagonal set [{}, {}] to {}", i, j, full[i, j]);
}

void test_cdata_view() {
  // A view of fixed-size elements is a view of their values, with the element shape appended.  Each value
  // is set and checked through the element's own indexing.
  matpack::data_t<Vector4, 1> a(3);
  for (Index i = 0; i < 3; i++)
    for (Index k = 0; k < 4; k++) a[i][k] = static_cast<Numeric>(10 * i + k);

  const matpack::view_t<Vector4, 1> av = a;
  auto                              m  = view(av);
  static_assert(std::same_as<decltype(m), MatrixView>);
  if (m.shape() != std::array<Index, 2>{3, 4}) arts::user_error("Vector4 rank 1 shape {:B,}", m.shape());
  for (Index i = 0; i < 3; i++)
    for (Index k = 0; k < 4; k++)
      if (m[i, k] != a[i][k])
        arts::user_error("Vector4 rank 1 value [{}, {}] is {}, expected {}", i, k, m[i, k], a[i][k]);

  // The view writes to the elements
  m[1, 2] = -1.0;
  if (a[1][2] != -1.0) arts::user_error("Writing through the view set {}, expected -1", a[1][2]);

  // Rank 2 of a rank 2 element: the first index of the view must not be taken as an element
  matpack::data_t<Matrix44, 2> b(2, 3);
  for (Index i = 0; i < 2; i++)
    for (Index j = 0; j < 3; j++)
      for (Index k = 0; k < 4; k++)
        for (Index l = 0; l < 4; l++) b[i, j][k, l] = static_cast<Numeric>(1000 * i + 100 * j + 10 * k + l);

  const matpack::view_t<Matrix44, 2> bv = b;
  auto                               t  = view(bv);
  static_assert(std::same_as<decltype(t), Tensor4View>);
  if (t.shape() != std::array<Index, 4>{2, 3, 4, 4}) arts::user_error("Matrix44 rank 2 shape {:B,}", t.shape());
  for (Index i = 0; i < 2; i++)
    for (Index j = 0; j < 3; j++)
      for (Index k = 0; k < 4; k++)
        for (Index l = 0; l < 4; l++)
          if (t[i, j, k, l] != b[i, j][k, l])
            arts::user_error(
                "Matrix44 rank 2 value [{}, {}, {}, {}] is {}, expected {}", i, j, k, l, t[i, j, k, l], b[i, j][k, l]);

  // Constant elements give a constant view
  const matpack::data_t<Vector4, 1>&      ca  = a;
  const matpack::view_t<const Vector4, 1> cav = ca;
  auto                                    cm  = view(cav);
  static_assert(std::same_as<decltype(cm), ConstMatrixView>);
  if (cm.shape() != std::array<Index, 2>{3, 4} or cm[2, 3] != a[2][3])
    arts::user_error("Constant Vector4 view has shape {:B,} and [2, 3] = {}", cm.shape(), cm[2, 3]);

  // No elements
  matpack::data_t<Vector4, 1>       e(0);
  const matpack::view_t<Vector4, 1> ev = e;
  auto                              em = view(ev);
  if (em.shape() != std::array<Index, 2>{0, 4}) arts::user_error("Empty Vector4 view shape {:B,}", em.shape());
}
}  // namespace

#define EXECUTE_TEST(X)                                                       \
  std::cout << "#########################################################\n"; \
  std::cout << "Executing test: " #X << '\n';                                 \
  std::cout << "#########################################################\n"; \
  X();                                                                        \
  std::cout << "#########################################################\n";

int main() try {
  EXECUTE_TEST(test_type_access)
  EXECUTE_TEST(test_view)
  EXECUTE_TEST(test_eigen)
  EXECUTE_TEST(test_data)
  EXECUTE_TEST(test_complex)
  EXECUTE_TEST(test_math)
  EXECUTE_TEST(test_mult)
  EXECUTE_TEST(test_const_data)
  EXECUTE_TEST(test_sorted_grid)
  EXECUTE_TEST(test_lapack_vector_mult)
  EXECUTE_TEST(test_grid)
  EXECUTE_TEST(test_einsum)
  EXECUTE_TEST(test_print)
  EXECUTE_TEST(test_sort)
  EXECUTE_TEST(test_range_size)
  EXECUTE_TEST(test_diagonal)
  EXECUTE_TEST(test_cdata_view)

  return EXIT_SUCCESS;
} catch (std::exception& e) {
  arts::print(std::cerr, "ERROR: See below\n\n{}\n\nERROR: See above\n", e.what());
  return EXIT_FAILURE;
}
