#include <rng.h>
#include <rtepack.h>

#include <iomanip>
#include <iostream>

#include "artstime.h"
#include "configtypes.h"
#include "lin_alg.h"
#include "rtepack_transmission.h"

void test_expm() {
  const Numeric A = 0.01;
  for (Size i = 0; i < 100; i++) {
    auto rng  = RandomNumberGenerator{}.get(0.0, A);
    auto rng2 = RandomNumberGenerator{}.get(-A, A);

    const Propmat k{rng(), rng2(), rng2(), rng2(), rng2(), rng2(), rng2()};
    arts::println("{:B,}", k);

    Matrix k_expm  = to_matrix(k);
    k_expm        *= -1;
    Matrix t_expm(4, 4);

    matrix_exp(t_expm, k_expm, 80);
    auto m     = rtepack::tran(k, k, 1)();
    auto mmat  = Matrix(m);
    mmat      -= t_expm;

    arts::println("{:B,}\n{:B,}\n{:B,}\n", t_expm, Matrix(m), mmat);
  }
}

void test_dexpm() {
  constexpr Numeric A     = 0.1;
  auto              rng   = RandomNumberGenerator{}.get(0.0, A);
  auto              rng2  = RandomNumberGenerator{}.get(-A, A);
  auto              drng  = RandomNumberGenerator{}.get(0.0, A);
  auto              drng2 = RandomNumberGenerator{}.get(-A, A);

  const auto gen = [a  = rng(),
                    da = drng(),
                    b  = rng2(),
                    db = drng2(),
                    c  = rng2(),
                    dc = drng2(),
                    d  = rng2(),
                    dd = drng2(),
                    u  = rng2(),
                    du = drng2(),
                    v  = rng2(),
                    dv = drng2(),
                    w  = rng2(),
                    dw = drng2()](Numeric x, bool deriv) -> Propmat {
    return deriv ? Propmat{da, db, dc, dd, du, dv, dw}
                 : Propmat{a + da * x, b + db * x, c + dc * x, d + dd * x, u + du * x, v + dv * x, w + dw * x};
  };

  const PropmatVector dk(1, gen(0.0, true));
  const Vector        dr{0};
  Muelmat             t{};
  MuelmatVector       dt(1, Muelmat::id());

  const Numeric       x = 1e-9;
  const PropmatVector dk2{};
  const Vector        dr2{};
  Muelmat             t2{};
  MuelmatVector       dt2{};

  Muelmat m = (t2 - t);
  for (Size i = 0; i < 4; i++) {
    for (Size j = 0; j < 4; j++) { m[i][j] /= dt[0][i][j] * x * 2.0; }
  }
  arts::println("{}", dt);
  arts::println("{}", m);
}

void test_inv() {
  constexpr Numeric A    = 0.1;
  auto              rng  = RandomNumberGenerator{}.get(0.0, A);
  auto              rng2 = RandomNumberGenerator{}.get(-A, A);
  Muelmat           m;
  const Propmat     k{rng(), rng2(), rng2(), rng2(), rng2(), rng2(), rng2()};

  Matrix k_inv = Vector{k.A(),
                        k.B(),
                        k.C(),
                        k.D(),
                        k.B(),
                        k.A(),
                        k.U(),
                        k.V(),
                        k.C(),
                        -k.U(),
                        k.A(),
                        k.W(),
                        k.D(),
                        -k.V(),
                        -k.W(),
                        k.A()}
                     .reshape(4, 4);
  Matrix inv_k(4, 4);

  constexpr Size N = 1000000;
  Numeric        sumup{};
  {
    DebugTime t("old inv");
    for (Size i = 0; i < N; i++) {
      inv(inv_k, k_inv);
      sumup += inv_k[0][0];
    }
  }
  {
    DebugTime t("inv");
    for (Size i = 0; i < N; i++) {
      m      = inv(k);
      sumup += m[0][0];
    }
  }
  std::cout << sumup << '\n';

  for (Size i = 0; i < 4; i++) {
    for (Size j = 0; j < 4; j++) { inv_k[i][j] /= m[i][j]; }
  }
  arts::print("{}\n", inv_k);
}

//! The compact scattering-plane Mueller matrix: its layout, and products that are those of the full matrix
void test_compact_planar_muelmat() {
  const rtepack::compact_planar_muelmat f{1.0, -0.3, 0.8, 0.6, 0.2, 0.5};
  const rtepack::muelmat                F = f.expand();
  const rtepack::muelmat expected{1.0, -0.3, 0.0, 0.0, -0.3, 0.8, 0.0, 0.0, 0.0, 0.0, 0.6, 0.2, 0.0, 0.0, -0.2, 0.5};
  const rtepack::muelmat L  = rtepack::stokes_rotation(std::cos(0.8), std::sin(0.8));
  const rtepack::muelmat LF = L * f, FL = f * L, FF = f * f, LF_ = L * F, FL_ = F * L, FF_ = F * F;
  for (Index i = 0; i < 4; i++) {
    for (Index j = 0; j < 4; j++) {
      const bool layout = F[i, j] == expected[i, j];
      // Equal up to floating-point contraction of the inlined products
      const auto close = [](Numeric a, Numeric b) {
        return std::abs(a - b) <= 4 * std::numeric_limits<Numeric>::epsilon();
      };
      const bool products = close(LF[i, j], LF_[i, j]) and close(FL[i, j], FL_[i, j]) and close(FF[i, j], FF_[i, j]);
      if (not layout) arts::user_error("compact_planar_muelmat expands wrongly at [{}, {}]", i, j);
      if (not products)
        arts::user_error("compact_planar_muelmat products must be those of the full matrix at [{}, {}]", i, j);
    }
  }
  if (f.F11() != 1.0 or f.F12() != -0.3 or f.F22() != 0.8 or f.F33() != 0.6 or f.F34() != 0.2 or f.F44() != 0.5)
    arts::user_error("compact_planar_muelmat accessors are in the wrong order");
  std::cout << "compact_planar_muelmat: layout, accessors and products OK\n";
}

//! rotated is the product of the rotations and the matrix, for a full and a compact one alike, and mirror is
//! D A D with D = diag(1, 1, -1, -1)
void test_rotated_and_mirror() {
  const rtepack::compact_planar_muelmat f{1.0, -0.3, 0.8, 0.6, 0.2, 0.5};
  const rtepack::muelmat A{0.9, -0.4, 0.3, 0.1, 0.2, 0.7, -0.6, 0.5, -0.8, 0.35, 0.45, -0.25, 0.15, -0.55, 0.65, 0.95};
  const Numeric          c1 = std::cos(0.8), s1 = std::sin(0.8), c2 = std::cos(-2.1), s2 = std::sin(-2.1);
  const rtepack::muelmat Z  = rtepack::rotated(f, c1, s1, c2, s2);
  const rtepack::muelmat Z_ = rtepack::stokes_rotation(c2, s2) * f * rtepack::stokes_rotation(c1, s1);
  const rtepack::muelmat Zf = rtepack::rotated(f.expand(), c1, s1, c2, s2);
  const rtepack::muelmat R  = rtepack::rotated(A, c1, s1, c2, s2);
  const rtepack::muelmat R_ = rtepack::stokes_rotation(c2, s2) * A * rtepack::stokes_rotation(c1, s1);
  const rtepack::muelmat D{1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0};
  const rtepack::muelmat M = rtepack::mirror(Z), M_ = D * Z * D;
  for (Index i = 0; i < 4; i++) {
    for (Index j = 0; j < 4; j++) {
      // Equal up to the rounding of the products
      const auto close = [](Numeric a, Numeric b) {
        return std::abs(a - b) <= 4 * std::numeric_limits<Numeric>::epsilon();
      };
      if (not close(Z[i, j], Z_[i, j]) or not close(Zf[i, j], Z_[i, j]))
        arts::user_error("rotated must be the product of the rotations and F at [{}, {}]", i, j);
      if (not close(R[i, j], R_[i, j]))
        arts::user_error("rotated must be the product of the rotations and A at [{}, {}]", i, j);
      if ((M[i, j] != M_[i, j])) arts::user_error("mirror must be D A D at [{}, {}]", i, j);
    }
  }
  std::cout << "rotated and mirror: the products OK\n";
}

//! A view of rtepack elements is a view of their values, with the element shape appended.  Each value is set
//! and checked through the element's own indexing.
void test_view() {
  StokvecVector s(3);
  for (Index i = 0; i < 3; i++)
    for (Index k = 0; k < 4; k++) s[i][k] = static_cast<Numeric>(10 * i + k);

  const StokvecVectorView sv = s;
  auto                    m  = view(sv);
  static_assert(std::same_as<decltype(m), MatrixView>);
  if (m.shape() != std::array<Index, 2>{3, 4}) arts::user_error("StokvecVector view shape {:B,}", m.shape());
  for (Index i = 0; i < 3; i++)
    for (Index k = 0; k < 4; k++)
      if (m[i, k] != s[i][k])
        arts::user_error("StokvecVector view value [{}, {}] is {}, expected {}", i, k, m[i, k], s[i][k]);

  // The view writes to the elements
  m[2, 1] = -1.0;
  if (s[2].Q() != -1.0) arts::user_error("Writing through the view set Q = {}, expected -1", s[2].Q());

  // Constant elements of rank 2 give a constant view of rank 4
  MuelmatMatrix M(2, 3);
  for (Index i = 0; i < 2; i++)
    for (Index j = 0; j < 3; j++)
      for (Index k = 0; k < 4; k++)
        for (Index l = 0; l < 4; l++) M[i, j][k, l] = static_cast<Numeric>(1000 * i + 100 * j + 10 * k + l);

  const MuelmatMatrix&                             cM  = M;
  const matpack::view_t<const rtepack::muelmat, 2> cMv = cM;
  auto                                             t   = view(cMv);
  static_assert(std::same_as<decltype(t), ConstTensor4View>);
  if (t.shape() != std::array<Index, 4>{2, 3, 4, 4}) arts::user_error("MuelmatMatrix view shape {:B,}", t.shape());
  for (Index i = 0; i < 2; i++)
    for (Index j = 0; j < 3; j++)
      for (Index k = 0; k < 4; k++)
        for (Index l = 0; l < 4; l++)
          if (t[i, j, k, l] != M[i, j][k, l])
            arts::user_error("MuelmatMatrix view value [{}, {}, {}, {}] is {}, expected {}",
                             i,
                             j,
                             k,
                             l,
                             t[i, j, k, l],
                             M[i, j][k, l]);

  // A compact type is viewed as its stored values, in the order of its accessors
  CompactPlanarMuelmatMatrix F(1, 2, rtepack::compact_planar_muelmat{1.0, -0.3, 0.8, 0.6, 0.2, 0.5});
  const matpack::view_t<rtepack::compact_planar_muelmat, 2> Fv = F;
  auto                                                      f  = view(Fv);
  static_assert(std::same_as<decltype(f), Tensor3View>);
  if (f.shape() != std::array<Index, 3>{1, 2, 6} or f[0, 1, 0] != F[0, 1].F11() or f[0, 1, 1] != F[0, 1].F12() or
      f[0, 1, 5] != F[0, 1].F44())
    arts::user_error("CompactPlanarMuelmatMatrix view has shape {:B,} and [0, 1] = {:B,}", f.shape(), f[0, 1]);

  std::cout << "view: the values of rtepack elements OK\n";
}

//! The rtepack types are fixed-size matpack types by derivation, so matpack's generic arithmetic applies to all
//! of them.  The expected values are computed by hand from the stored values.
void test_generic_arithmetic() {
  static_assert(matpack::any_cdata<rtepack::stokvec> and matpack::any_cdata<rtepack::muelmat> and
                matpack::any_cdata<rtepack::compact_planar_muelmat> and matpack::any_cdata<rtepack::jones>);
  static_assert(not matpack::any_cdata<Numeric> and not matpack::any_cdata<Vector> and
                not matpack::any_cdata<StokvecVector>);

  // A range of a rank-2 type iterates over rows, so its range size is its row count, not its element count
  if (stdr::size(rtepack::muelmat{}) != 4 or stdr::size(rtepack::jones{}) != 2 or stdr::size(rtepack::stokvec{}) != 4)
    arts::user_error("Range sizes {}, {} and {}, expected 4, 2 and 4",
                     stdr::size(rtepack::muelmat{}),
                     stdr::size(rtepack::jones{}),
                     stdr::size(rtepack::stokvec{}));

  // Values exact in binary, so every step is exact
  const rtepack::compact_planar_muelmat f{1.0, -0.25, 0.75, 0.5, 0.125, 0.375};
  const rtepack::compact_planar_muelmat g = 2 * f + f - f / 2.0 - f * 0.5;
  const std::array<Numeric, 6>          expected_g{2.0, -0.5, 1.5, 1.0, 0.25, 0.75};
  for (Size i = 0; i < 6; i++)
    if (g.data[i] != expected_g[i]) arts::user_error("compact_planar_muelmat arithmetic [{}] is {}", i, g.data[i]);

  const rtepack::stokvec       s = rtepack::stokvec{1.0, 2.0, 3.0, 4.0} - 0.5 * rtepack::stokvec{2.0, 2.0, 2.0, 2.0};
  const std::array<Numeric, 4> expected_s{0.0, 1.0, 2.0, 3.0};
  for (Size i = 0; i < 4; i++)
    if (s.data[i] != expected_s[i]) arts::user_error("stokvec arithmetic [{}] is {}", i, s.data[i]);

  std::cout << "generic arithmetic of rtepack types OK\n";
}

int main() {
  test_expm();
  test_dexpm();
  test_inv();
  test_compact_planar_muelmat();
  test_rotated_and_mirror();
  test_view();
  test_generic_arithmetic();
  return 0;
}
