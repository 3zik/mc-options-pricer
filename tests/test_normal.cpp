// Inverse normal CDF and the Philox normal source.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/rng/inverse_normal.hpp"
#include "mcp/rng/normal_source.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using mcp::analytic::normal_cdf;
using mcp::rng::inverse_normal_cdf;

TEST_CASE("inverse_normal_cdf hits textbook quantiles", "[normal]") {
    CHECK(inverse_normal_cdf(0.5) == 0.0);
    CHECK_THAT(inverse_normal_cdf(0.975), WithinRel(1.959963984540054, 1e-14));
    CHECK_THAT(inverse_normal_cdf(0.84134474606854293), WithinRel(1.0, 1e-14));
    CHECK_THAT(inverse_normal_cdf(0.001), WithinRel(-3.090232306167813, 1e-14));
}

// Independent reference: the erfc-based CDF. The round trip is ill-conditioned
// in the tails: a relative error e in x becomes roughly x^2 * e in p (because
// d log(Phi) / d log(x) ~ -x^2 for large |x|). So the tolerance on p is
// 8 * machine-epsilon * (1 + x^2): a few ulps of error in x itself.
// The sweep covers all three branches of AS 241 (central, tail, far tail), so
// a wrong coefficient in any of them fails here.
TEST_CASE("normal_cdf(inverse_normal_cdf(p)) == p across all branches", "[normal]") {
    const auto check = [](double p) {
        const double x = inverse_normal_cdf(p);
        const double tol = 8.0 * std::numeric_limits<double>::epsilon() * (1.0 + x * x);
        CHECK_THAT(normal_cdf(x), WithinRel(p, tol));
    };
    for (int e = -300; e <= -1; ++e) check(std::pow(10.0, e));  // lower tail
    for (int i = 1; i < 1000; ++i) check(i / 1000.0);  // centre and shoulders
}

// Antithetic sampling relies on this. u and 1 - u are both exactly
// representable for every u that to_open_unit can return.
TEST_CASE("inverse_normal_cdf is odd about p = 0.5, exactly", "[normal]") {
    using mcp::rng::to_open_unit;
    CHECK(inverse_normal_cdf(1.0 - to_open_unit(0, 0)) == -inverse_normal_cdf(to_open_unit(0, 0)));
    for (std::uint32_t i = 0; i < 10000; ++i) {
        const auto r = mcp::rng::philox4x32_10({i, 0, 0, 0}, {99, 0});
        const double u = to_open_unit(r[0], r[1]);
        CHECK(inverse_normal_cdf(1.0 - u) == -inverse_normal_cdf(u));
    }
}

TEST_CASE("PhiloxNormal: fill agrees bitwise with fill_pair", "[normal]") {
    const mcp::rng::PhiloxNormal src(123);
    std::vector<double> z0(257), z1(257), a(257), b(257);
    src.fill_pair(1000, 7, z0, z1);
    src.fill(1000, 14, a);
    src.fill(1000, 15, b);
    CHECK(z0 == a);
    CHECK(z1 == b);
}

TEST_CASE("PhiloxNormal: a path's normals do not depend on the block it is in", "[normal]") {
    const mcp::rng::PhiloxNormal src(123);
    std::vector<double> whole(100), part(40);
    src.fill(0, 3, whole);
    src.fill(60, 3, part);
    for (std::size_t i = 0; i < part.size(); ++i) CHECK(whole[60 + i] == part[i]);
}

// Raw sample moments of n = 1e6 normals. For Z ~ N(0,1) the standard
// deviation of the sample mean of Z^k is sqrt(Var(Z^k) / n), with
//   Var(Z) = 1, Var(Z^2) = 2, Var(Z^3) = 15, Var(Z^4) = 105 - 9 = 96.
// Tolerance: 4 standard deviations each.
TEST_CASE("PhiloxNormal: sample moments are within 4 sigma of N(0,1)", "[normal]") {
    const std::size_t n = 1'000'000;
    const mcp::rng::PhiloxNormal src(2026);
    std::vector<double> z(n);
    src.fill(0, 0, z);

    double m1 = 0, m2 = 0, m3 = 0, m4 = 0;
    for (const double x : z) {
        m1 += x;
        m2 += x * x;
        m3 += x * x * x;
        m4 += x * x * x * x;
    }
    const double dn = static_cast<double>(n);
    CHECK_THAT(m1 / dn, WithinAbs(0.0, 4.0 / std::sqrt(dn)));
    CHECK_THAT(m2 / dn, WithinAbs(1.0, 4.0 * std::sqrt(2.0 / dn)));
    CHECK_THAT(m3 / dn, WithinAbs(0.0, 4.0 * std::sqrt(15.0 / dn)));
    CHECK_THAT(m4 / dn, WithinAbs(3.0, 4.0 * std::sqrt(96.0 / dn)));
}

// Different dimensions, different seeds and adjacent paths must be
// uncorrelated. Sample correlation of n independent pairs ~ N(0, 1/n).
TEST_CASE("PhiloxNormal: streams are uncorrelated within 4 sigma", "[normal][slow]") {
    const std::size_t n = 1'000'000;
    const double tol = 4.0 / std::sqrt(static_cast<double>(n));
    std::vector<double> a(n), b(n);
    const auto corr = [&] {
        double s = 0;
        for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i];
        return s / static_cast<double>(n);
    };

    const mcp::rng::PhiloxNormal s1(7), s2(8);
    s1.fill(0, 0, a);
    s1.fill(0, 1, b);  // two halves of the same Philox call
    CHECK_THAT(corr(), WithinAbs(0.0, tol));
    s1.fill(0, 2, b);  // next counter
    CHECK_THAT(corr(), WithinAbs(0.0, tol));
    s2.fill(0, 0, b);  // adjacent seed
    CHECK_THAT(corr(), WithinAbs(0.0, tol));
    s1.fill(1, 0, b);  // lag-1 across paths
    CHECK_THAT(corr(), WithinAbs(0.0, tol));
}
