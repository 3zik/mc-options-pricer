// Philox4x32-10 against published vectors.
#include <catch2/catch_test_macros.hpp>

#include "mcp/rng/philox.hpp"

using mcp::rng::Counter;
using mcp::rng::Key;
using mcp::rng::philox4x32_10;

// Known-answer vectors from the reference implementation, Random123
// (DEShawResearch/random123, tests/kat_vectors, lines "philox4x32 10").
TEST_CASE("Philox4x32-10 matches the Random123 known-answer vectors", "[philox]") {
    CHECK(philox4x32_10({0, 0, 0, 0}, {0, 0}) ==
          Counter{0x6627e8d5u, 0xe169c58du, 0xbc57ac4cu, 0x9b00dbd8u});

    CHECK(philox4x32_10({0xffffffffu, 0xffffffffu, 0xffffffffu, 0xffffffffu},
                        {0xffffffffu, 0xffffffffu}) ==
          Counter{0x408f276du, 0x41c83b0eu, 0xa20bc7c6u, 0x6d5451fdu});

    // Counter and key are digits of pi.
    CHECK(philox4x32_10({0x243f6a88u, 0x85a308d3u, 0x13198a2eu, 0x03707344u},
                        {0xa4093822u, 0x299f31d0u}) ==
          Counter{0xd16cfe09u, 0x94fdccebu, 0x5001e420u, 0x24126ea1u});
}

// C++26 [rand.predef]: the 10000th consecutive invocation of a default-
// constructed std::philox4x32 produces 1955073260. The default seed is
// 20111115 (key word 0), the engine emits 4 words per counter value starting
// from counter 0, so output number 10000 is word 3 of counter 2499.
TEST_CASE("Philox4x32-10 matches the C++26 std::philox4x32 check value", "[philox]") {
    const Counter out = philox4x32_10({2499, 0, 0, 0}, {20111115u, 0});
    CHECK(out[3] == 1955073260u);
}

TEST_CASE("Philox is usable in constant expressions", "[philox]") {
    static_assert(philox4x32_10({0, 0, 0, 0}, {0, 0})[0] == 0x6627e8d5u);
    SUCCEED();
}

TEST_CASE("to_open_unit stays strictly inside (0, 1)", "[philox]") {
    using mcp::rng::to_open_unit;
    CHECK(to_open_unit(0, 0) == 0x1.0p-53);
    CHECK(to_open_unit(0xffffffffu, 0xffffffffu) == 1.0 - 0x1.0p-53);
    CHECK(to_open_unit(0xffffffffu, 0xffffffffu) < 1.0);
    // Reflection symmetry u -> 1 - u is exact.
    CHECK(1.0 - to_open_unit(0, 0) == to_open_unit(0xffffffffu, 0xffffffffu));
}
