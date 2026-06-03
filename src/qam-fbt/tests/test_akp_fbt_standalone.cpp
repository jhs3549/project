// test_akp_fbt_standalone.cpp — OpenFHE AKP-FBT smoke test (built only
// with QAMFBT_WITH_OPENFHE). A random LUT must be recovered exactly
// after Re+round decoding.
// Uses the OpenFHE-1.4.0-backed wrapper at the Table A1 log_p=4 row
// (N=2^16).

#include "../src/baseline/akp_fbt_wrapper.h"

#include <cstdint>
#include <cstdio>
#include <memory>
#include <random>
#include <vector>

using namespace qamfbt::baseline;

static int pass = 0, fail = 0;
#define CHECK(c, m) do { if (c) { ++pass; std::printf("  PASS: %s\n", m); } \
    else { ++fail; std::printf("  FAIL: %s\n", m); } } while (0)

int main() {
    std::printf("=== test_akp_fbt_standalone (exact gate) ===\n");

    const std::uint32_t log_p = 4;             // Table A1 row, N=2^16
    const std::int64_t  P = 1LL << log_p;

    // Random LUT f: [0,P) → [0,P), fixed seed.
    std::mt19937_64 rng(42);
    std::uniform_int_distribution<std::int64_t> dist(0, P - 1);
    auto table = std::make_shared<std::vector<std::int64_t>>(P);
    for (std::int64_t i = 0; i < P; ++i) (*table)[i] = dist(rng);
    auto f = [table, P](std::int64_t x) -> std::int64_t {
        x = ((x % P) + P) % P;
        return (*table)[x];
    };

    AkpFbtConfig cfg;
    cfg.log_p = log_p;
    cfg.rng_seed = 123;
    auto r = RunStandaloneAkpFbt(cfg, f);

    std::printf("  built=%d ran=%d  setup=%.0f ms  eval=%.0f ms\n",
                int(r.built), int(r.ran), r.setup_ms, r.eval_ms);
    std::printf("  ring_dim=%u depth=%u  max_abs_err=%.0f  exact=%d\n",
                r.ring_dim, r.mult_depth, r.max_abs_err, int(r.exact));

    CHECK(r.built, "OpenFHE context + EvalFBTSetup built");
    CHECK(r.ran,   "EvalFBT executed + decrypted");
    CHECK(r.scaling_constraint_ok, "PInput==POutput scaling invariant");
    CHECK(r.exact, "random LUT recovered EXACTLY (max_abs_err == 0)");

    std::printf("\nPASS=%d FAIL=%d\n", pass, fail);
    return fail == 0 ? 0 : 1;
}
