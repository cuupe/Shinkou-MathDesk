#include "../src/bigint.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    RischArena ar;
    ra_init(&ar, 16u * 1024u * 1024u, 5000000LL);
    char buf[512];
    int ok = 0;

    /* 1. Large powers and Knuth Algorithm D division */
    BigInt p100 = bi_pow(&ar, bi_from_i64(2), 100);
    assert(bi_to_str(&ar, p100, buf, sizeof buf));
    assert(strcmp(buf, "1267650600228229401496703205376") == 0);

    BigInt a = bi_from_str(&ar, "98765432109876543210987654321098765432109876543210", &ok);
    assert(ok);
    BigInt b = bi_from_str(&ar, "123456789012345678901234567890", &ok);
    assert(ok);
    BigInt q, r;
    bi_divmod(&ar, a, b, &q, &r);
    BigInt recon = bi_add(&ar, bi_mul(&ar, q, b), r);
    assert(bi_eq(recon, a));
    assert(bi_cmp_abs(r, b) < 0);

    /* Multi-limb GCD and LCM */
    BigInt g = bi_gcd(&ar, bi_mul(&ar, a, p100), bi_mul(&ar, b, p100));
    BigInt g0 = bi_gcd(&ar, a, b);
    assert(bi_eq(g, bi_mul(&ar, g0, p100)));

    /* Perfect squares and cubes */
    BigInt root;
    BigInt sq = bi_mul(&ar, b, b);
    assert(bi_is_perfect_square(&ar, sq, &root) && bi_eq(root, b));
    assert(!bi_is_perfect_square(&ar, bi_add(&ar, sq, bi_one()), &root));
    BigInt cu = bi_pow(&ar, bi_from_i64(-1234567), 3);
    assert(bi_is_perfect_power(&ar, cu, 3, &root) && bi_eq(root, bi_from_i64(-1234567)));

    /* Exact BigQ literals & arithmetic beyond int64 */
    BigQ x = bq_from_literal(&ar, "9007199254740993.125", &ok);
    assert(ok);
    BigQ y = bq_from_literal(&ar, "0.125", &ok);
    assert(ok);
    BigQ d = bq_sub(&ar, x, y);
    int64_t iv = 0;
    assert(bq_to_i64(d, &iv) && iv == 9007199254740993LL);

    BigQ big1 = bq_pow(&ar, bq_from_frac(&ar, 3, 7), 40);
    BigQ big2 = bq_pow(&ar, bq_from_frac(&ar, 7, 3), 40);
    assert(bq_is_one(bq_mul(&ar, big1, big2)));

    /* Linear solver & nullspace */
    BigQ A[6] = {
        bq_from_i64(2), bq_from_i64(1), bq_from_i64(-1),
        bq_from_i64(4), bq_from_i64(-6), bq_from_i64(0)
    };
    BigQ rhs[2] = { bq_from_i64(5), bq_from_i64(-2) };
    BigQ sol[3];
    assert(bq_solve_linear(&ar, A, rhs, 2, 3, sol) == 1);
    /* Verify A*sol == rhs */
    for (int i = 0; i < 2; i++) {
        BigQ s = bq_zero();
        for (int j = 0; j < 3; j++) s = bq_add(&ar, s, bq_mul(&ar, A[i * 3 + j], sol[j]));
        assert(bq_eq(s, rhs[i]));
    }
    BigQ basis[9];
    int nullity = bq_nullspace(&ar, A, 2, 3, basis);
    assert(nullity == 1);
    for (int i = 0; i < 2; i++) {
        BigQ s = bq_zero();
        for (int j = 0; j < 3; j++) s = bq_add(&ar, s, bq_mul(&ar, A[i * 3 + j], basis[j]));
        assert(bq_is_zero(s));
    }

    assert(!ar.aborted);
    ra_destroy(&ar);
    puts("BigInt & BigQ exact arithmetic passed.");
    return 0;
}
