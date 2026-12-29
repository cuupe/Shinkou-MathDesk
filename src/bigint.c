/* Arbitrary-precision signed integers, reduced rationals, arena allocator,
   and exact rational linear algebra for the full Risch engine. */
#include "bigint.h"
#include <ctype.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define SLAB_DEFAULT (64u * 1024u)
#define MAX_LIMBS 16384

void ra_init(RischArena *a, size_t max_bytes, int64_t max_steps) {
    memset(a, 0, sizeof *a);
    a->max_bytes = max_bytes ? max_bytes : (64u * 1024u * 1024u);
    a->max_steps = max_steps ? max_steps : 20000000LL;
}

void ra_destroy(RischArena *a) {
    if (!a) return;
    RASlab *s = a->head;
    while (s) {
        RASlab *next = s->next;
        free(s);
        s = next;
    }
    a->head = NULL;
    a->total_bytes = 0;
}

int ra_tick(RischArena *a, int64_t cost) {
    if (!a) return 1;
    if (a->aborted) return 0;
    a->steps += cost;
    if (a->steps > a->max_steps) {
        a->aborted = 1;
        return 0;
    }
    return 1;
}

void *ra_alloc(RischArena *a, size_t bytes) {
    if (!a || a->aborted) return NULL;
    if (bytes == 0) bytes = 8;
    size_t aligned = (bytes + 7u) & ~(size_t)7u;
    if (aligned < bytes) { a->aborted = 1; return NULL; }
    if (a->head && a->head->cap - a->head->used >= aligned) {
        void *ptr = a->head->data + a->head->used;
        a->head->used += aligned;
        return ptr;
    }
    size_t cap = aligned > SLAB_DEFAULT ? aligned : SLAB_DEFAULT;
    if (cap > a->max_bytes || a->total_bytes > a->max_bytes - cap) {
        a->aborted = 1;
        return NULL;
    }
    RASlab *s = malloc(sizeof(RASlab) + cap);
    if (!s) {
        a->aborted = 1;
        return NULL;
    }
    s->next = a->head;
    s->used = aligned;
    s->cap = cap;
    a->head = s;
    a->total_bytes += cap;
    return s->data;
}

void *ra_calloc(RischArena *a, size_t count, size_t elem_size) {
    if (!a || a->aborted) return NULL;
    if (count && elem_size > SIZE_MAX / count) { a->aborted = 1; return NULL; }
    size_t bytes = count * elem_size;
    void *p = ra_alloc(a, bytes);
    if (p && bytes) memset(p, 0, bytes);
    return p;
}

static BigInt bi_pack(RischArena *a, int sign, const uint32_t *limbs, int len) {
    while (len > 0 && limbs[len - 1] == 0) len--;
    BigInt r = {0, 0, {0, 0}, NULL};
    if (len == 0 || sign == 0) return r;
    if (len > MAX_LIMBS) {
        if (a) a->aborted = 1;
        return r;
    }
    r.sign = sign < 0 ? -1 : 1;
    r.len = len;
    if (len <= 2) {
        r.sso[0] = limbs[0];
        if (len == 2) r.sso[1] = limbs[1];
        r.d = NULL;
    } else {
        uint32_t *buf = ra_alloc(a, (size_t)len * sizeof(uint32_t));
        if (!buf) return bi_zero();
        memcpy(buf, limbs, (size_t)len * sizeof(uint32_t));
        r.d = buf;
    }
    return r;
}

BigInt bi_zero(void) {
    BigInt r = {0, 0, {0, 0}, NULL};
    return r;
}

BigInt bi_one(void) {
    BigInt r = {1, 1, {1, 0}, NULL};
    return r;
}

BigInt bi_from_u64(uint64_t v) {
    BigInt r = {0, 0, {0, 0}, NULL};
    if (v == 0) return r;
    r.sign = 1;
    r.sso[0] = (uint32_t)(v & 0xffffffffu);
    r.sso[1] = (uint32_t)(v >> 32);
    r.len = r.sso[1] ? 2 : 1;
    return r;
}

BigInt bi_from_i64(int64_t v) {
    if (v == 0) return bi_zero();
    uint64_t mag = v < 0 ? (uint64_t)(-(v + 1)) + 1u : (uint64_t)v;
    BigInt r = bi_from_u64(mag);
    if (v < 0) r.sign = -1;
    return r;
}

int bi_is_zero(BigInt a) { return a.sign == 0; }
int bi_is_one(BigInt a) { return a.sign == 1 && a.len == 1 && bi_limbs(&a)[0] == 1; }
int bi_is_neg_one(BigInt a) { return a.sign == -1 && a.len == 1 && bi_limbs(&a)[0] == 1; }

int bi_fits_u64(BigInt a, uint64_t *out) {
    if (a.sign < 0 || a.len > 2) return 0;
    if (a.sign == 0) { if (out) *out = 0; return 1; }
    uint64_t v = (uint64_t)a.sso[0];
    if (a.len == 2) v |= ((uint64_t)a.sso[1]) << 32;
    if (out) *out = v;
    return 1;
}

int bi_fits_i64(BigInt a, int64_t *out) {
    if (a.len > 2) return 0;
    if (a.sign == 0) { if (out) *out = 0; return 1; }
    uint64_t mag = (uint64_t)a.sso[0];
    if (a.len == 2) mag |= ((uint64_t)a.sso[1]) << 32;
    if (a.sign > 0) {
        if (mag > (uint64_t)INT64_MAX) return 0;
        if (out) *out = (int64_t)mag;
        return 1;
    } else {
        if (mag > (uint64_t)INT64_MAX + 1u) return 0;
        if (out) *out = mag == (uint64_t)INT64_MAX + 1u ? INT64_MIN : -(int64_t)mag;
        return 1;
    }
}

BigInt bi_neg(BigInt a) {
    a.sign = -a.sign;
    return a;
}

BigInt bi_abs(BigInt a) {
    if (a.sign < 0) a.sign = 1;
    return a;
}

int bi_cmp_abs(BigInt a, BigInt b) {
    if (a.len != b.len) return a.len < b.len ? -1 : 1;
    const uint32_t *al = bi_limbs(&a), *bl = bi_limbs(&b);
    for (int i = a.len - 1; i >= 0; i--) {
        if (al[i] != bl[i]) return al[i] < bl[i] ? -1 : 1;
    }
    return 0;
}

int bi_cmp(BigInt a, BigInt b) {
    if (a.sign != b.sign) return a.sign < b.sign ? -1 : 1;
    if (a.sign == 0) return 0;
    int c = bi_cmp_abs(a, b);
    return a.sign > 0 ? c : -c;
}

int bi_eq(BigInt a, BigInt b) {
    return bi_cmp(a, b) == 0;
}

int bi_bitlen(BigInt a) {
    if (a.sign == 0) return 0;
    uint32_t top = bi_limbs(&a)[a.len - 1];
    int bits = (a.len - 1) * 32;
    while (top) { bits++; top >>= 1; }
    return bits;
}

static BigInt bi_add_abs(RischArena *a, int sign, BigInt x, BigInt y) {
    if (x.len < y.len) { BigInt t = x; x = y; y = t; }
    int n = x.len, m = y.len;
    if (n == 0) return bi_zero();
    uint32_t stack_buf[64];
    uint32_t *out = (n + 1 <= 64) ? stack_buf : ra_alloc(a, (size_t)(n + 1) * sizeof(uint32_t));
    if (!out) return bi_zero();
    const uint32_t *xl = bi_limbs(&x), *yl = bi_limbs(&y);
    uint64_t carry = 0;
    for (int i = 0; i < m; i++) {
        uint64_t s = (uint64_t)xl[i] + yl[i] + carry;
        out[i] = (uint32_t)s;
        carry = s >> 32;
    }
    for (int i = m; i < n; i++) {
        uint64_t s = (uint64_t)xl[i] + carry;
        out[i] = (uint32_t)s;
        carry = s >> 32;
    }
    out[n] = (uint32_t)carry;
    return bi_pack(a, sign, out, n + (carry != 0));
}

/* Assumes |x| >= |y|. */
static BigInt bi_sub_abs(RischArena *a, int sign, BigInt x, BigInt y) {
    int n = x.len, m = y.len;
    uint32_t stack_buf[64];
    uint32_t *out = (n <= 64) ? stack_buf : ra_alloc(a, (size_t)n * sizeof(uint32_t));
    if (!out) return bi_zero();
    const uint32_t *xl = bi_limbs(&x), *yl = bi_limbs(&y);
    int64_t borrow = 0;
    for (int i = 0; i < m; i++) {
        int64_t d = (int64_t)xl[i] - (int64_t)yl[i] - borrow;
        if (d < 0) { d += ((int64_t)1 << 32); borrow = 1; }
        else borrow = 0;
        out[i] = (uint32_t)d;
    }
    for (int i = m; i < n; i++) {
        int64_t d = (int64_t)xl[i] - borrow;
        if (d < 0) { d += ((int64_t)1 << 32); borrow = 1; }
        else borrow = 0;
        out[i] = (uint32_t)d;
    }
    return bi_pack(a, sign, out, n);
}

BigInt bi_add(RischArena *a, BigInt x, BigInt y) {
    if (x.sign == 0) return y;
    if (y.sign == 0) return x;
    if (x.sign == y.sign) return bi_add_abs(a, x.sign, x, y);
    int c = bi_cmp_abs(x, y);
    if (c == 0) return bi_zero();
    if (c > 0) return bi_sub_abs(a, x.sign, x, y);
    return bi_sub_abs(a, y.sign, y, x);
}

BigInt bi_sub(RischArena *a, BigInt x, BigInt y) {
    return bi_add(a, x, bi_neg(y));
}

BigInt bi_mul_u32(RischArena *a, BigInt x, uint32_t m) {
    if (x.sign == 0 || m == 0) return bi_zero();
    if (m == 1) return x;
    int n = x.len;
    uint32_t stack_buf[64];
    uint32_t *out = (n + 1 <= 64) ? stack_buf : ra_alloc(a, (size_t)(n + 1) * sizeof(uint32_t));
    if (!out) return bi_zero();
    const uint32_t *xl = bi_limbs(&x);
    uint64_t carry = 0;
    for (int i = 0; i < n; i++) {
        uint64_t p = (uint64_t)xl[i] * m + carry;
        out[i] = (uint32_t)p;
        carry = p >> 32;
    }
    out[n] = (uint32_t)carry;
    return bi_pack(a, x.sign, out, n + (carry != 0));
}

BigInt bi_mul(RischArena *a, BigInt x, BigInt y) {
    if (x.sign == 0 || y.sign == 0) return bi_zero();
    int sign = x.sign * y.sign;
    if (x.len == 1 && y.len == 1) {
        uint64_t p = (uint64_t)x.sso[0] * y.sso[0];
        BigInt r = bi_from_u64(p);
        r.sign = sign;
        return r;
    }
    int n = x.len, m = y.len, tot = n + m;
    if (tot > MAX_LIMBS || !ra_tick(a, (int64_t)n * m / 4 + 1)) {
        if (a) a->aborted = 1;
        return bi_zero();
    }
    uint32_t stack_buf[128];
    uint32_t *out = (tot <= 128) ? stack_buf : ra_alloc(a, (size_t)tot * sizeof(uint32_t));
    if (!out) return bi_zero();
    memset(out, 0, (size_t)tot * sizeof(uint32_t));
    const uint32_t *xl = bi_limbs(&x), *yl = bi_limbs(&y);
    for (int i = 0; i < n; i++) {
        uint64_t xi = xl[i], carry = 0;
        if (!xi) continue;
        for (int j = 0; j < m; j++) {
            uint64_t cur = (uint64_t)out[i + j] + xi * yl[j] + carry;
            out[i + j] = (uint32_t)cur;
            carry = cur >> 32;
        }
        out[i + m] = (uint32_t)carry;
    }
    return bi_pack(a, sign, out, tot);
}

/* Knuth Algorithm D for multi-limb unsigned division: u / v -> q, r.
   Signs follow C truncating division: x = q*y + r, |r| < |y|, sign(r) == sign(x) or 0. */
void bi_divmod(RischArena *a, BigInt x, BigInt y, BigInt *q_out, BigInt *r_out) {
    if (y.sign == 0) {
        if (a) a->aborted = 1;
        if (q_out) *q_out = bi_zero();
        if (r_out) *r_out = bi_zero();
        return;
    }
    if (x.sign == 0) {
        if (q_out) *q_out = bi_zero();
        if (r_out) *r_out = bi_zero();
        return;
    }
    int c = bi_cmp_abs(x, y);
    if (c < 0) {
        if (q_out) *q_out = bi_zero();
        if (r_out) *r_out = x;
        return;
    }
    int qsign = x.sign * y.sign;
    if (c == 0) {
        if (q_out) { BigInt one = bi_one(); one.sign = qsign; *q_out = one; }
        if (r_out) *r_out = bi_zero();
        return;
    }
    /* Fast path: both fit in uint64_t */
    if (x.len <= 2 && y.len <= 2) {
        uint64_t ux = (uint64_t)x.sso[0] | (x.len == 2 ? ((uint64_t)x.sso[1] << 32) : 0);
        uint64_t uy = (uint64_t)y.sso[0] | (y.len == 2 ? ((uint64_t)y.sso[1] << 32) : 0);
        if (q_out) {
            BigInt q = bi_from_u64(ux / uy);
            if (!bi_is_zero(q)) q.sign = qsign;
            *q_out = q;
        }
        if (r_out) {
            BigInt r = bi_from_u64(ux % uy);
            if (!bi_is_zero(r)) r.sign = x.sign;
            *r_out = r;
        }
        return;
    }
    const uint32_t *xl = bi_limbs(&x), *yl = bi_limbs(&y);
    int m_len = x.len, n = y.len;
    /* Single-limb divisor fast path */
    if (n == 1) {
        uint32_t d = yl[0];
        uint32_t stack_q[64];
        uint32_t *ql = (m_len <= 64) ? stack_q : ra_alloc(a, (size_t)m_len * sizeof(uint32_t));
        if (!ql) { if (q_out) *q_out = bi_zero(); if (r_out) *r_out = bi_zero(); return; }
        uint64_t rem = 0;
        for (int i = m_len - 1; i >= 0; i--) {
            uint64_t cur = (rem << 32) | xl[i];
            ql[i] = (uint32_t)(cur / d);
            rem = cur % d;
        }
        if (q_out) *q_out = bi_pack(a, qsign, ql, m_len);
        if (r_out) {
            BigInt r = bi_from_u64(rem);
            if (!bi_is_zero(r)) r.sign = x.sign;
            *r_out = r;
        }
        return;
    }

    if (!ra_tick(a, (int64_t)(m_len - n + 1) * n / 2 + 1)) {
        if (q_out) *q_out = bi_zero();
        if (r_out) *r_out = bi_zero();
        return;
    }

    /* Full Knuth Algorithm D (n >= 2, m_len >= n) */
    int m = m_len - n;
    uint32_t *un = ra_alloc(a, (size_t)(m_len + 1) * sizeof(uint32_t));
    uint32_t *vn = ra_alloc(a, (size_t)n * sizeof(uint32_t));
    uint32_t *qn = ra_alloc(a, (size_t)(m + 1) * sizeof(uint32_t));
    if (!un || !vn || !qn) {
        if (q_out) *q_out = bi_zero();
        if (r_out) *r_out = bi_zero();
        return;
    }

    /* D1: Normalize so vn[n-1] >= 2^31 */
    int shift = 0;
    uint32_t top = yl[n - 1];
    while ((top & 0x80000000u) == 0) { top <<= 1; shift++; }

    if (shift == 0) {
        memcpy(vn, yl, (size_t)n * sizeof(uint32_t));
        memcpy(un, xl, (size_t)m_len * sizeof(uint32_t));
        un[m_len] = 0;
    } else {
        for (int i = n - 1; i > 0; i--)
            vn[i] = (yl[i] << shift) | (yl[i - 1] >> (32 - shift));
        vn[0] = yl[0] << shift;
        un[m_len] = xl[m_len - 1] >> (32 - shift);
        for (int i = m_len - 1; i > 0; i--)
            un[i] = (xl[i] << shift) | (xl[i - 1] >> (32 - shift));
        un[0] = xl[0] << shift;
    }

    /* D2..D7: Loop j = m down to 0 */
    const uint64_t base = (uint64_t)1 << 32;
    for (int j = m; j >= 0; j--) {
        uint64_t num = ((uint64_t)un[j + n] << 32) | un[j + n - 1];
        uint64_t qhat = num / vn[n - 1];
        uint64_t rhat = num % vn[n - 1];
        while (qhat >= base || qhat * vn[n - 2] > (rhat << 32) + un[j + n - 2]) {
            qhat--;
            rhat += vn[n - 1];
            if (rhat >= base) break;
        }
        /* D4: Multiply and subtract qhat * vn from un[j..j+n] (unsigned C99) */
        uint64_t borrow = 0;
        for (int i = 0; i < n; i++) {
            uint64_t p = qhat * vn[i] + borrow;
            uint32_t sub = (uint32_t)p;
            borrow = (p >> 32) + (un[j + i] < sub ? 1u : 0u);
            un[j + i] -= sub;
        }
        int underflow = un[j + n] < borrow;
        un[j + n] = (uint32_t)((uint64_t)un[j + n] - borrow);
        qn[j] = (uint32_t)qhat;
        /* D6: Add back if borrow */
        if (underflow) {
            qn[j]--;
            uint64_t carry = 0;
            for (int i = 0; i < n; i++) {
                uint64_t s = (uint64_t)un[j + i] + vn[i] + carry;
                un[j + i] = (uint32_t)s;
                carry = s >> 32;
            }
            un[j + n] = (uint32_t)((uint64_t)un[j + n] + carry);
        }
    }

    if (q_out) *q_out = bi_pack(a, qsign, qn, m + 1);
    if (r_out) {
        if (shift > 0) {
            for (int i = 0; i < n - 1; i++)
                un[i] = (un[i] >> shift) | (un[i + 1] << (32 - shift));
            un[n - 1] >>= shift;
        }
        *r_out = bi_pack(a, x.sign, un, n);
    }
}

BigInt bi_div(RischArena *a, BigInt x, BigInt y) {
    BigInt q;
    bi_divmod(a, x, y, &q, NULL);
    return q;
}

BigInt bi_mod(RischArena *a, BigInt x, BigInt y) {
    BigInt r;
    bi_divmod(a, x, y, NULL, &r);
    return r;
}

static uint64_t gcd_u64(uint64_t u, uint64_t v) {
    while (v) { uint64_t t = u % v; u = v; v = t; }
    return u;
}

BigInt bi_gcd(RischArena *a, BigInt x, BigInt y) {
    x = bi_abs(x);
    y = bi_abs(y);
    if (x.sign == 0) return y;
    if (y.sign == 0) return x;
    while (!bi_is_zero(y) && (!a || !a->aborted)) {
        if (x.len <= 2 && y.len <= 2) {
            uint64_t ux = (uint64_t)x.sso[0] | (x.len == 2 ? ((uint64_t)x.sso[1] << 32) : 0);
            uint64_t uy = (uint64_t)y.sso[0] | (y.len == 2 ? ((uint64_t)y.sso[1] << 32) : 0);
            return bi_from_u64(gcd_u64(ux, uy));
        }
        BigInt r = bi_mod(a, x, y);
        x = y;
        y = r;
    }
    return x;
}

BigInt bi_lcm(RischArena *a, BigInt x, BigInt y) {
    if (bi_is_zero(x) || bi_is_zero(y)) return bi_zero();
    BigInt g = bi_gcd(a, x, y);
    return bi_abs(bi_mul(a, bi_div(a, x, g), y));
}

BigInt bi_pow(RischArena *a, BigInt base, int exp) {
    if (exp < 0) { if (a) a->aborted = 1; return bi_zero(); }
    if (exp == 0) return bi_one();
    BigInt r = bi_one();
    while (exp > 0 && (!a || !a->aborted)) {
        if (exp & 1) r = bi_mul(a, r, base);
        exp >>= 1;
        if (exp) base = bi_mul(a, base, base);
    }
    return r;
}

uint32_t bi_mod_u32(BigInt x, uint32_t p) {
    if (p == 0 || x.sign == 0) return 0;
    const uint32_t *xl = bi_limbs(&x);
    uint64_t rem = 0;
    for (int i = x.len - 1; i >= 0; i--) {
        rem = ((rem << 32) | xl[i]) % p;
    }
    if (x.sign < 0 && rem != 0) rem = p - rem;
    return (uint32_t)rem;
}

static BigInt bi_shr1(RischArena *a, BigInt x) {
    if (x.sign == 0) return bi_zero();
    const uint32_t *xl = bi_limbs(&x);
    uint32_t stack_buf[64];
    uint32_t *out = (x.len <= 64) ? stack_buf : ra_alloc(a, (size_t)x.len * sizeof(uint32_t));
    if (!out) return bi_zero();
    uint32_t carry = 0;
    for (int i = x.len - 1; i >= 0; i--) {
        out[i] = (xl[i] >> 1) | (carry << 31);
        carry = xl[i] & 1u;
    }
    return bi_pack(a, x.sign, out, x.len);
}

static BigInt bi_shl_bits(RischArena *a, BigInt x, int bits) {
    if (x.sign == 0 || bits <= 0) return x;
    int word_shift = bits / 32, bit_shift = bits % 32;
    int n = x.len + word_shift + (bit_shift ? 1 : 0);
    if (n > MAX_LIMBS) { if (a) a->aborted = 1; return bi_zero(); }
    uint32_t *out = ra_calloc(a, (size_t)n, sizeof(uint32_t));
    if (!out) return bi_zero();
    const uint32_t *xl = bi_limbs(&x);
    if (bit_shift == 0) {
        memcpy(out + word_shift, xl, (size_t)x.len * sizeof(uint32_t));
    } else {
        uint32_t carry = 0;
        for (int i = 0; i < x.len; i++) {
            out[i + word_shift] = (xl[i] << bit_shift) | carry;
            carry = xl[i] >> (32 - bit_shift);
        }
        out[x.len + word_shift] = carry;
    }
    return bi_pack(a, x.sign, out, n);
}

int bi_is_perfect_square(RischArena *a, BigInt n, BigInt *root_out) {
    if (n.sign < 0) return 0;
    if (n.sign == 0) { if (root_out) *root_out = bi_zero(); return 1; }
    if (bi_is_one(n)) { if (root_out) *root_out = bi_one(); return 1; }
    int bits = bi_bitlen(n);
    BigInt x = bi_shl_bits(a, bi_one(), (bits + 1) / 2);
    for (int iter = 0; iter < 512 && (!a || !a->aborted); iter++) {
        BigInt q = bi_div(a, n, x);
        BigInt next = bi_shr1(a, bi_add(a, x, q));
        if (bi_cmp(next, x) >= 0) break;
        x = next;
    }
    BigInt sq = bi_mul(a, x, x);
    if (bi_eq(sq, n)) {
        if (root_out) *root_out = x;
        return 1;
    }
    return 0;
}

int bi_is_perfect_power(RischArena *a, BigInt n, int k, BigInt *root_out) {
    if (k <= 0) return 0;
    if (k == 1) { if (root_out) *root_out = n; return 1; }
    if (k == 2) return bi_is_perfect_square(a, n, root_out);
    if (n.sign == 0) { if (root_out) *root_out = bi_zero(); return 1; }
    if (n.sign < 0 && (k % 2 == 0)) return 0;
    int neg = n.sign < 0;
    BigInt m = bi_abs(n);
    if (bi_is_one(m)) { if (root_out) *root_out = neg ? bi_neg(bi_one()) : bi_one(); return 1; }
    int bits = bi_bitlen(m);
    BigInt lo = bi_one();
    BigInt hi = bi_shl_bits(a, bi_one(), (bits + k - 1) / k + 1);
    while (bi_cmp(lo, hi) <= 0 && (!a || !a->aborted)) {
        BigInt mid = bi_shr1(a, bi_add(a, lo, hi));
        BigInt p = bi_pow(a, mid, k);
        int c = bi_cmp(p, m);
        if (c == 0) {
            if (root_out) *root_out = neg ? bi_neg(mid) : mid;
            return 1;
        }
        if (c < 0) lo = bi_add(a, mid, bi_one());
        else hi = bi_sub(a, mid, bi_one());
    }
    return 0;
}

BigInt bi_from_str(RischArena *a, const char *s, int *ok) {
    if (ok) *ok = 0;
    if (!s || !*s) return bi_zero();
    int sign = 1;
    if (*s == '-') { sign = -1; s++; }
    else if (*s == '+') s++;
    if (!isdigit((unsigned char)*s)) return bi_zero();
    BigInt r = bi_zero();
    while (*s) {
        if (!isdigit((unsigned char)*s)) return bi_zero();
        uint32_t chunk = 0, mult = 1;
        for (int i = 0; i < 9 && isdigit((unsigned char)*s); i++) {
            chunk = chunk * 10u + (uint32_t)(*s++ - '0');
            mult *= 10u;
        }
        r = bi_mul_u32(a, r, mult);
        if (chunk) r = bi_add(a, r, bi_from_u64(chunk));
        if (a && a->aborted) return bi_zero();
    }
    if (ok) *ok = 1;
    return sign < 0 ? bi_neg(r) : r;
}

int bi_to_str(RischArena *a, BigInt v, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    if (v.sign == 0) { strcpy(buf, "0"); return 1; }
    uint64_t u;
    if (bi_fits_u64(bi_abs(v), &u)) {
        int n = snprintf(buf, cap, "%s%llu", v.sign < 0 ? "-" : "", (unsigned long long)u);
        return n > 0 && (size_t)n < cap;
    }
    /* Repeated division by 10^9 */
    int max_chunks = v.len * 2 + 4;
    uint32_t *chunks = ra_alloc(a, (size_t)max_chunks * sizeof(uint32_t));
    if (!chunks) return 0;
    int nc = 0;
    BigInt cur = bi_abs(v);
    BigInt base9 = bi_from_u64(1000000000u);
    while (!bi_is_zero(cur) && nc < max_chunks && (!a || !a->aborted)) {
        BigInt q, r;
        bi_divmod(a, cur, base9, &q, &r);
        chunks[nc++] = bi_is_zero(r) ? 0u : r.sso[0];
        cur = q;
    }
    if (a && a->aborted) return 0;
    size_t pos = 0;
    if (v.sign < 0) buf[pos++] = '-';
    int n = snprintf(buf + pos, cap - pos, "%u", chunks[nc - 1]);
    if (n < 0 || (size_t)n >= cap - pos) return 0;
    pos += (size_t)n;
    for (int i = nc - 2; i >= 0; i--) {
        n = snprintf(buf + pos, cap - pos, "%09u", chunks[i]);
        if (n < 0 || (size_t)n >= cap - pos) return 0;
        pos += (size_t)n;
    }
    return 1;
}

/* ==================== BigQ ==================== */

BigQ bq_zero(void) {
    BigQ q = {bi_zero(), bi_one()};
    return q;
}

BigQ bq_one(void) {
    BigQ q = {bi_one(), bi_one()};
    return q;
}

BigQ bq_from_i64(int64_t n) {
    BigQ q = {bi_from_i64(n), bi_one()};
    return q;
}

BigQ bq_make(RischArena *a, BigInt num, BigInt den) {
    if (den.sign == 0) {
        if (a) a->aborted = 1;
        return bq_zero();
    }
    if (num.sign == 0) return bq_zero();
    if (den.sign < 0) {
        num = bi_neg(num);
        den = bi_neg(den);
    }
    if (!bi_is_one(den) && !bi_is_one(bi_abs(num))) {
        BigInt g = bi_gcd(a, num, den);
        if (!bi_is_one(g) && !bi_is_zero(g)) {
            num = bi_div(a, num, g);
            den = bi_div(a, den, g);
        }
    }
    BigQ r = {num, den};
    return r;
}

BigQ bq_from_frac(RischArena *a, int64_t n, int64_t d) {
    return bq_make(a, bi_from_i64(n), bi_from_i64(d));
}

BigQ bq_from_literal(RischArena *a, const char *s, int *ok) {
    if (ok) *ok = 0;
    if (!s || !*s) return bq_zero();
    int sign = 1;
    if (*s == '-') { sign = -1; s++; }
    else if (*s == '+') s++;
    BigInt num = bi_zero();
    int frac = 0, point = 0, any = 0;
    while (*s && *s != 'e' && *s != 'E') {
        if (*s == '.' && !point) { point = 1; s++; continue; }
        if (!isdigit((unsigned char)*s)) return bq_zero();
        any = 1;
        num = bi_mul_u32(a, num, 10u);
        uint32_t d = (uint32_t)(*s++ - '0');
        if (d) num = bi_add(a, num, bi_from_u64(d));
        if (point) frac++;
        if (a && a->aborted) return bq_zero();
    }
    if (!any) return bq_zero();
    if (*s == 'e' || *s == 'E') {
        s++;
        int esign = 1;
        if (*s == '-') { esign = -1; s++; }
        else if (*s == '+') s++;
        if (!isdigit((unsigned char)*s)) return bq_zero();
        int expv = 0;
        while (*s) {
            if (!isdigit((unsigned char)*s) || expv > 2000) return bq_zero();
            expv = expv * 10 + (*s++ - '0');
        }
        frac -= esign * expv;
    }
    if (frac > 2000 || frac < -2000) return bq_zero();
    BigInt den = bi_one();
    if (frac > 0) den = bi_pow(a, bi_from_i64(10), frac);
    else if (frac < 0) num = bi_mul(a, num, bi_pow(a, bi_from_i64(10), -frac));
    if (a && a->aborted) return bq_zero();
    if (sign < 0) num = bi_neg(num);
    if (ok) *ok = 1;
    return bq_make(a, num, den);
}

int bq_fmt(RischArena *a, BigQ q, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    if (bi_is_zero(q.num)) { strcpy(buf, "0"); return 1; }
    if (bi_is_one(q.den)) return bi_to_str(a, q.num, buf, cap);
    if (!bi_to_str(a, q.num, buf, cap)) return 0;
    size_t len = strlen(buf);
    if (len + 2 >= cap) return 0;
    buf[len++] = '/';
    return bi_to_str(a, q.den, buf + len, cap - len);
}

int bq_is_zero(BigQ q) { return bi_is_zero(q.num); }
int bq_is_one(BigQ q) { return bi_is_one(q.num) && bi_is_one(q.den); }
int bq_is_neg_one(BigQ q) { return bi_is_neg_one(q.num) && bi_is_one(q.den); }
int bq_is_int(BigQ q) { return bi_is_zero(q.num) || bi_is_one(q.den); }
int bq_to_i64(BigQ q, int64_t *out) {
    if (!bq_is_int(q)) return 0;
    return bi_fits_i64(q.num, out);
}
int bq_eq(BigQ x, BigQ y) {
    return bi_eq(x.num, y.num) && (bi_is_zero(x.num) || bi_eq(x.den, y.den));
}
int bq_cmp(RischArena *a, BigQ x, BigQ y) {
    if (x.num.sign != y.num.sign) return x.num.sign < y.num.sign ? -1 : 1;
    if (x.num.sign == 0) return 0;
    BigInt l = bi_mul(a, x.num, y.den);
    BigInt r = bi_mul(a, y.num, x.den);
    return bi_cmp(l, r);
}

BigQ bq_neg(BigQ x) { x.num = bi_neg(x.num); return x; }
BigQ bq_abs(BigQ x) { x.num = bi_abs(x.num); return x; }

BigQ bq_inv(RischArena *a, BigQ x) {
    if (bi_is_zero(x.num)) { if (a) a->aborted = 1; return bq_zero(); }
    if (x.num.sign < 0) {
        BigQ r = {bi_neg(x.den), bi_neg(x.num)};
        return r;
    }
    BigQ r = {x.den, x.num};
    return r;
}

BigQ bq_add(RischArena *a, BigQ x, BigQ y) {
    if (bi_is_zero(x.num)) return y;
    if (bi_is_zero(y.num)) return x;
    if (bi_eq(x.den, y.den)) return bq_make(a, bi_add(a, x.num, y.num), x.den);
    BigInt g = bi_gcd(a, x.den, y.den);
    BigInt xd = bi_is_one(g) ? x.den : bi_div(a, x.den, g);
    BigInt yd = bi_is_one(g) ? y.den : bi_div(a, y.den, g);
    BigInt num = bi_add(a, bi_mul(a, x.num, yd), bi_mul(a, y.num, xd));
    if (bi_is_zero(num)) return bq_zero();
    BigInt den = bi_mul(a, x.den, yd);
    return bq_make(a, num, den);
}

BigQ bq_sub(RischArena *a, BigQ x, BigQ y) {
    return bq_add(a, x, bq_neg(y));
}

BigQ bq_mul(RischArena *a, BigQ x, BigQ y) {
    if (bi_is_zero(x.num) || bi_is_zero(y.num)) return bq_zero();
    BigInt g1 = bi_gcd(a, x.num, y.den);
    BigInt g2 = bi_gcd(a, y.num, x.den);
    BigInt xn = bi_is_one(g1) ? x.num : bi_div(a, x.num, g1);
    BigInt yd = bi_is_one(g1) ? y.den : bi_div(a, y.den, g1);
    BigInt yn = bi_is_one(g2) ? y.num : bi_div(a, y.num, g2);
    BigInt xd = bi_is_one(g2) ? x.den : bi_div(a, x.den, g2);
    BigQ r = {bi_mul(a, xn, yn), bi_mul(a, xd, yd)};
    return r;
}

BigQ bq_div(RischArena *a, BigQ x, BigQ y) {
    if (bi_is_zero(y.num)) { if (a) a->aborted = 1; return bq_zero(); }
    return bq_mul(a, x, bq_inv(a, y));
}

BigQ bq_pow(RischArena *a, BigQ base, int exp) {
    if (exp == 0) return bq_one();
    if (exp < 0) { base = bq_inv(a, base); exp = -exp; }
    BigQ r = {bi_pow(a, base.num, exp), bi_pow(a, base.den, exp)};
    return r;
}

/* ==================== Exact BigQ Linear Algebra ==================== */

int bq_rref(RischArena *a, BigQ *mat, int rows, int cols, int *piv_col) {
    int rank = 0;
    for (int col = 0; col < cols && rank < rows; col++) {
        if (a && a->aborted) return -1;
        int piv = -1;
        for (int r = rank; r < rows; r++) {
            if (!bq_is_zero(mat[r * cols + col])) { piv = r; break; }
        }
        if (piv < 0) continue;
        if (piv != rank) {
            for (int c = col; c < cols; c++) {
                BigQ tmp = mat[rank * cols + c];
                mat[rank * cols + c] = mat[piv * cols + c];
                mat[piv * cols + c] = tmp;
            }
        }
        BigQ inv = bq_inv(a, mat[rank * cols + col]);
        mat[rank * cols + col] = bq_one();
        for (int c = col + 1; c < cols; c++) {
            if (!bq_is_zero(mat[rank * cols + c]))
                mat[rank * cols + c] = bq_mul(a, mat[rank * cols + c], inv);
        }
        for (int r = 0; r < rows; r++) {
            if (r == rank) continue;
            BigQ f = mat[r * cols + col];
            if (bq_is_zero(f)) continue;
            mat[r * cols + col] = bq_zero();
            for (int c = col + 1; c < cols; c++) {
                BigQ p = mat[rank * cols + c];
                if (!bq_is_zero(p))
                    mat[r * cols + c] = bq_sub(a, mat[r * cols + c], bq_mul(a, f, p));
            }
        }
        if (piv_col) piv_col[rank] = col;
        rank++;
    }
    return (a && a->aborted) ? -1 : rank;
}

int bq_solve_linear(RischArena *a, const BigQ *A, const BigQ *b, int rows, int ncols, BigQ *x) {
    if (ncols == 0) {
        for (int r = 0; r < rows; r++)
            if (!bq_is_zero(b[r])) return 0;
        return 1;
    }
    int cols = ncols + 1;
    BigQ *aug = ra_alloc(a, (size_t)rows * (size_t)cols * sizeof(BigQ));
    int *piv = ra_alloc(a, (size_t)(rows + 1) * sizeof(int));
    if (!aug || !piv) return -1;
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < ncols; c++) aug[r * cols + c] = A[r * ncols + c];
        aug[r * cols + ncols] = b[r];
    }
    int rank = bq_rref(a, aug, rows, cols, piv);
    if (rank < 0) return -1;
    for (int i = 0; i < rank; i++) {
        if (piv[i] == ncols) return 0; /* 0 = 1 contradiction */
    }
    for (int c = 0; c < ncols; c++) x[c] = bq_zero();
    for (int i = 0; i < rank; i++) x[piv[i]] = aug[i * cols + ncols];
    return 1;
}

int bq_nullspace(RischArena *a, const BigQ *A, int rows, int ncols, BigQ *basis) {
    if (ncols == 0) return 0;
    BigQ *mat = ra_alloc(a, (size_t)(rows ? rows : 1) * (size_t)ncols * sizeof(BigQ));
    int *piv = ra_alloc(a, (size_t)(rows + 1) * sizeof(int));
    int *is_piv = ra_calloc(a, (size_t)ncols, sizeof(int));
    if (!mat || !piv || !is_piv) return -1;
    if (rows > 0) memcpy(mat, A, (size_t)rows * (size_t)ncols * sizeof(BigQ));
    int rank = rows > 0 ? bq_rref(a, mat, rows, ncols, piv) : 0;
    if (rank < 0) return -1;
    for (int i = 0; i < rank; i++) is_piv[piv[i]] = 1;
    int k = 0;
    for (int c = 0; c < ncols; c++) {
        if (is_piv[c]) continue;
        BigQ *vec = basis + (size_t)k * (size_t)ncols;
        for (int j = 0; j < ncols; j++) vec[j] = bq_zero();
        vec[c] = bq_one();
        for (int i = 0; i < rank; i++) vec[piv[i]] = bq_neg(mat[i * ncols + c]);
        k++;
    }
    return k;
}
