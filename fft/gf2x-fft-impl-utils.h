/* This file is part of the gf2x library.

   Copyright 2019, 2023
   Richard Brent, Pierrick Gaudry, Emmanuel Thome', Paul Zimmermann

   This program is free software; you can redistribute it and/or modify it
   under the terms of either:
    - If the archive contains a file named toom-gpl.c (not a trivial
    placeholder), the GNU General Public License as published by the Free
    Software Foundation; either version 3 of the License, or (at your
    option) any later version.
    - If the archive contains a file named toom-gpl.c which is a trivial
    placeholder, the GNU Lesser General Public License as published by
    the Free Software Foundation; either version 2.1 of the License, or
    (at your option) any later version.
   
   This program is distributed in the hope that it will be useful, but WITHOUT
   ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
   FITNESS FOR A PARTICULAR PURPOSE.  See the license text for more details.
   
   You should have received a copy of the GNU General Public License as
   well as the GNU Lesser General Public License along with this program;
   see the files COPYING and COPYING.LIB.  If not, write to the Free
   Software Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA
   02110-1301, USA.
*/
#ifndef GF2X_FFT_IMPL_UTILS_H_
#define GF2X_FFT_IMPL_UTILS_H_

#include "gf2x/gf2x-impl.h"

/* Don't define MIN, MAX, ABS as inlines, as they're already quite
 *
 * customarily defined as macros */
#ifndef MAX
#define MAX(h,i) ((h) > (i) ? (h) : (i))
#endif
#ifndef MIN
#define MIN(h,i) ((h) < (i) ? (h) : (i))
#endif
#ifndef ABS
#define ABS(h) ((h) < 0 ? -(h) : (h))
#endif


/** Some support functions. **/

/* CEIL(a,b) = ceiling(a/b) */
static inline mp_bitcnt_t CEIL(mp_bitcnt_t a, mp_bitcnt_t b)
{
    return ((a)+(b)-1)/(b);
}

/* W(b) is the number of words needed to store b bits */
static inline mp_size_t W(mp_bitcnt_t b)
{
    return CEIL(b, GMP_LIMB_BITS);
}

/* I(b) is the index word of bit b, assuming bits 0..GMP_LIMB_BITS-1
   have index 0 */
static inline mp_size_t I(mp_bitcnt_t b)
{
    return b / GMP_LIMB_BITS;
}

static inline int R(mp_bitcnt_t b)
{
    return b % GMP_LIMB_BITS;
}

static inline int R2(mp_bitcnt_t b)       /* remaining bits */
{
    return (-b) % GMP_LIMB_BITS;
}

static inline mp_limb_t MASK(int x)
{
    ASSERT(x < GMP_LIMB_BITS);
    return ((1UL << (x)) - 1UL);
}

/* GETBIT(a,i)   gets the i-th bit of the bit-array starting at a[0],
   XORBIT(a,i,x) xors this bit with the bit x, where x = 0 or 1.   */
static inline mp_limb_t GETBIT(const mp_limb_t *a, mp_bitcnt_t i)
{
    return (a[I(i)] >> R(i)) & (mp_limb_t) 1;
}

static inline void XORBIT(mp_limb_t *a, mp_bitcnt_t i, mp_limb_t x)
{
    ASSERT((x & ~(mp_limb_t) 1) == 0);
    a[I(i)] ^= x << R(i);
}

static inline void Copy(mp_limb_t *a, const mp_limb_t *b, mp_size_t n)
{
    if (n) mpn_copyi(a, b, n);
}

static inline void Zero(mp_limb_t *a, mp_size_t n)
{
    if (n) mpn_zero(a, n);
}

static inline void Clear(mp_limb_t *a, mp_size_t low, mp_size_t high)
{
    if (high > low)
        mpn_zero(a + low, high - low);
}

/** Now the specific things */

/* a <- b + c */

static inline void AddMod(mp_limb_t *a, const mp_limb_t *b, const mp_limb_t *c,
		   mp_size_t n)
{
    if (n) mpn_xor_n(a, b, c, n);
}

/* a <- b + c + d */
static inline void
AddMod3 (mp_limb_t *a, const mp_limb_t *b, const mp_limb_t *c,
         const mp_limb_t *d, mp_size_t n)
{
  for (mp_size_t i = 0; i < n; i++)
    a[i] = b[i] ^ c[i] ^ d[i];
}

/* c <- a * x^k, return carry out, 0 <= k < GMP_LIMB_BITS */
static inline mp_limb_t
Lsh (mp_limb_t *c, const mp_limb_t *a, mp_size_t n, int k)
{
    if (k == 0) {
	if (c != a)
	    Copy(c, a, n);
	return 0;
    }

    /* {c, n} and {a, n} should not overlap */
    ASSERT(c <= a || a + n <= c);
    ASSERT(k > 0);

    mp_limb_t t, cy = 0;
    for (mp_size_t i = 0; i < n; i++) {
	t = (a[i] << k) | cy;
	cy = a[i] >> (GMP_LIMB_BITS - k);
	c[i] = t;
    }
    return cy;
}

/* c <- c + a * x^k, return carry out, 0 <= k < GMP_LIMB_BITS */

static inline mp_limb_t AddLsh(mp_limb_t *c, const mp_limb_t *a, mp_size_t n,
			    int k)
{
    if (k == 0) {
	AddMod(c, c, a, n);
	return 0;
    }

    /* {c, n} and {a, n} should not overlap */
    ASSERT(c <= a || a + n <= c);

    ASSERT(k > 0);

    mp_limb_t t, cy = 0;
    for (mp_size_t i = 0; i < n; i++) {
	t = (a[i] << k) | cy;
	cy = a[i] >> (GMP_LIMB_BITS - k);
	c[i] ^= t;
    }
    return cy;
}

/* c <- a / x^k, return carry out, 0 <= k < GMP_LIMB_BITS */
static inline mp_limb_t Rsh (mp_limb_t *c, const mp_limb_t *a, mp_size_t n, int k)
{
    if (k == 0) {
	if (c != a)
	    Copy(c, a, n);
	return 0;
    }

    ASSERT(k > 0);

    mp_limb_t t, cy = 0;
    for (mp_size_t i = n; i-- ; ) {
	t = (a[i] >> k) | cy;
	cy = a[i] << (GMP_LIMB_BITS - k);
	c[i] = t;
    }
    return cy;
}

/* c <- c + a / x^k, return carry out, 0 <= k < GMP_LIMB_BITS */
static inline mp_limb_t AddRsh(mp_limb_t *c, const mp_limb_t *a, mp_size_t n, int k)
{
    if (k == 0) {
	AddMod(c, c, a, n);
	return 0;
    }

    ASSERT(k > 0);

    mp_limb_t t, cy = 0;
    for (mp_size_t i = n ; i-- ; ) {
	t = (a[i] >> k) | cy;
	cy = a[i] << (GMP_LIMB_BITS - k);
	c[i] ^= t;
    }
    return cy;
}

/* Copy bits_c bit from c1, starting from position shift. High bits of
 * the last word of c are cleared.
 */
static inline void CopyBitsRsh(mp_limb_t * c, const mp_limb_t * c1, mp_bitcnt_t bits_c, mp_bitcnt_t shift)
{
    if (shift == 0) {
        Copy(c, c1, W(bits_c));
    } else {
        mp_size_t t = W(bits_c);
        mp_size_t words_full = W(bits_c + shift);
        mp_size_t pick = I(shift);
        int cnt = R(shift);
        int tnc = GMP_LIMB_BITS - cnt;
        Rsh(c, c1 + pick, t, cnt);
        /* words_full - pick - t is either 0 or 1 */
        if (words_full - pick == t + 1)
            c[t - 1] |= c1[pick + t] << tnc;
    }
    if (R(bits_c))
        c[I(bits_c)] &= MASK(R(bits_c));
}

#endif	/* GF2X_FFT_IMPL_UTILS_H_ */
