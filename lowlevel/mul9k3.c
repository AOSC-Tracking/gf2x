/* This file is part of the gf2x library.

   Copyright 2010, 2012, 2013, 2015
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

#ifndef GF2X_MUL9_H_
#define GF2X_MUL9_H_

#include "gf2x.h"
/* All gf2x source files for lowlevel functions must include gf2x-small.h
 * This is mandatory for the tuning mechanism. */
#include "gf2x/gf2x-small.h"
#ifdef USE_SSSE3
#include <tmmintrin.h>
#endif

#if GF2X_WORDSIZE != 64
#error "This code is for 64-bit only"
#endif

#ifndef GF2X_HAVE_PCLMUL_SUPPORT
#error "This code needs pclmul support"
#endif

/* TODO: if somebody comes up with a neat way to improve the interface so
 * as to remove the false dependency on pclmul, that would be nice.
 */
static inline __m128i
GF2X_FUNC(mul9k3_mul1) (unsigned long a, unsigned long b)
{
    __m128i aa = _gf2x_mm_setr_epi64(a, 0);
    __m128i bb = _gf2x_mm_setr_epi64(b, 0);
    return _mm_clmulepi64_si128(aa, bb, 0);
}

#define PXOR(lop, rop) _mm_xor_si128((lop), (rop))
#define PXOR3(op1, op2, op3) PXOR(op1, PXOR(op2, op3))
#define PXOR4(op1, op2, op3, op4) PXOR(op1, PXOR3(op2, op3, op4))
#define PXOR5(op1, op2, op3, op4, op5) PXOR(op1, PXOR4(op2, op3, op4, op5))
#define PZERO    _mm_setzero_si128()

#if 1
#define PSHR(op) _mm_srli_si128((op), 8)
#define PSHL(op) _mm_slli_si128((op), 8)
#else
#define PSHL(op) _mm_unpacklo_epi64(PZERO, (op))
#define PSHR(op) _mm_unpackhi_epi64((op), PZERO)
#endif

#ifdef USE_SSSE3
#define PSH2(lop, rop) _mm_alignr_epi8((lop), (rop), 8)
#else
#define PSH2(lop, rop) (PSHL(lop) ^ PSHR(rop))
#endif

/* same as mul5, but stores a[4]*b[4] into {d,2} */
GF2X_STORAGE_CLASS_mul5
void GF2X_FUNC(mul9k3_mul5c) (unsigned long *c, const unsigned long *a,
                        const unsigned long *b, unsigned long *d)
{
  /* Montgomery formulae with 13 multiplications */
  unsigned long ta[3], tb[3], pa[8], pb[8];
  __m128i p0, p2, p4, p6, p8, p10, p12, p14, p16, p18, p20, p22, p24;
  __m128i t0, t2, t4, t6, t8, t10, t12;
  ta[0] = a[0]  ^ a[4]         ; tb[0] = b[0]  ^ b[4];
  ta[1] = a[1]  ^ a[2]         ; tb[1] = b[1]  ^ b[2];
  ta[2] = a[3]  ^ ta[0]        ; tb[2] = b[3]  ^ tb[0];
  pa[0] = ta[1] ^ ta[2]        ; pb[0] = tb[1] ^ tb[2];
  pa[1] = a[2]  ^ ta[2]        ; pb[1] = b[2]  ^ tb[2];
  pa[2] = ta[0] ^ ta[1]        ; pb[2] = tb[0] ^ tb[1];
  pa[3] = a[1]  ^ ta[2]        ; pb[3] = b[1]  ^ tb[2];
  pa[4] = a[0]  ^ a[2]  ^ a[3] ; pb[4] = b[0]  ^ b[2]  ^ b[3];
  pa[5] = a[4]  ^ ta[1]        ; pb[5] = b[4]  ^ tb[1];
  pa[6] = a[3]  ^ a[4]         ; pb[6] = b[3]  ^ b[4];
  pa[7] = a[0]  ^ a[1]         ; pb[7] = b[0]  ^ b[1];
  p0  = GF2X_FUNC(mul9k3_mul1)(pa[0], pb[0]);
  p2  = GF2X_FUNC(mul9k3_mul1)(pa[1], pb[1]);
  p4  = GF2X_FUNC(mul9k3_mul1)(pa[2], pb[2]);
  p6  = GF2X_FUNC(mul9k3_mul1)(pa[3], pb[3]);
  p8  = GF2X_FUNC(mul9k3_mul1)(pa[4], pb[4]);
  p10 = GF2X_FUNC(mul9k3_mul1)(pa[5], pb[5]);
  p12 = GF2X_FUNC(mul9k3_mul1)(pa[6], pb[6]);
  p14 = GF2X_FUNC(mul9k3_mul1)(pa[7], pb[7]);
  p16 = GF2X_FUNC(mul9k3_mul1)(ta[0], tb[0]);
  p18 = GF2X_FUNC(mul9k3_mul1)(a[4],  b[4]);
  p20 = GF2X_FUNC(mul9k3_mul1)(a[3],  b[3]);
  p22 = GF2X_FUNC(mul9k3_mul1)(a[1],  b[1]);
  p24 = GF2X_FUNC(mul9k3_mul1)(a[0],  b[0]);
  t0  = PXOR(p14, p24);
  t2  = PXOR(p12, p18);
  t4  = PXOR(p2, p16);
  t6  = PXOR(p0, p6);
  t8  = PXOR(p4, p16);
  t10 = PXOR(p10, t0);
  t12 = PXOR(p8, t2);

  __m128i ce0 = p24;
  __m128i ce2 = PXOR3(p18, t8, t10);
  __m128i ce4 = PXOR5(p0, p20, p22, t10, t12);
  __m128i ce6 = PXOR3(p24, t4, t12);
  __m128i ce8 = p18;

  __m128i co1 = PXOR(p22, t0);
  __m128i co3 = PXOR3(t2, t4, t6);
  __m128i co5 = PXOR3(t0, t6, t8);
  __m128i co7 = PXOR(p20, t2);

  _mm_storeu_si128((__m128i*)(d),   p18); /* a[4] * b[4] */
  _mm_storeu_si128((__m128i*)(c),   PXOR(ce0 , PSHL(co1)));
  _mm_storeu_si128((__m128i*)(c+2), PXOR(ce2 , PSH2(co3, co1)));
  _mm_storeu_si128((__m128i*)(c+4), PXOR(ce4 , PSH2(co5, co3)));
  _mm_storeu_si128((__m128i*)(c+6), PXOR(ce6 , PSH2(co7, co5)));
  _mm_storeu_si128((__m128i*)(c+8), PXOR(ce8 , PSHR(co7)));
}

/* same as mul5, but assumes {d,2} contains a[4]*b[4] */
GF2X_STORAGE_CLASS_mul5
void GF2X_FUNC(mul9k3_mul5b) (unsigned long *c, const unsigned long *a,
                        const unsigned long *b, const unsigned long *d)
{
  /* Montgomery formulae with 13 multiplications */
  unsigned long ta[3], tb[3], pa[8], pb[8];
  __m128i p0, p2, p4, p6, p8, p10, p12, p14, p16, p18, p20, p22, p24;
  __m128i t0, t2, t4, t6, t8, t10, t12;

  ta[0] = a[0]  ^ a[4]         ; tb[0] = b[0]  ^ b[4];
  ta[1] = a[1]  ^ a[2]         ; tb[1] = b[1]  ^ b[2];
  ta[2] = a[3]  ^ ta[0]        ; tb[2] = b[3]  ^ tb[0];
  pa[0] = ta[1] ^ ta[2]        ; pb[0] = tb[1] ^ tb[2];
  pa[1] = a[2]  ^ ta[2]        ; pb[1] = b[2]  ^ tb[2];
  pa[2] = ta[0] ^ ta[1]        ; pb[2] = tb[0] ^ tb[1];
  pa[3] = a[1]  ^ ta[2]        ; pb[3] = b[1]  ^ tb[2];
  pa[4] = a[0]  ^ a[2]  ^ a[3] ; pb[4] = b[0]  ^ b[2]  ^ b[3];
  pa[5] = a[4]  ^ ta[1]        ; pb[5] = b[4]  ^ tb[1];
  pa[6] = a[3]  ^ a[4]         ; pb[6] = b[3]  ^ b[4];
  pa[7] = a[0]  ^ a[1]         ; pb[7] = b[0]  ^ b[1];
  p0  = GF2X_FUNC(mul9k3_mul1)(pa[0], pb[0]);
  p2  = GF2X_FUNC(mul9k3_mul1)(pa[1], pb[1]);
  p4  = GF2X_FUNC(mul9k3_mul1)(pa[2], pb[2]);
  p6  = GF2X_FUNC(mul9k3_mul1)(pa[3], pb[3]);
  p8  = GF2X_FUNC(mul9k3_mul1)(pa[4], pb[4]);
  p10 = GF2X_FUNC(mul9k3_mul1)(pa[5], pb[5]);
  p12 = GF2X_FUNC(mul9k3_mul1)(pa[6], pb[6]);
  p14 = GF2X_FUNC(mul9k3_mul1)(pa[7], pb[7]);
  p16 = GF2X_FUNC(mul9k3_mul1)(ta[0], tb[0]);
  /* p18 = GF2X_FUNC(mul9k3_mul1)(a[4],  b[4]); */
  p18 = _mm_loadu_si128((__m128i *) d);
  p20 = GF2X_FUNC(mul9k3_mul1)(a[3],  b[3]);
  p22 = GF2X_FUNC(mul9k3_mul1)(a[1],  b[1]);
  p24 = GF2X_FUNC(mul9k3_mul1)(a[0],  b[0]);
  t0  = PXOR(p14, p24);
  t2  = PXOR(p12, p18);
  t4  = PXOR(p2, p16);
  t6  = PXOR(p0, p6);
  t8  = PXOR(p4, p16);
  t10 = PXOR(p10, t0);
  t12 = PXOR(p8, t2);

  __m128i ce0 = p24;
  __m128i ce2 = PXOR3(p18, t8, t10);
  __m128i ce4 = PXOR5(p0, p20, p22, t10, t12);
  __m128i ce6 = PXOR3(p24, t4, t12);
  __m128i ce8 = p18;

  __m128i co1 = PXOR(p22, t0);
  __m128i co3 = PXOR3(t2, t4, t6);
  __m128i co5 = PXOR3(t0, t6, t8);
  __m128i co7 = PXOR(p20, t2);

  _mm_storeu_si128((__m128i*)(c),   PXOR(ce0, PSHL(co1)));
  _mm_storeu_si128((__m128i*)(c+2), PXOR(ce2, PSH2(co3, co1)));
  _mm_storeu_si128((__m128i*)(c+4), PXOR(ce4, PSH2(co5, co3)));
  _mm_storeu_si128((__m128i*)(c+6), PXOR(ce6, PSH2(co7, co5)));
  _mm_storeu_si128((__m128i*)(c+8), PXOR(ce8, PSHR(co7)));
}

/* (based on mul9k.c)
   1 call to mul4 and 2 calls to mul5 minus one multiplication, i.e.,
   34 multiplications with mul5clk_c */
GF2X_STORAGE_CLASS_mul9
void gf2x_mul9 (unsigned long *c, const unsigned long *a, const unsigned long *b)
{
  unsigned long aa[5], bb[5], middle[5], d[2];

    gf2x_mul4 (c+10, a+5, b+5);
    GF2X_FUNC(mul9k3_mul5c) (c, a, b, d); /* a[4]*b[4] is cached in d */
    aa[0] = a[0] ^ a[5];
    aa[1] = a[1] ^ a[6];
    aa[2] = a[2] ^ a[7];
    aa[3] = a[3] ^ a[8];
    aa[4] = a[4];
    bb[0] = b[0] ^ b[5];
    bb[1] = b[1] ^ b[6];
    bb[2] = b[2] ^ b[7];
    bb[3] = b[3] ^ b[8];
    bb[4] = b[4];
    middle[0] = c[10] ^ c[5];
    middle[1] = c[11] ^ c[6];
    middle[2] = c[12] ^ c[7];
    middle[3] = c[13] ^ c[8];
    middle[4] = c[14] ^ c[9];
    GF2X_FUNC(mul9k3_mul5b) (c+5, aa, bb, d);
    c[5] ^= c[0] ^ middle[0];
    c[6] ^= c[1] ^ middle[1];
    c[7] ^= c[2] ^ middle[2];
    c[8] ^= c[3] ^ middle[3];
    c[9] ^= c[4] ^ middle[4];
    c[10] ^= middle[0] ^ c[15];
    c[11] ^= middle[1] ^ c[16];
    c[12] ^= middle[2] ^ c[17];
    c[13] ^= middle[3];
    c[14] ^= middle[4];
}


#undef PXOR
#undef PXOR3
#undef PXOR4
#undef PXOR5
#undef PZERO
#endif  /* GF2X_MUL9_H_ */
