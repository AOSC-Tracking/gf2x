/* This file is part of the gf2x library.

   Copyright 2007, 2008, 2009, 2010, 2013, 2014, 2015, 2017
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

#include <gmp.h>
#include "gf2x/gf2x-config.h"
#include "gf2x/gf2x-thresholds.h"

#include "test-tools.h"

/* Fill the mp_limb_t * array a by n1 32-bit values in geometric progression.
 * Returns a value which is appropriate for chaining.
 */
uint32_t fill(mp_limb_t * a, mp_size_t n1, uint32_t startvalue, uint32_t ratio)
{
    int i;
    uint32_t v = startvalue;
#if GMP_LIMB_BITS == 32
    for(i = 0 ; i < n1 ; i++) { a[i] = v; v *= ratio; }
#elif GMP_LIMB_BITS == 64
    int N1 = n1 / 2 + (n1 & 1);
    mp_limb_t w = 1;
    for(i = 0 ; i < N1 ; i++) {
        w = (mp_limb_t) v * (mp_limb_t) ratio;
        a[i] = w << 32 | (mp_limb_t) v;
        v = w * ratio;
    }
    if (n1 & 1) { v = w; a[N1-1] &= (1UL << 32) - 1; }
#else
#error "Config problem"
#endif
    return v;
}

#define RED(l,h) do {							\
        /* Compute crc mod x^32 + x^7 + x^6 + x^2 + 1 */		\
        l ^= h ^ h << 2 ^ h << 6 ^ h << 7;				\
        h  = h >> 30 ^ h >> 26 ^ h >> 25;				\
        /* h is at most 7 bits now. */					\
        l ^= h ^ h << 2 ^ h << 6 ^ h << 7;				\
        h = 0;								\
} while (0)

uint32_t crc32(mp_limb_t * c, mp_size_t n3, uint32_t v)
{
    int i;
#if GMP_LIMB_BITS == 32
    for(i = 0 ; i < n3 ; i++) {
        uint32_t l,h;
        l = c[n3-1-i];
        h = v;
        RED(l,h);
        v = l;
    }
#elif GMP_LIMB_BITS == 64
    int N3 = n3 / 2 + (n3 & 1);
    i = 0;
    for(int j = 0 ; j < N3 ; j++) {
        uint32_t l, h;
        mp_limb_t cj = c[N3-1-j];

        if (2*(N3-1-j) + 1 < n3) {
            h = v;
            l = cj >> 32;
            RED(l,h);
            i++;
            v = l;
        }
        if (i == n3) break;

        if (2*(N3-1-j) < n3) {
            h = v;
            l = cj;
            RED(l,h);
            i++;
            v = l;
        }
        if (i == n3) break;
    }
#endif
    return v;
}

