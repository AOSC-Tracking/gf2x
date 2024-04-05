/* This file is part of the gf2x library.

   Copyright 2010-2024 Paul Zimmermann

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
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <unistd.h>

#include "gf2x.h"
#include "gf2x/gf2x-impl.h"
#include "gf2x/gf2x_mul1.h"

unsigned long longrand()
{
#if RAND_MAX < LONG_MAX
    return rand() * ((long)RAND_MAX+1) + rand();
#else
    return rand();
#endif
}

/* check different gf2x_mul_toom variants */
static void
check_toom (long n)
{
  unsigned long *cp = malloc ((2 * n) * sizeof (unsigned long));
  unsigned long *refcp = malloc ((2 * n) * sizeof (unsigned long));
  unsigned long *ap = malloc (n * sizeof (unsigned long));
  unsigned long *bp = malloc (n * sizeof (unsigned long));
  unsigned long *stk = malloc (3 * (n + 2) * sizeof (unsigned long));
  long i;

  for (i = 0; i < n; i++)
  {
    ap[i] = longrand ();
    bp[i] = longrand ();
  }

  /* put initial noise into cp */
  for (i = 0; i < 2 * n; i++)
    cp[i] = longrand ();
  gf2x_mul (refcp, ap, n, bp, n);

  /* using gf2x_mul_tc3 */
  gf2x_mul_tc3 (refcp, ap, bp, n, stk);

  for (i = 0; i < 2 * n; i++)
    if (cp[i] != refcp[i])
      {
        fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc3 differ\n");
        fprintf (stderr, "ap=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lu ",ap[i]);
        fprintf (stderr, "bp=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lu ", bp[i]);
        fprintf (stderr, "gf2x_mul_basecase gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lu", refcp[i]);
        fprintf (stderr, "\ngf2x_mul_tc3 gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lu", cp[i]);
        fprintf (stderr, "\n");
        printf(" FAILED\n");
        exit (1);
      }

  free (ap);
  free (bp);
  free (cp);
  free (refcp);
  free (stk);
}


int main(int argc, char * argv[])
{
    if (argc != 1) {
        fprintf(stderr, "Usage: %s\n", argv[0]);
        exit(1);
    }

    int seed = getpid ();
    printf ("Using random seed=%d\n", seed);
    srand (seed);

    int n;
    printf ("Checking different gf2x_mul_toom variants...");
    fflush(stdout);
    for (n = 8; n <= 2048; n++)
      check_toom (n);
    printf ("ok\n");

    return 0;
}

