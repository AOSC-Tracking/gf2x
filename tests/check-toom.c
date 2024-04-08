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
#include <string.h>
#include <inttypes.h>
#include <unistd.h>
#include <limits.h> // for ULONG_MAX

#include "gf2x.h"
#include "gf2x/gf2x-impl.h"
#include "gf2x/gf2x_mul1.h"

/* those values are the minimal thresholds for each routine */
#define MINI_GF2X_MUL_KARAX_THRESHOLD 	2
#define MINI_GF2X_MUL_TOOM_THRESHOLD 	17
#define MINI_GF2X_MUL_TOOMW_THRESHOLD	8
#define MINI_GF2X_MUL_TOOMH_THRESHOLD	8
#define MINI_GF2X_MUL_TOOM4_THRESHOLD	30
#define MINI_GF2X_MUL_TOOMU_THRESHOLD	33
#define MINI_GF2X_MUL_TC3X_THRESHOLD 	15

static unsigned long longrand()
{
  unsigned long a, b, c = (unsigned long) RAND_MAX + 1;
  a = ULONG_MAX / RAND_MAX;
  b = rand ();
  while (a > 1)
  {
    b = b * c + rand ();
    a = a / c;
  }
  return b;
}

static long toom_alloc (long n)
{
  long alloc_tc3 = 3 * (n + 2);
  long alloc_tc3w = 3 * n + 18;
  long alloc_tc3h = (7 * n) / 2 + 5; /* bound is 7*n/2 + 5, but since we
                                        want an integer, we can take
                                        its floor */
  long alloc_tc3x = 4 * n + 30; // FIXME: check
  long alloc_tc4 = 4 * n + 30;
  long alloc = alloc_tc3;
  if (alloc_tc3w > alloc)
    alloc = alloc_tc3w;
  if (alloc_tc3h > alloc)
    alloc = alloc_tc3h;
  if (alloc_tc3x > alloc)
    alloc = alloc_tc3x;
  if (alloc_tc4 > alloc)
    alloc = alloc_tc4;
  return alloc;
}

/* check different gf2x_mul_toom variants */
static void
check_toom (long n)
{
  unsigned long *cp = malloc ((2 * n) * sizeof (unsigned long));
  unsigned long *refcp = malloc ((2 * n) * sizeof (unsigned long));
  unsigned long *ap = malloc (n * sizeof (unsigned long));
  unsigned long *bp = malloc (n * sizeof (unsigned long));
  unsigned long *stk = malloc (toom_alloc (n) * sizeof(unsigned long));
  long i;

  for (i = 0; i < n; i++)
  {
    ap[i] = longrand ();
    bp[i] = longrand ();
  }

  /* put initial noise into cp and refcp */
  for (i = 0; i < 2 * n; i++)
  {
    cp[i] = longrand ();
    refcp[i] = longrand ();
  }
  gf2x_mul (refcp, ap, n, bp, n);

  /* using gf2x_mul_tc3 */
  if (n >= MINI_GF2X_MUL_TOOM_THRESHOLD)
  {
    gf2x_mul_tc3 (cp, ap, bp, n, stk);

    for (i = 0; i < 2 * n; i++)
      if (cp[i] != refcp[i])
      {
        fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc3 differ\n");
        fprintf (stderr, "ap=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ",ap[i]);
        fprintf (stderr, "\nbp=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ", bp[i]);
        fprintf (stderr, "\ngf2x_mul_basecase gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", refcp[i]);
        fprintf (stderr, "\ngf2x_mul_tc3 gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", cp[i]);
        fprintf (stderr, "\n");
        printf(" FAILED\n");
        exit (1);
      }
  }

  /* using gf2x_mul_tc3w */
  if (n >= MINI_GF2X_MUL_TOOMW_THRESHOLD)
  {
    gf2x_mul_tc3w (cp, ap, bp, n, stk);

    for (i = 0; i < 2 * n; i++)
      if (cp[i] != refcp[i])
      {
        fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc3w differ\n");
        fprintf (stderr, "ap=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ",ap[i]);
        fprintf (stderr, "\nbp=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ", bp[i]);
        fprintf (stderr, "\ngf2x_mul_basecase gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", refcp[i]);
        fprintf (stderr, "\ngf2x_mul_tc3w gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", cp[i]);
        fprintf (stderr, "\n");
        printf(" FAILED\n");
        exit (1);
      }
  }

  /* using gf2x_mul_tc3h */
  if (n >= MINI_GF2X_MUL_TOOMH_THRESHOLD)
  {
    gf2x_mul_tc3h (cp, ap, bp, n, stk);

    for (i = 0; i < 2 * n; i++)
      if (cp[i] != refcp[i])
      {
        fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc3h differ\n");
        fprintf (stderr, "ap=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ",ap[i]);
        fprintf (stderr, "\nbp=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ", bp[i]);
        fprintf (stderr, "\ngf2x_mul_basecase gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", refcp[i]);
        fprintf (stderr, "\ngf2x_mul_tc3h gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", cp[i]);
        fprintf (stderr, "\n");
        printf(" FAILED\n");
        exit (1);
      }
  }

  /* using gf2x_mul_tc3hx */
  gf2x_mul_tc3hx (cp, ap, bp, n, stk);

  for (i = 0; i < 2 * n; i++)
    if (cp[i] != refcp[i])
      {
        fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc3hx differ\n");
        fprintf (stderr, "ap=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ",ap[i]);
        fprintf (stderr, "\nbp=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ", bp[i]);
        fprintf (stderr, "\ngf2x_mul_basecase gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", refcp[i]);
        fprintf (stderr, "\ngf2x_mul_tc3hx gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", cp[i]);
        fprintf (stderr, "\n");
        printf(" FAILED\n");
        exit (1);
      }

  /* using gf2x_mul_tc3x */
  if (n >= MINI_GF2X_MUL_TC3X_THRESHOLD)
  {
    gf2x_mul_tc3x (cp, ap, bp, n, stk);

    for (i = 0; i < 2 * n; i++)
      if (cp[i] != refcp[i])
      {
        fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc3x differ\n");
        fprintf (stderr, "ap=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ",ap[i]);
        fprintf (stderr, "\nbp=");
        for (i = 0; i < n; i++)
          fprintf (stderr, "%lx ", bp[i]);
        fprintf (stderr, "\ngf2x_mul_basecase gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", refcp[i]);
        fprintf (stderr, "\ngf2x_mul_tc3x gives");
        for (i = 0; i < 2 * n; i++)
          fprintf (stderr, " %lx", cp[i]);
        fprintf (stderr, "\n");
        printf(" FAILED\n");
        exit (1);
      }
  }

  if (n >= MINI_GF2X_MUL_TOOM4_THRESHOLD)
    {
      /* using gf2x_mul_tc4 */
      gf2x_mul_tc4 (cp, ap, bp, n, stk);

      for (i = 0; i < 2 * n; i++)
	if (cp[i] != refcp[i])
	  {
	    fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc4 differ\n");
	    fprintf (stderr, "ap=");
	    for (i = 0; i < n; i++)
	      fprintf (stderr, "%lx ",ap[i]);
	    fprintf (stderr, "\nbp=");
	    for (i = 0; i < n; i++)
	      fprintf (stderr, "%lx ", bp[i]);
	    fprintf (stderr, "\ngf2x_mul_basecase gives");
	    for (i = 0; i < 2 * n; i++)
	      fprintf (stderr, " %lx", refcp[i]);
	    fprintf (stderr, "\ngf2x_mul_tc4 gives");
	    for (i = 0; i < 2 * n; i++)
	      fprintf (stderr, " %lx", cp[i]);
	    fprintf (stderr, "\n");
	    printf(" FAILED\n");
	    exit (1);
	  }
    }

  if (29 < n)
    {
      /* using gf2x_mul_tc4 */
      gf2x_mul_tc4 (cp, ap, bp, n, stk);

      for (i = 0; i < 2 * n; i++)
	if (cp[i] != refcp[i])
	  {
	    fprintf (stderr, "Error, gf2x_mul_basecase and gf2x_mul_tc4 differ\n");
	    fprintf (stderr, "ap=");
	    for (i = 0; i < n; i++)
	      fprintf (stderr, "%lx ",ap[i]);
	    fprintf (stderr, "\nbp=");
	    for (i = 0; i < n; i++)
	      fprintf (stderr, "%lx ", bp[i]);
	    fprintf (stderr, "\ngf2x_mul_basecase gives");
	    for (i = 0; i < 2 * n; i++)
	      fprintf (stderr, " %lx", refcp[i]);
	    fprintf (stderr, "\ngf2x_mul_tc4 gives");
	    for (i = 0; i < 2 * n; i++)
	      fprintf (stderr, " %lx", cp[i]);
	    fprintf (stderr, "\n");
	    printf(" FAILED\n");
	    exit (1);
	  }
    }

  free (ap);
  free (bp);
  free (cp);
  free (refcp);
  free (stk);
}


int main(int argc, char * argv[])
{
  int seed = 0;
  if (argc > 2 && strcmp (argv[1], "-seed") == 0)
  {
    seed = atoi (argv[2]);
    argc -= 2;
    argv += 2;
  }

    if (argc != 1) {
        fprintf(stderr, "Usage: %s [-seed xxx]\n", argv[0]);
        exit(1);
    }

    if (seed == 0)
      seed = getpid ();
    printf ("Using random seed=%d\n", seed);
    srand (seed);

    int n;
    printf ("Checking different gf2x_mul_toom variants...");
    fflush(stdout);
    for (n = 2; n <= 2048; n++)
      check_toom (n);
    printf ("ok\n");

    return 0;
}

