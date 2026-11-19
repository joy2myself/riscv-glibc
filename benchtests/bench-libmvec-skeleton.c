/* Skeleton for libmvec benchmark programs.
   Copyright (C) 2021-2026 Free Software Foundation, Inc.
   This file is part of the GNU C Library.

   The GNU C Library is free software; you can redistribute it and/or
   modify it under the terms of the GNU Lesser General Public
   License as published by the Free Software Foundation; either
   version 2.1 of the License, or (at your option) any later version.

   The GNU C Library is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public
   License along with the GNU C Library; if not, see
   <https://www.gnu.org/licenses/>.  */

#include <string.h>
#include <stdint.h>
#include <stdbool.h>
#include <stdio.h>
#include <time.h>
#include <inttypes.h>
#include <bench-timing.h>
#include <json-lib.h>
#include <bench-util.h>
#include <math-tests-arch.h>
#include <bench-libmvec-arch.h>

#include <bench-util.c>
#define D_ITERS 200000

int
main (int argc, char **argv)
{
  unsigned long i, k;
  timing_t start, end;
  json_ctx_t json_ctx;

#ifdef INIT_ARCH
  INIT_ARCH ();
#endif

  bench_start ();

#ifdef BENCH_INIT
  BENCH_INIT ();
#endif

  json_init (&json_ctx, 2, stdout);

  /* Begin function.  */
  json_attr_object_begin (&json_ctx, FUNCNAME);


#ifdef RVV_BENCH_PAIRED
  /* RVV variants share one input array.  Warm them before timing, then
     rotate and reverse their order in paired rounds.  Each round processes
     the same number of input elements for every supported implementation.
     Other architectures retain the original benchmark protocol below.  */
  _Static_assert (D_ITERS % RVV_BENCH_ROUNDS == 0,
                  "paired rounds must divide the iteration budget");
  const unsigned long block_iters = D_ITERS / RVV_BENCH_ROUNDS;
  double durations[NUM_VARIANTS][RVV_BENCH_ROUNDS] = {0};
  bool supported[NUM_VARIANTS];
  unsigned int active = 0;
  for (size_t v = 0; v < NUM_VARIANTS; v++)
    {
      supported[v] = VARIANT_SUPPORTED (v);
      if (!supported[v])
        {
          fprintf (stderr, "SKIP %s: requested SIMD length is not supported\n",
                   VARIANT (v));
          continue;
        }
      if (NUM_SAMPLES (v) == 0)
        {
          fprintf (stderr, "FAIL %s: empty sample set\n", VARIANT (v));
          return 1;
        }
      ++active;
      for (k = 0; k < 100; k++)
        for (i = 0; i < NUM_SAMPLES (v); i++)
          BENCH_FUNC (v, i);
    }
  if (active == 0)
    return 77;

  for (size_t round = 0; round < RVV_BENCH_ROUNDS; round++)
    for (size_t position = 0; position < NUM_VARIANTS; position++)
      {
        size_t v = (round + (round % 2 ? NUM_VARIANTS - position
                                       : position)) % NUM_VARIANTS;
        if (!supported[v])
          continue;
        timing_t cur;
        TIMING_NOW (start);
        for (k = 0; k < block_iters; k++)
          for (i = 0; i < NUM_SAMPLES (v); i++)
            BENCH_FUNC (v, i);
        TIMING_NOW (end);
        TIMING_DIFF (cur, start, end);
        durations[v][round] = cur;
      }

  for (size_t v = 0; v < NUM_VARIANTS; v++)
    {
      if (!supported[v])
        continue;
      double total = 0;
      double round_elements = (double) block_iters * NUM_SAMPLES (v) * STRIDE;
      for (size_t round = 0; round < RVV_BENCH_ROUNDS; round++)
        total += durations[v][round];
      json_attr_object_begin (&json_ctx, VARIANT (v));
      json_attr_double (&json_ctx, "duration", total);
      json_attr_double (&json_ctx, "iterations",
                        round_elements * RVV_BENCH_ROUNDS);
      json_attr_double (&json_ctx, "mean",
                        total / (round_elements * RVV_BENCH_ROUNDS));
      json_attr_string (&json_ctx, "protocol", "paired-rotating-v1");
      json_attr_uint (&json_ctx, "warmup_iterations", 100);
      json_attr_uint (&json_ctx, "round_iterations", block_iters);
      json_attr_double (&json_ctx, "round_elements", round_elements);
      json_array_begin (&json_ctx, "round_durations");
      for (size_t round = 0; round < RVV_BENCH_ROUNDS; round++)
        json_element_double (&json_ctx, durations[v][round]);
      json_array_end (&json_ctx);
      json_attr_object_end (&json_ctx);
    }
#else
  for (int v = 0; v < NUM_VARIANTS; v++)
    {
#ifdef VARIANT_SUPPORTED
      if (!VARIANT_SUPPORTED (v))
	{
	  fprintf (stderr, "SKIP %s: requested SIMD length is not supported\n",
		   VARIANT (v));
	  continue;
	}
#endif
      double d_total_time = 0;
      timing_t cur;
      for (k = 0; k < D_ITERS; k++)
	{
	  TIMING_NOW (start);
	  for (i = 0; i < NUM_SAMPLES (v); i++)
	    BENCH_FUNC (v, i);
	  TIMING_NOW (end);

	  TIMING_DIFF (cur, start, end);

	  TIMING_ACCUM (d_total_time, cur);
	}
      double d_total_data_set = D_ITERS * NUM_SAMPLES (v) * STRIDE;

      /* Begin variant.  */
      json_attr_object_begin (&json_ctx, VARIANT (v));

      json_attr_double (&json_ctx, "duration", d_total_time);
      json_attr_double (&json_ctx, "iterations", d_total_data_set);
      json_attr_double (&json_ctx, "mean", d_total_time / d_total_data_set);

      /* End variant.  */
      json_attr_object_end (&json_ctx);
    }

#endif

  /* End function.  */
  json_attr_object_end (&json_ctx);

  return 0;
}
