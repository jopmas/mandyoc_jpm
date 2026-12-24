#ifndef MANDYOC_GLIBC_RAND_R_H
#define MANDYOC_GLIBC_RAND_R_H

#include <stdlib.h>

/*
 * rand_r with the algorithm of the GNU C library (glibc, stdlib/rand_r.c),
 * so that the random draws are the same on every platform. The rand_r of
 * macOS (and of other C libraries) gives another sequence for the same seed,
 * and the test scenarios with random particles or random initial strain then
 * differ from the expected outputs generated on Linux.
 *
 * Example: with seed = 1 the first three values are
 * 476707713, 1186278907 and 505671508. The values lie in [0, 2^31 - 1],
 * so dividing by RAND_MAX (2^31 - 1 on Linux and macOS) keeps them in [0, 1].
 */
static inline int glibc_rand_r(unsigned int *seed)
{
	unsigned int next = *seed;
	int result;

	next *= 1103515245;
	next += 12345;
	result = (unsigned int)(next / 65536) % 2048;

	next *= 1103515245;
	next += 12345;
	result <<= 10;
	result ^= (unsigned int)(next / 65536) % 1024;

	next *= 1103515245;
	next += 12345;
	result <<= 10;
	result ^= (unsigned int)(next / 65536) % 1024;

	*seed = next;

	return result;
}

#endif
