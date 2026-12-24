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
 * 476707713, 1186278907 and 505671508. It is compiled apart, in
 * glibc_rand_r.cpp, and not inlined, so the code around the calls is
 * compiled as with the rand_r of the C library and the round-off of the
 * results on Linux does not change.
 *
 * The values lie in [0, 2^31 - 1],
 * so dividing by RAND_MAX (2^31 - 1 on Linux and macOS) keeps them in [0, 1].
 */
int glibc_rand_r(unsigned int *seed);

#endif
