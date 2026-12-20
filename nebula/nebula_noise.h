#ifndef NEBULA_NOISE_H
#define NEBULA_NOISE_H

#include "../external/ciglet/ciglet.h"
#include "../external/fastapprox/fasttrig.h"

static inline float nebula_normal(void)
{
    float u1 = (float)rand() / RAND_MAX;
    float u2 = (float)rand() / RAND_MAX;
    return sqrt(-2.0 * log_2(u1)) * fastcosfull(2.0 * M_PI * u2);
}


#endif
