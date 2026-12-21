#ifndef MORESAMPLER_OTOGEN_FEATURES_H
#define MORESAMPLER_OTOGEN_FEATURES_H

#include "otogen.h"
#include <math.h>

typedef struct {
    int nmeta;
    int ndim;
    int *meta;
    FP_TYPE *data;
    int label;
} otogen_feature;

otogen_feature *otogen_feature_create(int nmeta, int ndim);
void otogen_feature_free(otogen_feature *frame);

static inline int otogen_fft_size(FP_TYPE x)
{
    return (int)pow(2.0, round(log2((double)x)));
}

FP_TYPE **otogen_stft(FP_TYPE *x, int nx, FP_TYPE fs, FP_TYPE hop_sec, FP_TYPE win_sec, int *nfrm);
lrh_observ *otogen_cepstra(FP_TYPE **spec, int nfrm, FP_TYPE fs, int order,
    int ncep, filterbank *bank, FP_TYPE win_sec);
FP_TYPE **otogen_band_energy(FP_TYPE **spec, int nfrm, FP_TYPE fs, filterbank *bank, FP_TYPE win_sec);
void otogen_trim_silence(FP_TYPE *x, int *nx, FP_TYPE fs, FP_TYPE thresh, FP_TYPE *t0, FP_TYPE *t1);

#endif
