#ifndef MORESAMPLER_NEBULA_H
#define MORESAMPLER_NEBULA_H

// Nebula F0 estimator used by moresampler.
// Algorithm: Kanru Hua, Interspeech 2018 / arXiv:1710.11317.
// nebula_model.inc contains embedded GMMs and likelihood-map processing.
// nebula_features.c extracts IF/SNR features.
// nebula_f0.c performs F0 estimation, voicing and refinement.
// Model tables are stored in model/nebula_gmm.inc and model/nebula_lcal.inc.

#include <stddef.h>

// Result object returned by nebula_est.
// nebula_result_free releases the F0 contour, likelihood rows and result.
typedef struct nebula_result {
    float *f0;              // F0 contour, 0 = unvoiced
    float **lmap_rows;      // per-frame likelihood / feature rows
    void *aux;              // auxiliary data
    float *f_axis;          // candidate F0 axis (Hz or bin centers)
    int nfrm;               // number of frames
    int lmap_width;         // columns in each likelihood row
} nebula_result;

void nebula_result_free(nebula_result *r);

typedef struct nebula_options {
    float fmin, fmax, thop;
    int use_peak_likelihood, skip_voicing;
    float dither_level, voicing_time_const, viterbi_sigma;
    float lmap_smooth, voicing_mu, voicing_var;
    int n_pass, nhar, kalman_win;
} nebula_options;

nebula_options nebula_init(float thop);

// Estimate F0 and voicing likelihoods from a waveform.
// Processing includes resampling, preprocessing, IF/SNR extraction, GMM
// likelihoods, Viterbi smoothing and F0 refinement.
nebula_result *nebula_est(
    nebula_options opt, float *wave, int nx,
    float fs);

// Estimate an F0 contour from a waveform using the LLSM analysis parameters.
// Returns a newly allocated array of length *out_nfrm; the caller frees it.
float *f0_from_wave(
    nebula_options opt, float *x, int nx,
    int fs,
    int *out_nfrm);

// Apply optional post-refinement to an F0 contour.
// Leading analysis parameters match f0_from_wave / nebula_est; only
// thop, n_pass, nhar, kalman_win and the waveform/F0 inputs are used.
float *biased_f0_estimation(
    nebula_options opt, float *wave, int nx,
    float fs,
    float *f0_in, int nfrm);

// Extract IF/SNR features for each analysis band.
void estimate_ifsnr(
    float *x, int nx,
    const int *naxis, int nfrm,
    const float *fc, const float *fres, int nband,
    const char *wtype, const char *stype,
    float **SNR1, float **IF1,
    float **SNR2, float **IF2);

#endif /* MORESAMPLER_NEBULA_H */
