#include "otogen_features.h"

FP_TYPE **otogen_stft(FP_TYPE *x, int nx, FP_TYPE fs, FP_TYPE hop_sec, FP_TYPE win_sec, int *nfrm)
{
    int fft = otogen_fft_size(win_sec * fs);
    FP_TYPE hop_f = fs * hop_sec;
    int nwin_i = (int)ceil((double)(fs * win_sec));

    int count = (int)round(nx / hop_f);
    *nfrm = count;
    FP_TYPE **magn = (FP_TYPE **)calloc((size_t)count, sizeof(FP_TYPE *));
    for (size_t i = 0; i < (size_t)count; i++)
        magn[i] = (FP_TYPE *)calloc((size_t)((fft >> 1) + 1), sizeof(FP_TYPE));
    int *center = (int *)calloc((size_t)count, sizeof(int));
    int *nwin = (int *)calloc((size_t)count, sizeof(int));
    for (int i = 0; i < count; i++) {
        center[i] = (int)round((double)((FP_TYPE)i * hop_f));
        nwin[i] = nwin_i;
    }
    cig_stft_forward(x, nx, center, nwin, count, fft, "hamming", 1, 2, NULL, NULL, magn, NULL);
    free(center);
    free(nwin);
    return magn;
}

static void free_spgm(FP_TYPE **S, int nfrm)
{
    for (int i = 0; i < nfrm; i++)
        free(S[i]);
    free(S);
}

lrh_observ *otogen_cepstra(FP_TYPE **spec, int nfrm, FP_TYPE fs, int order,
    int ncep, filterbank *bank, FP_TYPE win_sec)
{
    int dims[256];
    for (int s = 0; s <= order; s++)
        dims[s] = ncep + 1;
    int fft = otogen_fft_size(win_sec * fs);
    lrh_observ *ob = lrh_create_observ(order + 1, nfrm, dims);
    FP_TYPE **mel = cig_filterbank_spectrogram(bank, spec, nfrm, fft, (int)fs, 1);
    int bands = bank->nchannel;
    int ncc = ncep < bands ? ncep : bands - 1;
    FP_TYPE **cc = (FP_TYPE **)malloc((size_t)nfrm * sizeof(FP_TYPE *));
    for (int t = 0; t < nfrm; t++) {
        FP_TYPE *dct = cig_dct(mel[t], bands);
        FP_TYPE dc = dct[0];
        if (ncc > 0)
            memmove(dct, dct + 1, (size_t)ncc * sizeof(FP_TYPE));
        dct[ncc] = dc;
        cc[t] = dct;
    }
    free_spgm(mel, nfrm);

    for (int t = 0; t < nfrm; t++)
        for (int k = 0; k < ncep; k++)
            lrh_obm(ob, t, k, 0) = cc[t][k];
    for (int t = 0; t < nfrm; t++)
        lrh_obm(ob, t, ncep, 0) = cc[t][ncep];

    for (int s = 1; s <= order; s++) {
        for (int t = 1; t < nfrm - 1; t++) {
            for (int k = 0; k <= ncep; k++)
                lrh_obm(ob, t, k, s) = 0.5f * (lrh_obm(ob, t + 1, k, s - 1)
                    - lrh_obm(ob, t - 1, k, s - 1));
        }
        for (int k = 0; k <= ncep; k++) {
            lrh_obm(ob, 0, k, s) = 0;
            lrh_obm(ob, nfrm - 1, k, s) = 0;
        }
    }
    free_spgm(cc, nfrm);
    return ob;
}

FP_TYPE **otogen_band_energy(FP_TYPE **spec, int nfrm, FP_TYPE fs, filterbank *bank, FP_TYPE win_sec)
{
    int fft = otogen_fft_size(win_sec * fs);
    return cig_filterbank_spectrogram(bank, spec, nfrm, fft, (int)fs, 1);
}

void otogen_trim_silence(FP_TYPE *x, int *nx, FP_TYPE fs, FP_TYPE thresh, FP_TYPE *t0, FP_TYPE *t1)
{
    const int n = *nx;
    int head = 0, tail = 0;
    for (int i = 0; i < n; i++) {
        if (x[i] >= thresh) {
            head = i;
            break;
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        if (x[i] >= thresh) {
            tail = n - i;
            break;
        }
    }
    *t0 = (FP_TYPE)head / fs;
    *t1 = (FP_TYPE)tail / fs;
    for (int i = 0; i < n - head; i++)
        x[i] = x[i + head];
    *nx = n - (head + tail);
}

otogen_feature *otogen_feature_create(int nmeta, int ndim)
{
    otogen_feature *frame = (otogen_feature *)malloc(sizeof(otogen_feature));
    frame->nmeta = nmeta;
    frame->ndim = ndim;
    frame->meta = (int *)calloc(nmeta, sizeof(int));
    frame->data = (FP_TYPE *)calloc(ndim, sizeof(FP_TYPE));
    frame->label = 0;
    return frame;
}

void otogen_feature_free(otogen_feature *frame)
{
    if (frame == NULL)
        return;
    free(frame->meta);
    free(frame->data);
    free(frame);
}
