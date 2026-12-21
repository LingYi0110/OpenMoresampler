#include "otogen_features.h"

#include <math.h>

#include "../logging.h"
#include "../utils.h"
#include "../lmix/lmix_utils.h"

otogen_ctx *otogen_ctx_create(void)
{
    otogen_ctx *ctx = (otogen_ctx *)calloc(1, sizeof(otogen_ctx));
    lrh_inference_stprune = 10.0f;
    ctx->nstate = 3;
    ctx->nstream = 1;
    ctx->ncep = 12;
    ctx->nmel = 20;
    ctx->nmel_delta = 18;
    ctx->fs = 44100.0f;
    ctx->fmin = 50.0f;
    ctx->fmax = 8000.0f;
    ctx->hop_sec = 0.01f;
    ctx->win_sec = 0.025f;
    ctx->pad_sec = 0.4f;
    ctx->silence_thresh = 0.005f;
    ctx->refine_sec = 0.1f;
    ctx->silence_floor = 0.5f;
    ctx->consonant_max_frames = 10;
    return ctx;
}

void otogen_ctx_free(otogen_ctx *ctx)
{
    if (ctx->g2p != NULL)
        otogen_g2p_free(ctx->g2p);
    if (ctx->phdict != NULL)
        otogen_phdict_free(ctx->phdict);
    if (ctx->wav_paths != NULL) {
        otogen_free_strings(ctx->wav_paths, ctx->nfile);
    }
    if (ctx->aliases != NULL) {
        otogen_free_strings(ctx->aliases, ctx->nfile);
    }
    if (ctx->band_e != NULL) {
        for (int i = 0; i < ctx->nfile; i++) {
            int nt = (ctx->observset != NULL && ctx->observset->samples[i] != NULL)
                ? ctx->observset->samples[i]->nt : 0;
            if (ctx->band_e[i] == NULL)
                continue;
            for (int t = 0; t < nt; t++)
                free(ctx->band_e[i][t]);
            free(ctx->band_e[i]);
        }
        free(ctx->band_e);
    }
    if (ctx->labels != NULL) {
        for (int i = 0; i < ctx->nfile; i++)
            otogen_label_free(ctx->labels[i]);
        free(ctx->labels);
    }
    if (ctx->trim != NULL)
        free(ctx->trim);
    otogen_bmodel_free(ctx->boundary_model);
    free(ctx->duration_extra);
    lrh_delete_observset(ctx->observset);
    lrh_delete_segset(ctx->segset);
    lrh_delete_model(ctx->model);
    free(ctx);
}

int otogen_load_phdict(otogen_ctx *ctx, const char *json)
{
    cJSON *root = cJSON_Parse(json);
    if (root == NULL)
        return 0;
    if (ctx->phdict != NULL)
        otogen_phdict_free(ctx->phdict);
    ctx->phdict = otogen_phdict_from_json(root);
    cJSON_Delete(root);
    return 1;
}

int otogen_scan_wavs(otogen_ctx *ctx, const wchar_t *dir)
{
    size_t n = 0;
    wchar_t **names = list_files(dir, L".wav", &n);
    if (names == NULL)
        return 0;
    wchar_t *pref = path_dir_prefix(dir);
    ctx->wav_paths = (wchar_t **)realloc(ctx->wav_paths,
        (size_t)(ctx->nfile + (int)n) * sizeof(wchar_t *));
    for (int i = 0; i < (int)n; i++) {
        ctx->wav_paths[ctx->nfile + i] = wstr_concat(pref, names[i]);
    }
    ctx->nfile += (int)n;
    free(pref);
    otogen_free_strings(names, n);
    return 1;
}

int otogen_aliases_from_wavs(otogen_ctx *ctx)
{
    if (ctx->wav_paths == NULL) {
        fwrite("Error: list of file names not initialized yet.\n", 1, 0x2F, stderr);
        return 0;
    }
    if (ctx->aliases != NULL) {
        otogen_free_strings(ctx->aliases, ctx->nfile);
    }
    ctx->aliases = (wchar_t **)calloc((size_t)ctx->nfile, sizeof(wchar_t *));
    for (int i = 0; i < ctx->nfile; i++) {
        if (ctx->wav_paths[i] == NULL)
            return 0;
        wchar_t *base = path_basename(ctx->wav_paths[i]);
        ctx->aliases[i] = wstr_ndup(base, wcslen(base) - 4);
        free(base);
    }
    return 1;
}

int otogen_analyze_audio(otogen_ctx *ctx)
{
    if (ctx->wav_paths == NULL) {
        fwrite("Error: list of file names not initialized yet.\n", 1, 0x2F, stderr);
        return 0;
    }
    if (ctx->observset != NULL)
        lrh_delete_observset(ctx->observset);

    int nfft_fb = otogen_fft_size(ctx->win_sec * ctx->fs);
    filterbank *fbank = cig_create_melfreq_filterbank(nfft_fb / 2, ctx->fs * 0.5f,
        ctx->nmel, ctx->fmin, ctx->fmax, 1.0f);
    filterbank *fbank_d = cig_create_melfreq_filterbank(nfft_fb / 2, ctx->fs * 0.5f,
        ctx->nmel_delta, ctx->fmin, ctx->fmax, 1.0f);

    ctx->observset = lrh_create_empty_observset(ctx->nfile);
    ctx->band_e = (FP_TYPE ***)calloc((size_t)ctx->nfile, sizeof(FP_TYPE **));
    ctx->trim = (FP_TYPE *)calloc((size_t)ctx->nfile, 2 * sizeof(FP_TYPE));

    for (int i = 0; i < ctx->nfile; i++) {
        FP_TYPE *wav;
        int fs = 0, nbit = 0, nx = 0;
        FP_TYPE *rs;
        int nrs = 0;
        int pad;
        FP_TYPE *padded;
        int npad;
        FP_TYPE peak;
        FP_TYPE **spec;
        int nfrm = 0;
        char *path_mbs = wchar_to_mbs(ctx->wav_paths[i]);
#if MORESAMPLER_ARCH == 64
        FILE *fp = _wfopen(ctx->wav_paths[i], L"rb");
        if (fp != NULL) {
            wav = wavread_fp(fp, &fs, &nbit, &nx);
            fclose(fp);
        } else {
            puts("File not found.");
            wav = NULL;
        }
#else
        wav = wavread(path_mbs, &fs, &nbit, &nx);
#endif
        if (wav == NULL) {
            fprintf(stderr, "Error: can't open wav file '%s'.\n", path_mbs);
            free(path_mbs);
            cig_delete_filterbank(fbank);
            cig_delete_filterbank(fbank_d);
            return 0;
        }
        free(path_mbs);
        otogen_trim_silence(wav, &nx, (FP_TYPE)fs, ctx->silence_thresh,
            &ctx->trim[2 * i], &ctx->trim[2 * i + 1]);
        printf("\rAnalyzing %d/%d...", i + 1, ctx->nfile);
        fflush(stdout);

        rs = cig_rresample(wav, nx, ctx->fs / (FP_TYPE)fs, &nrs);
        pad = (int)round((double)(ctx->pad_sec * ctx->fs));
        npad = 2 * pad + nrs;
        padded = (FP_TYPE *)calloc((size_t)npad, sizeof(FP_TYPE));
        peak = 0.0f;
        if (nrs > 0) {
            for (int t = 0; t < nrs; t++) {
                FP_TYPE a = (FP_TYPE)fabs((double)rs[t]);
                if (peak < a)
                    peak = a;
            }
            for (int t = 0; t < nrs; t++)
                padded[pad + t] = rs[t] * (1.0f / peak);
        }
        for (int t = 0; t < npad; t++) {
            int r = rand();
            padded[t] += ((FP_TYPE)r / RAND_MAX - 0.5) * 2.0 * 0.005;
        }

        spec = otogen_stft(padded, npad, ctx->fs, ctx->hop_sec, ctx->win_sec, &nfrm);
        ctx->observset->samples[i] = otogen_cepstra(spec, nfrm, ctx->fs,
            ctx->nstream, ctx->ncep, fbank, ctx->win_sec);
        ctx->band_e[i] = otogen_band_energy(spec, nfrm, ctx->fs, fbank_d, ctx->win_sec);
        for (size_t j = 0; j < (size_t)nfrm; j++)
            free(spec[j]);
        free(spec);
        free(wav);
        free(rs);
        free(padded);
    }
    putchar('\n');
    cig_delete_filterbank(fbank);
    cig_delete_filterbank(fbank_d);

    {
        int ns = ctx->nstream + 1;
        int nd = ctx->ncep + 1;

        for (int d = 0; d < ns; d++) {
            FP_TYPE *sum = (FP_TYPE *)calloc((size_t)nd, sizeof(FP_TYPE));
            FP_TYPE *sq = (FP_TYPE *)calloc((size_t)nd, sizeof(FP_TYPE));
            int ntot = 0;

            for (int f = 0; f < ctx->nfile; f++) {
                lrh_observ *ob = ctx->observset->samples[f];
                int ntd = ob->ndim[d];
                ntot += ob->nt;
                if (ob->nt <= 0 || ntd <= 0)
                    continue;
                for (int t = 0; t < ob->nt; t++) {
                    for (int k = 0; k < ntd; k++) {
                        FP_TYPE v = lrh_obm(ob, t, k, d);
                        sum[k] += v;
                        sq[k] += v * v;
                    }
                }
            }
            {
                FP_TYPE inv = 1.0f / (FP_TYPE)ntot;
                for (int k = 0; k < nd; k++) {
                    FP_TYPE mean = sum[k] * inv;
                    sum[k] = mean;
                    sq[k] = (FP_TYPE)sqrt((double)(sq[k] * inv - mean * mean));
                }
            }
            for (int f = 0; f < ctx->nfile; f++) {
                lrh_observ *ob = ctx->observset->samples[f];
                if (ob->nt <= 0)
                    continue;
                for (int t = 0; t < ob->nt; t++) {
                    for (int k = 0; k < nd; k++) {
                        FP_TYPE v = lrh_obm(ob, t, k, d) - sum[k];
                        lrh_obm(ob, t, k, d) = v / sq[k] * 10.0f;
                    }
                }
            }
            free(sum);
            free(sq);
        }
    }
    return 1;
}

void otogen_init_segmentation(otogen_ctx *ctx)
{
    int nstream;

    if (ctx->observset == NULL) {
        fwrite("Error: audio data not initialized yet.\n", 1, 0x27, stderr);
        return;
    }
    if (ctx->phdict == NULL) {
        fwrite("Error: phoneme dictionary not initialized yet.\n", 1, 0x2F, stderr);
        return;
    }
    if (ctx->labels == NULL) {
        if (ctx->g2p == NULL) {
            fwrite("Error: grapheme-to-phoneme dictionary not initialized yet.\n", 1, 0x3B, stderr);
            return;
        }
        if (ctx->aliases == NULL) {
            fwrite("Error: list of plain text not initialized yet.\n", 1, 0x2F, stderr);
            return;
        }
        ctx->labels = (otogen_label **)calloc((size_t)ctx->nfile, sizeof(otogen_label *));
        for (int i = 0; i < ctx->nfile; i++)
            ctx->labels[i] = otogen_g2p_apply(ctx->g2p, ctx->aliases[i]);
    }

    if (ctx->segset != NULL)
        lrh_delete_segset(ctx->segset);
    ctx->segset = lrh_create_empty_segset(ctx->nfile);
    ctx->duration_extra = (int *)calloc((size_t)ctx->nfile, sizeof(int));
    nstream = ctx->nstream + 1;

    for (int i = 0; i < ctx->nfile; i++) {
        otogen_label *lab = ctx->labels[i];
        lrh_observ *ob = ctx->observset->samples[i];
        int nph = lab->nseg;
        int nseg = nph * ctx->nstate;
        FP_TYPE duration = (FP_TYPE)ob->nt * ctx->hop_sec;
        int nnonconsonant = 0;
        lrh_seg *seg;

        for (int p = 0; p < nph; p++) {
            // Rounding the per-phoneme duration first can shift a state by one frame.
            lab->tbegin[p] = (FP_TYPE)p * duration / lab->nseg;
            lab->tend[p] = (FP_TYPE)(p + 1) * duration / lab->nseg;
            nnonconsonant += !otogen_is_consonant(ctx->phdict, lab->phoneme[p]);
        }

        if (nnonconsonant - 2 <= 0) {
            ctx->duration_extra[i] = 50;
        } else {
            ctx->duration_extra[i] = (int)((duration - (ctx->pad_sec + ctx->pad_sec))
                / ((FP_TYPE)ctx->nstate * ctx->hop_sec
                    * (FP_TYPE)(nnonconsonant - 2)));
        }
        seg = lrh_create_seg(nstream, nseg);
        for (int p = 0; p < nph; p++) {
            int index = otogen_phoneme_index(ctx->phdict, lab->phoneme[p]);
            int base;

            if (index < 0) {
                char *m = wchar_to_mbs(lab->phoneme[p]);
                fprintf(stderr, "Error: unknown phoneme '%s' at %d.\n", m, i);
                free(m);
                return;
            }
            base = index * ctx->nstate;
            for (int st = 0; st < ctx->nstate; st++) {
                int si = p * ctx->nstate + st;
                seg->time[si] = (int)floor(
                    (lab->tbegin[p]
                        + ((double)lab->tend[p] - lab->tbegin[p])
                            / ctx->nstate * (st + 1))
                    / ctx->hop_sec);
                seg->durstate[si] = base + st;
                for (int s = 0; s < nstream; s++)
                    seg->outstate[s][si] = base + st;
            }
        }
        ctx->segset->samples[i] = seg;
    }
}

void otogen_init_model(otogen_ctx *ctx, int skip_stats)
{
    int nstream;
    int ndur;
    int *ngmm;
    int *nmix;
    int *ndim;
    int feat_dim;
    lrh_model_stat *st;

    if (ctx->observset == NULL) {
        fwrite("Error: audio data not initialized yet.\n", 1, 0x27, stderr);
        return;
    }
    if (ctx->phdict == NULL) {
        fwrite("Error: phoneme dictionary not initialized yet.\n", 1, 0x2F, stderr);
        return;
    }
    if (ctx->segset == NULL) {
        fwrite("Error: segmentation not initialized yet.\n", 1, 0x29, stderr);
        return;
    }
    if (ctx->model != NULL)
        lrh_delete_model(ctx->model);

    nstream = ctx->nstream + 1;
    ndur = ctx->nstate * ctx->phdict->all->count;
    feat_dim = ctx->ncep + 1;
    ngmm = (int *)malloc((size_t)nstream * sizeof(int));
    nmix = (int *)malloc((size_t)nstream * sizeof(int));
    ndim = (int *)malloc((size_t)nstream * sizeof(int));
    for (int i = 0; i < nstream; i++) {
        ngmm[i] = ndur;
        nmix[i] = 1;
        ndim[i] = feat_dim;
    }
    ctx->model = lrh_create_model(nstream, ngmm, ndur, nmix, ndim);
    free(ngmm);
    free(nmix);
    free(ndim);

    for (int i = 0; i < ctx->phdict->all->count; i++) {
        if (otogen_is_silence(ctx->phdict, ctx->phdict->names[i])) {
            for (int stt = 0; stt < ctx->nstate; stt++) {
                int di = i * ctx->nstate + stt;
                ctx->model->durations[di]->vfloor = 400.0f;
            }
        }
    }

    st = lrh_model_stat_from_model(ctx->model);
    for (int i = 0; i < ctx->nfile; i++)
        lrh_collect_init(st, ctx->observset->samples[i], ctx->segset->samples[i]);
    lrh_model_update(ctx->model, st, 0);

    if (skip_stats == 0) {
        int nfile = ctx->nfile;
        struct otogen_stream_acc {
            FP_TYPE *valsum;
            FP_TYPE *sqrsum;
            int ntot;
            int ndim;
        } **acc;

        acc = (struct otogen_stream_acc **)calloc((size_t)nstream, sizeof(*acc));
        for (int s = 0; s < nstream; s++) {
            acc[s] = (struct otogen_stream_acc *)malloc(sizeof(struct otogen_stream_acc));
            acc[s]->valsum = (FP_TYPE *)calloc((size_t)feat_dim, sizeof(FP_TYPE));
            acc[s]->sqrsum = (FP_TYPE *)calloc((size_t)feat_dim, sizeof(FP_TYPE));
            acc[s]->ntot = 0;
            acc[s]->ndim = feat_dim;
            for (int f = 0; f < nfile; f++) {
                lrh_observ *ob = ctx->observset->samples[f];
                int nd;

                if (ob->nt > 0) {
                    nd = ob->ndim[s];
                    if (nd > 0) {
                        for (int t = 0; t < ob->nt; t++) {
                            for (int k = 0; k < nd; k++) {
                                FP_TYPE v = lrh_obm(ob, t, k, s);
                                acc[s]->valsum[k] += v;
                                acc[s]->sqrsum[k] += v * v;
                            }
                        }
                    }
                }
                acc[s]->ntot += ob->nt;
            }
        }
        if (ndur > 0) {
            for (int s = 0; s < nstream; s++) {
                FP_TYPE inv;
                lrh_stream *stm;

                if (feat_dim <= 0)
                    continue;
                inv = 1.0f / (FP_TYPE)acc[s]->ntot;
                stm = ctx->model->streams[s];
                for (int g = 0; g < ndur; g++) {
                    lrh_gmm *gmm = stm->gmms[g];
                    for (int k = 0; k < feat_dim; k++) {
                        FP_TYPE mean = acc[s]->valsum[k] * inv;
                        FP_TYPE m2 = acc[s]->sqrsum[k] * inv;
                        gmm->mean[k] = mean;
                        gmm->var[k] = m2 - mean * mean;
                    }
                }
            }
        }
        for (int s = 0; s < nstream; s++) {
            if (acc[s] != NULL) {
                free(acc[s]->valsum);
                free(acc[s]->sqrsum);
                free(acc[s]);
            }
        }
        free(acc);
    }
    lrh_delete_model_stat(st);
}

void otogen_train(otogen_ctx *ctx, int niter, int hsmm)
{
    FP_TYPE prev = 0.0f;

    if (ctx->observset == NULL) {
        fwrite("Error: audio data not initialized yet.\n", 1, 0x27, stderr);
        return;
    }
    if (ctx->segset == NULL) {
        fwrite("Error: segmentation not initialized yet.\n", 1, 0x29, stderr);
        return;
    }
    if (ctx->model == NULL) {
        fwrite("Error: model not initialized yet.\n", 1, 0x22, stderr);
        return;
    }
    if (ctx->duration_extra == NULL) {
        fwrite("Error: list of inference settings not initialized yet.\n", 1, 0x37, stderr);
        return;
    }

    for (int it = 0; it < niter; it++) {
        lrh_model_stat *st;
        FP_TYPE sum = 0.0f;
        FP_TYPE mean;

        printf("Iteration %d/%d: ", it + 1, niter);
        fflush(stdout);
        st = lrh_model_stat_from_model(ctx->model);
        for (int i = 0; i < ctx->nfile; i++) {
            lrh_observ *ob = ctx->observset->samples[i];
            lrh_seg *seg = ctx->segset->samples[i];
            FP_TYPE ll;

            if (seg->nseg > 0)
                seg->time[seg->nseg - 1] = ob->nt;
            lrh_inference_duration_extra = ctx->duration_extra[i];
            if (hsmm)
                ll = lrh_estimate(st, ctx->model, ob, seg);
            else
                ll = lrh_estimate_geometric(st, ctx->model, ob, seg);
            if (ll < -1000000000.0)
                fprintf(stderr, "Warning: unsuccessful inference on sample %d/%d.\n",
                    i + 1, ctx->nfile);
            sum += ll;
        }
        mean = sum / (FP_TYPE)ctx->nfile;
        printf("Mean log likelihood = %f\n", (double)mean);
        lrh_model_update(ctx->model, st, hsmm ? 0 : 1);
        lrh_delete_model_stat(st);
        if (it > 1 && prev + 1.0 >= (double)mean) {
            printf("Convergence reached at iteration %d.\n", it + 1);
            return;
        }
        prev = mean;
    }
}

void otogen_limit_consonant_durations(otogen_ctx *ctx)
{

    if (ctx->model == NULL) {
        fwrite("Error: model not initialized yet.\n", 1, 0x22, stderr);
        return;
    }
    if (ctx->phdict == NULL) {
        fwrite("Error: phoneme dictionary not initialized yet.\n", 1, 0x2F, stderr);
        return;
    }
    for (int i = 0; i < ctx->phdict->all->count; i++) {
        int base = i * ctx->nstate;
        wchar_t *name = ctx->phdict->names[i];
        if (!otogen_is_silence(ctx->phdict, name)
            && otogen_is_consonant(ctx->phdict, name)) {
            for (int st = 0; st < ctx->nstate; st++)
                ctx->model->durations[base + st]->ceil = ctx->consonant_max_frames;
        }
    }
}

void otogen_align(otogen_ctx *ctx, int geometric)
{

    if (ctx->observset == NULL) {
        fwrite("Error: audio data not initialized yet.\n", 1, 0x27, stderr);
        return;
    }
    if (ctx->segset == NULL) {
        fwrite("Error: segmentation not initialized yet.\n", 1, 0x29, stderr);
        return;
    }
    if (ctx->model == NULL) {
        fwrite("Error: model not initialized yet.\n", 1, 0x22, stderr);
        return;
    }
    if (ctx->phdict == NULL) {
        fwrite("Error: phoneme dictionary not initialized yet.\n", 1, 0x2F, stderr);
        return;
    }
    if (ctx->duration_extra == NULL) {
        fwrite("Error: list of inference settings not initialized yet.\n", 1, 0x37, stderr);
        return;
    }

    for (int i = 0; i < ctx->nfile; i++) {
        lrh_observ *ob = ctx->observset->samples[i];
        lrh_seg *seg = ctx->segset->samples[i];
        FP_TYPE *outp;
        int *path;

        lrh_inference_duration_extra = ctx->duration_extra[i];
        if (geometric) {
            outp = lrh_sample_outputprob_lg_full(ctx->model, ob, seg);
            path = lrh_viterbi_geometric(ctx->model, seg, outp, ob->nt, NULL);
        } else {
            outp = lrh_sample_outputprob_lg(ctx->model, ob, seg);
            path = lrh_viterbi(ctx->model, seg, outp, ob->nt, NULL);
        }
        if (seg->nseg > 0) {
            for (int j = 0; j < seg->nseg; j++)
                seg->time[j] = path[j];
        }
        free(outp);
        free(path);

        if (ctx->labels != NULL && seg->nseg > 0) {
            otogen_label *lab = ctx->labels[i];
            FP_TYPE hop = ctx->hop_sec;
            int st = ctx->nstate;
            int p = 0;
            FP_TYPE prev = 0.0f;
            int idx = st;
            while (1) {
                lab->tbegin[p] = prev * hop;
                lab->tend[p] = hop * (FP_TYPE)seg->time[idx - 1];
                if (seg->nseg <= idx)
                    break;
                prev = (FP_TYPE)seg->time[idx - 1];
                idx += st;
                ++p;
            }
        }
    }
}

#include "otogen_boundary_model.inc"

void otogen_load_boundary_model(otogen_ctx *ctx)
{
    ctx->boundary_model = otogen_bmodel_from_table(otogen_boundary_model);
}

otogen_bmodel_cell *otogen_cell_create(int ndim)
{
    otogen_bmodel_cell *cell = (otogen_bmodel_cell *)malloc(sizeof(otogen_bmodel_cell));
    cell->mean = (float *)calloc(sizeof(float) * ndim, 1);
    cell->ndim = ndim;
    cell->weight = 1e10f;
    return cell;
}

void otogen_cell_free(otogen_bmodel_cell *cell)
{
    if (cell != NULL) {
        free(cell->mean);
        free(cell);
    }
}

__attribute__((noinline))
otogen_bmodel *otogen_bmodel_create(int nclass, int ndim)
{
    otogen_bmodel *m = (otogen_bmodel *)malloc(sizeof(otogen_bmodel));
    m->cell = (otogen_bmodel_cell ***)malloc((size_t)nclass * sizeof(otogen_bmodel_cell **));
    for (int i = 0; i < nclass; i++) {
        m->cell[i] = (otogen_bmodel_cell **)malloc((size_t)nclass * sizeof(otogen_bmodel_cell *));
        for (int j = 0; j < nclass; j++)
            m->cell[i][j] = otogen_cell_create(ndim);
    }
    m->nclass = nclass;
    m->ndim = ndim;
    return m;
}

void otogen_bmodel_free(otogen_bmodel *m)
{
    if (m == NULL)
        return;
    for (int i = 0; i < m->nclass; i++)
        for (int j = 0; j < m->nclass; j++)
            otogen_cell_free(m->cell[i][j]);
    size_t count = m->nclass;
    otogen_bmodel_cell ***rows = m->cell;
    for (size_t i = 0; i < count; i++)
        free(rows[i]);
    free(rows);
    free(m);
}

float *otogen_bmodel_to_table(otogen_bmodel *m, int *length)
{
    int cells = m->nclass * m->nclass;
    *length = 2 + cells + cells * m->ndim;
    float *table = (float *)calloc(*length, sizeof(float));
    int nclass = m->nclass;
    int ndim = m->ndim;
    table[0] = (float)nclass;
    table[1] = (float)ndim;
    int off = 2;
    for (int i = 0; i < nclass; i++)
        for (int j = 0; j < nclass; j++)
            table[off++] = m->cell[i][j]->weight;
    for (int i = 0; i < nclass; i++) {
        for (int j = 0; j < nclass; j++) {
            otogen_bmodel_cell *cell = m->cell[i][j];
            if (cell->weight < 1.0f) {
                for (int k = 0; k < ndim; k++)
                    table[off++] = cell->mean[k];
            }
        }
    }
    *length = off;
    return table;
}

otogen_bmodel *otogen_bmodel_from_table(const float *table)
{
    int nclass = (int)table[0];
    int ndim = (int)table[1];
    otogen_bmodel *m = otogen_bmodel_create(nclass, ndim);
    int off = 2;
    for (int i = 0; i < nclass; i++)
        for (int j = 0; j < nclass; j++)
            m->cell[i][j]->weight = table[off++];
    for (int i = 0; i < nclass; i++) {
        for (int j = 0; j < nclass; j++) {
            otogen_bmodel_cell *cell = m->cell[i][j];
            if (cell->weight < 1.0f) {
                for (int k = 0; k < ndim; k++)
                    cell->mean[k] = table[off++];
            }
        }
    }
    return m;
}

static int otogen_phoneme_class(otogen_phdict *d, const wchar_t *ph)
{
    if (otogen_is_voiced(d, ph))
        return 0;
    if (otogen_is_unvoiced(d, ph))
        return 1;
    if (otogen_is_semi(d, ph))
        return 2;
    if (otogen_is_vowel(d, ph))
        return 3;
    if (otogen_is_silence(d, ph))
        return 4;
    return -1;
}

__attribute__((noinline))
static int otogen_fill_bfeat(otogen_feature *frame, int t, int nt, FP_TYPE **band, int nband)
{
    if (t <= 3 || t + 5 >= nt || frame->nmeta != 5 || frame->ndim != 270)
        return 0;
    FP_TYPE *feat = frame->data;
    frame->meta[0] = 0;
    frame->meta[1] = 0;
    frame->meta[2] = 0;
    frame->meta[3] = 8;
    frame->meta[4] = 10;
    for (int i = 0; i < 4; i++) {
        FP_TYPE *left = cig_dct(band[t - 4 + i], nband);
        FP_TYPE *right = cig_dct(band[t + 1 + i], nband);
        for (int k = 0; k < 10; k++) {
            feat[i * 10 + k] = left[k];
            feat[40 + i * 10 + k] = right[k];
        }
        free(left);
        free(right);
    }
    for (int i = 1; i < 8; i++) {
        for (int k = 0; k < 10; k++)
            feat[80 + (i - 1) * 10 + k] = (FP_TYPE)fabs((double)(feat[i * 10 + k] - feat[(i - 1) * 10 + k]));
    }
    for (int i = 0; i < 6; i++) {
        for (int k = 0; k < 10; k++) {
            FP_TYPE a = feat[i * 10 + k] + feat[(i + 2) * 10 + k] - 2.0f * feat[(i + 1) * 10 + k];
            feat[150 + i * 10 + k] = a * a;
        }
    }
    for (int i = 0; i < 6; i++) {
        for (int k = 0; k < 10; k++) {
            FP_TYPE a = feat[(i + 2) * 10 + k] - feat[i * 10 + k];
            feat[210 + i * 10 + k] = a * a;
        }
    }
    return 1;
}

FP_TYPE otogen_lda_sigmoid(otogen_bmodel_cell *cell, const FP_TYPE *feat)
{
    FP_TYPE s = cell->mean[0];
    for (int k = 0; k < cell->ndim - 1; k++)
        s += cell->mean[k + 1] * feat[k];
    if (s < -20.0f)
        s = -20.0f;
    if (s > 20.0f)
        s = 20.0f;
    return 1.0f / (exp_2(-s) + 1.0f);
}

void otogen_refine_alignment(otogen_ctx *ctx, int mode)
{
    if (ctx->observset == NULL) {
        fwrite("Error: audio data not initialized yet.\n", 1, 0x27, stderr);
        return;
    }
    if (ctx->phdict == NULL) {
        fwrite("Error: phoneme dictionary not initialized yet.\n", 1, 0x2F, stderr);
        return;
    }
    if (ctx->labels == NULL) {
        fwrite("Error: list of labels not initialized yet.\n", 1, 0x2B, stderr);
        return;
    }
    if (ctx->boundary_model == NULL) {
        fwrite("Error: model not initialized yet.\n", 1, 0x22, stderr);
        return;
    }

    for (int fi = 0; fi < ctx->nfile; fi++) {
        otogen_label *lab = ctx->labels[fi];
        lrh_observ *ob;
        FP_TYPE **band;
        int nt;
        FP_TYPE hop;
        double inv_hop;
        int win_big;
        int win_small;
        otogen_feature **feat_at;
        FP_TYPE **prob_at;

        ob = ctx->observset->samples[fi];
        nt = ob->nt;
        band = ctx->band_e[fi];
        hop = ctx->hop_sec;
        // Keep the reciprocal precise until the boundary frame is truncated.
        inv_hop = 1.0 / hop;
        feat_at = (otogen_feature **)calloc((size_t)nt, sizeof(otogen_feature *));
        prob_at = (FP_TYPE **)calloc((size_t)nt, sizeof(FP_TYPE *));
        for (size_t t = 0; t < (size_t)nt; t++)
            prob_at[t] = (FP_TYPE *)calloc(25, sizeof(FP_TYPE));
        for (int t = 0; t < nt; t++) {
            if (t <= 3 || t + 9 >= nt)
                continue;
            otogen_feature *frame = otogen_feature_create(5, 270);
            otogen_fill_bfeat(frame, t, nt, band, ctx->nmel_delta);
            feat_at[t] = frame;
            if (mode == 1 && frame != NULL) {
                for (int i = 0; i < 5; i++) {
                    for (int j = 0; j < 5; j++) {
                        otogen_bmodel_cell *cell = ctx->boundary_model->cell[i][j];
                        FP_TYPE p = cell->weight >= 0.5f ? 0 : otogen_lda_sigmoid(cell, frame->data);
                        prob_at[t][i * 5 + j] = p <= 0.5f ? 0.00001f : p;
                    }
                }
            }
        }

        if (mode == 1) {
            int nph = lab->nseg;
            int nseg = 2 * nph - 1;
            lrh_model *bm;
            lrh_seg *bseg;
            FP_TYPE *outp;
            int *path;

            bm = lrh_create_empty_model(0, nph + 1);
            for (int p = 0; p < nph; p++) {
                lrh_duration *d = lrh_create_duration();
                d->mean = (lab->tend[p] - lab->tbegin[p]) / hop;
                d->var = 500.0f;
                d->floor = 3;
                bm->durations[p + 1] = d;
            }
            bm->durations[0] = lrh_create_duration();
            bm->durations[0]->mean = 0.0f;
            bm->durations[0]->var = 2.0f;
            bm->durations[0]->ceil = 8;

            bseg = lrh_create_seg(0, nseg);
            for (int p = 0; p < nph; p++) {
                bseg->time[2 * p] = (int)(lab->tend[p] * inv_hop);
                bseg->durstate[2 * p] = p + 1;
                if (p != nph - 1) {
                    bseg->time[2 * p + 1] = (int)(lab->tend[p] * inv_hop + 1.0f);
                    bseg->durstate[2 * p + 1] = 0;
                }
            }

            outp = (FP_TYPE *)calloc((size_t)nt * (size_t)nseg, sizeof(FP_TYPE));
            {
                FP_TYPE floor_ll = log_2(ctx->silence_floor);
                for (int t = 0; t < nt; t++) {
                    for (int j = 0; j < nph; j++)
                        outp[t * nseg + 2 * j] = floor_ll;
                }
            }
            win_big = (int)(ctx->refine_sec / hop);
            win_small = (int)(0.05 / hop);
            for (int p = 0; p < nph - 1; p++) {
                int c0 = otogen_phoneme_class(ctx->phdict, lab->phoneme[p]);
                int c1 = otogen_phoneme_class(ctx->phdict, lab->phoneme[p + 1]);
                int tb = (int)round((double)(lab->tbegin[p] * inv_hop));
                int tm = (int)round((double)(lab->tend[p] * inv_hop));
                int te = (int)round((double)(lab->tend[p + 1] * inv_hop));
                int lo;
                int hi;
                int pair = (c0 >= 0 && c1 >= 0) ? c0 * 5 + c1 : -1;
                for (int t = 0; t < nt; t++)
                    outp[t * nseg + 2 * p + 1] = -1.0e10f;
                lo = tb - win_small;
                if (lo < tm - win_big)
                    lo = tm - win_big;
                if (lo < 0)
                    lo = 0;
                hi = te + win_small;
                if (hi > tm + win_big)
                    hi = tm + win_big;
                if (hi > nt)
                    hi = nt;
                if (pair >= 0) {
                    for (int t = lo; t < hi; t++) {
                        outp[t * nseg + 2 * p + 1] = prob_at[t][pair];
                    }
                }
            }
            path = lrh_viterbi(bm, bseg, outp, nt, NULL);
            if (path != NULL && nph > 1) {
                for (int p = 1; p < nph; p++) {
                    FP_TYPE mid = 0.5f * hop * (FP_TYPE)(path[2 * p - 2] + path[2 * p - 1]);
                    lab->tend[p - 1] = mid;
                    lab->tbegin[p] = mid;
                }
            }
            free(path);
            lrh_delete_seg(bseg);
            lrh_delete_model(bm);
            free(outp);
        } else if (lab->nseg > 2) {
            win_big = (int)(0.2 / hop);
            win_small = (int)(0.05 / hop);
            for (int p = 1; p < lab->nseg - 1; p++) {
                int c0 = otogen_phoneme_class(ctx->phdict, lab->phoneme[p - 1]);
                int c1 = otogen_phoneme_class(ctx->phdict, lab->phoneme[p]);
                int tb;
                int tm;
                int te;
                int lo;
                int hi;
                FP_TYPE best;
                int best_t;

                if (c0 < 0 || c1 < 0)
                    continue;
                if (ctx->boundary_model->cell[c0][c1]->weight > 0.5f)
                    continue;
                if ((c0 | c1) == 0
                    && otogen_is_consonant(ctx->phdict, lab->phoneme[p - 1])
                    && otogen_is_consonant(ctx->phdict, lab->phoneme[p]))
                    continue;
                tb = (int)round((double)(lab->tbegin[p - 1] * inv_hop));
                tm = (int)round((double)(lab->tbegin[p] * inv_hop));
                te = (int)round((double)(lab->tend[p] * inv_hop));
                lo = tb - win_small;
                if (lo < tm - win_big)
                    lo = tm - win_big;
                if (lo < 0)
                    lo = 0;
                hi = te + win_small;
                if (hi > tm + win_big)
                    hi = tm + win_big;
                if (hi > nt)
                    hi = nt;
                best = 0.0f;
                best_t = tm;
                for (int t = lo; t < hi; t++) {
                    FP_TYPE s;
                    if (feat_at[t] == NULL)
                        continue;
                    s = otogen_lda_sigmoid(ctx->boundary_model->cell[c0][c1], feat_at[t]->data);
                    if (s > best) {
                        best = s;
                        best_t = t;
                    }
                }
                if (best <= 0.5f)
                    best_t = tm;
                lab->tend[p - 1] = hop * (FP_TYPE)best_t;
                lab->tbegin[p] = hop * (FP_TYPE)best_t;
            }
        }

        for (int t = 0; t < nt; t++)
            otogen_feature_free(feat_at[t]);
        free(feat_at);
        for (int t = 0; t < nt; t++)
            free(prob_at[t]);
        free(prob_at);
    }
}

void otogen_fill_label_times(otogen_ctx *ctx)
{

    FP_TYPE pad = ctx->pad_sec;
    for (int i = 0; i < ctx->nfile; i++) {
        otogen_label *lab = ctx->labels[i];
        FP_TYPE t0 = ctx->trim[2 * i];
        FP_TYPE t1 = ctx->trim[2 * i + 1];
        FP_TYPE dur;

        dur = (FP_TYPE)ctx->observset->samples[i]->nt * ctx->hop_sec - (pad + pad);
        for (int k = 0; k < lab->nseg; k++) {
            FP_TYPE a = lab->tbegin[k] + (t0 - pad);
            FP_TYPE b = lab->tend[k] - pad;
            if (a < 0.0f)
                a = 0.0f;
            if (dur < b)
                b = dur;
            lab->tbegin[k] = a;
            lab->tend[k] = b + t0;
        }
        lab->tend[lab->nseg - 1] += t1;
        lab->tbegin[0] = 0.0f;
    }
}
