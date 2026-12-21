#include "otogen.h"
#include "otogen_resources.inc"

#include "../external/FastLZ/fastlz.h"
#include "../logging.h"
#include "../utils.h"

static const luaL_Reg otogen_ext_regs[] = {
    {"is_consonant", otogen_lua_is_consonant},
    {"printstr", otogen_lua_printstr},
    {"readstr", otogen_lua_readstr},
    {NULL, NULL}
};

static inline wchar_t *utf8_to_wchar(const char *s)
{
    int n;
    wchar_t *d;

    if (s == NULL)
        return NULL;
    n = MultiByteToWideChar(65001, 0, s, -1, NULL, 0);
    d = (wchar_t *)calloc((size_t)n, sizeof(wchar_t));
    MultiByteToWideChar(65001, 0, s, -1, d, n);
    return d;
}

static inline char *wchar_to_utf8(const wchar_t *s)
{
    int n;
    char *d;

    if (s == NULL)
        return NULL;
    n = WideCharToMultiByte(65001, 0, s, -1, NULL, 0, NULL, NULL);
    d = (char *)malloc((size_t)n);
    WideCharToMultiByte(65001, 0, s, -1, d, n, NULL, NULL);
    return d;
}

int otogen_lua_printstr(lua_State *L)
{
    const char *s = lua_tolstring(L, 1, NULL);
    wchar_t *w = utf8_to_wchar(s);
    char *mbs = wchar_to_mbs(w);
    log_tee_printf("%s", mbs);
    free(mbs);
    free(w);
    lua_settop(L, -2);
    return 1;
}


int otogen_lua_readstr(lua_State *L)
{
    char buf[256];
    memset(buf, 0, 256);
    fgets(buf, 256, stdin);
    for (int i = 255; i > 0; i--) {
        if (buf[i] == '\r' || buf[i] == '\n' || buf[i] == '\0')
            buf[i] = '\0';
        else
            break;
    }
    wchar_t *w = mbs_to_wchar(buf);
    char *utf8 = wchar_to_utf8(w);
    lua_pushstring(L, utf8);
    free(utf8);
    free(w);
    return 1;
}

int otogen_lua_is_consonant(lua_State *L)
{
    otogen_ctx *ctx = *(otogen_ctx **)lua_touserdata(L, 1);
    const char *ph = lua_tolstring(L, 2, NULL);
    wchar_t *w = utf8_to_wchar(ph);
    int yes = otogen_is_consonant(ctx->phdict, w);
    free(w);
    lua_settop(L, -3);
    lua_pushboolean(L, yes);
    return 1;
}

static wchar_t *otogen_fastlz_to_wchar(const void *src, size_t clen, int dlen)
{
    size_t cap = (size_t)dlen + 512;
    void *buf = calloc(cap, 1);
    memcpy(buf, src, clen);
    size_t n = clen;
    int pass = 2;
    do {
        void *tmp = malloc(cap);
        n = (size_t)fastlz_decompress(buf, (int)n, tmp, (int)cap);
        memcpy(buf, tmp, n);
        free(tmp);
        pass--;
    } while (pass > 0);
    if (strlen((const char *)buf) != n)
        ((char *)buf)[n] = 0;
    int count = MultiByteToWideChar(65001, 0, (LPCCH)buf, -1, NULL, 0);
    wchar_t *wide = (wchar_t *)calloc((size_t)count, sizeof(wchar_t));
    MultiByteToWideChar(65001, 0, (LPCCH)buf, -1, wide, count);
    free(buf);
    return wide;
}

const char *otogen_luac_reader(lua_State *L, void *ud, size_t *sz)
{
    (void)L;
    (void)ud;
    static int fed;
    if (fed)
        return NULL;
    fed = 1;
#if MORESAMPLER_ARCH == 64
    *sz = otogen_luac64_size;
    return (const char *)otogen_luac64;
#else
    *sz = otogen_luac_size;
    return (const char *)otogen_luac;
#endif
}

static void push_label_table(lua_State *L, otogen_ctx *ctx, int fi)
{
    otogen_label *lab = ctx->labels[fi];
    wchar_t *base = path_basename(ctx->wav_paths[fi]);

    lua_createtable(L, 0, 0);
    if (lab != NULL) {
        for (int k = 0; k < lab->nseg; k++) {
            lua_createtable(L, 0, 0);
            lua_pushnumber(L, lab->tbegin[k]);
            lua_setfield(L, -2, "tbegin");
            lua_pushnumber(L, lab->tend[k]);
            lua_setfield(L, -2, "tend");
            char *ph = wchar_to_utf8(lab->phoneme[k]);
            lua_pushstring(L, ph ? ph : "");
            free(ph);
            lua_setfield(L, -2, "phoneme");
            if (lab->grapheme[k] != NULL) {
                char *gr = wchar_to_utf8(lab->grapheme[k]);
                lua_pushstring(L, gr);
                free(gr);
            } else {
                lua_pushnil(L);
            }
            lua_setfield(L, -2, "grapheme");
            lua_rawseti(L, -2, k + 1);
        }
    }
    char *name = wchar_to_utf8(base);
    lua_pushstring(L, name ? name : "");
    lua_setfield(L, -2, "name");
    free(name);
    free(base);
}

static void load_index_csv(otogen_ctx *ctx, const wchar_t *dir, const wchar_t *text)
{
    wchar_t *pref = path_dir_prefix(dir);
    int nline = count_lines(text);
    int n = 0;
    signed int len = (signed int)wcslen(text);
    signed int i = 0;

    ctx->wav_paths = (wchar_t **)calloc((size_t)nline, sizeof(wchar_t *));
    ctx->aliases = (wchar_t **)calloc((size_t)nline, sizeof(wchar_t *));
    while (i < len) {
        signed int start = i;
        signed int end;
        wchar_t *line;
        size_t comma = 0;

        if (text[i] == 13 || text[i] == 10)
            break;
        end = i;
        while (end < len && text[end] != 10 && text[end] != 13)
            end++;
        line = wstr_ndup(&text[start], (size_t)(end - start));
        while (comma < (size_t)(end - start) && line[comma] != L',')
            comma++;
        if (comma >= (size_t)(end - start)) {
            free(line);
            break;
        }
        {
            wchar_t *fn = wstr_ndup(line, comma);
            ctx->wav_paths[n] = wstr_concat(pref, fn);
            ctx->aliases[n] = wstr_dup(line + comma + 1);
            free(fn);
            n++;
        }
        free(line);
        i = end;
        while (i < len && (text[i] == 10 || text[i] == 13))
            i++;
        if (i >= len)
            break;
    }
    ctx->nfile = n;
    free(pref);
}

static int greedy_unmatched(otogen_g2p *g, const wchar_t *alias)
{
    signed int n = (signed int)wcslen(alias);
    int pos = 0;

    while (pos < n) {
        int take = (int)g->max_glen;
        int found = 0;
        if (n - pos < take)
            take = n - pos;
        while (take > 0) {
            wchar_t *s = wstr_ndup(&alias[pos], (size_t)take);
            otogen_hnode *h = otogen_hash_find(g->map, s);
            free(s);
            if (h != NULL) {
                pos += (int)wcslen(h->key);
                found = 1;
                break;
            }
            take--;
        }
        if (!found)
            return 1;
    }
    return 0;
}

static inline void pool_vowel_gmms(otogen_ctx *ctx)
{
    lrh_model *model = ctx->model;
    int nstream = model->nstream;
    int nstate = ctx->nstate;
    int ngmm;
    lrh_gmm_stat **gmm_stats;
    lrh_duration_stat **dur_stats;

    ngmm = model->streams[0]->ngmm;
    gmm_stats = (lrh_gmm_stat **)malloc((size_t)nstream * sizeof(lrh_gmm_stat *));
    dur_stats = (lrh_duration_stat **)malloc((size_t)nstate * sizeof(lrh_duration_stat *));
    for (int s = 0; s < nstream; s++)
        gmm_stats[s] = lrh_gmm_stat_from_gmm(model->streams[s]->gmms[0]);
    for (int i = 0; i < nstate; i++)
        dur_stats[i] = lrh_duration_stat_from_duration(model->durations[0]);

    if (ngmm > 0) {
        for (int s = 0; s < nstream; s++) {
            lrh_stream *stm = model->streams[s];
            for (int i = 0; i < ngmm; i++) {
                int ph = i / nstate;
                int stt = i % nstate;
                wchar_t *name = ctx->phdict->names[ph];
                lrh_duration_stat *ds;
                lrh_gmm_stat *gs;
                lrh_gmm *gmm;
                int ndim;

                if (otogen_is_silence(ctx->phdict, name)
                    || otogen_is_consonant(ctx->phdict, name))
                    continue;
                ds = dur_stats[stt];
                ds->ocpsum += 1.0f;
                ds->valsum += model->durations[i]->mean;
                ds->sqrsum += model->durations[i]->var;
                gs = gmm_stats[s];
                gs->ocpsum += 1.0f;
                gs->weightsum[0] += 1.0f;
                ndim = gs->ndim;
                if (ndim <= 0)
                    continue;
                gmm = stm->gmms[i];
                for (int k = 0; k < ndim; k++) {
                    gs->valsum[k] += gmm->mean[k];
                    gs->sqrsum[k] += gmm->var[k];
                }
            }
        }
    }

    for (int s = 0; s < nstream; s++) {
        lrh_gmm_stat *gs = gmm_stats[s];
        int ndim = gs->ndim;
        if (ndim <= 0)
            continue;
        for (int k = 0; k < ndim; k++) {
            gs->valsum[k] /= gs->ocpsum;
            gs->sqrsum[k] /= gs->ocpsum;
        }
    }
    for (int i = 0; i < nstate; i++) {
        lrh_duration_stat *ds = dur_stats[i];
        ds->valsum /= ds->ocpsum;
        ds->sqrsum = 1.0f;
    }

    if (ngmm > 0) {
        for (int s = 0; s < nstream; s++) {
            lrh_stream *stm = model->streams[s];
            lrh_gmm_stat *gs = gmm_stats[s];
            int ndim = gs->ndim;
            for (int i = 0; i < ngmm; i++) {
                int ph = i / nstate;
                wchar_t *name = ctx->phdict->names[ph];
                lrh_gmm *gmm;

                if (otogen_is_silence(ctx->phdict, name)
                    || otogen_is_consonant(ctx->phdict, name))
                    continue;
                if (ndim <= 0)
                    continue;
                gmm = stm->gmms[i];
                for (int k = 0; k < ndim; k++) {
                    gmm->mean[k] = gs->valsum[k];
                    gmm->var[k] = gs->sqrsum[k];
                }
            }
        }
    }

    for (int s = 0; s < model->nstream; s++)
        lrh_delete_gmm_stat(gmm_stats[s]);
    for (int i = 0; i < nstate; i++)
        lrh_delete_duration_stat(dur_stats[i]);
    free(gmm_stats);
    free(dur_stats);
}

int main_oto_generation(int argc, char **argv)
{
    (void)argc;
    int rc = 1;
    otogen_ctx *ctx = NULL;
    wchar_t *hiragana = NULL, *romaji = NULL, *english = NULL;
    wchar_t *src_dir = NULL;
    wchar_t *oto_path = NULL;
    lua_State *L = luaL_newstate();
    luaL_openlibs(L);
    luaL_checkversion(L);
    lua_createtable(L, 0, 3);
    luaL_setfuncs(L, otogen_ext_regs, 0);
    lua_setglobal(L, "ext");

    int err = lua_load(L, otogen_luac_reader, NULL, "lmain", "binary");
    if (err != 0)
        goto interp_fail;
    err = lua_pcall(L, 0, 0, 0);
    if (err != 0) {
        lua_settop(L, -2);
        goto interp_fail;
    }

    log_tee_printf("=== Moresampler oto.ini Generation Mode ===\n");
    src_dir = mbs_to_wchar(argv[1]);
    {
        wchar_t *pref = path_dir_prefix(src_dir);
        oto_path = wstr_concat(pref, L"oto.ini");
        free(pref);
    }

    hiragana = otogen_fastlz_to_wchar(g2p_hiragana_flz, g2p_hiragana_flz_size, g2p_hiragana_dlen);
    romaji = otogen_fastlz_to_wchar(g2p_romaji_flz, g2p_romaji_flz_size, g2p_romaji_dlen);
    english = otogen_fastlz_to_wchar(g2p_english_flz, g2p_english_flz_size, g2p_english_dlen);
    ctx = otogen_ctx_create();

    log_tee_printf("1) Japanese (hiragana/katakana)\n2) Japanese (romaji)\n3) English (arpasing)\n");
    log_tee_printf("Please select the input format: ");
    char buf[256];
    fgets(buf, sizeof(buf), stdin);
    const char *lang;
    const char *variant;
    if (buf[0] == '1') {
        ctx->g2p = otogen_g2p_from_csv(hiragana);
        otogen_load_phdict(ctx, k_phoneme_jp_json);
        variant = "hiragana";
        lang = "japanese";
    } else if (buf[0] == '2') {
        ctx->g2p = otogen_g2p_from_csv(romaji);
        otogen_load_phdict(ctx, k_phoneme_jp_json);
        variant = "romaji";
        lang = "japanese";
    } else {
        ctx->g2p = otogen_g2p_from_csv(english);
        otogen_load_phdict(ctx, k_phoneme_en_json);
        ctx->refine_sec = 0.07f;
        variant = "arpasing";
        lang = "english";
    }
    log_tee_printf("Dictionary loaded. Language: %s, variant: %s\n", lang, variant);

    lua_getglobal(L, "config");
    lua_createtable(L, 0, 0);
    lua_pushstring(L, lang);
    lua_setfield(L, -2, "language");
    lua_pushstring(L, variant);
    lua_setfield(L, -2, "variant");
    lua_setfield(L, -2, "format");

    wchar_t *idx_dir = path_dir_prefix(src_dir);
    wchar_t *idx_path = wstr_concat(idx_dir, L"index.csv");
    wchar_t *idx_text = read_file_acp(idx_path);
    free(idx_path);
    free(idx_dir);
    if (idx_text == NULL) {
        if (otogen_scan_wavs(ctx, src_dir) == 0) {
            log_tee_printf("Error: can't access directory.\n");
            goto wait_fail;
        }
        log_tee_printf("%d .wav files detected.\n", ctx->nfile);
        if (ctx->nfile <= 14) {
            log_tee_printf("Insufficient data to initialize training. At least 15 .wav files are required.\n");
            goto wait_fail;
        }
        if (otogen_aliases_from_wavs(ctx) == 0)
            goto wait_fail;
    } else {
        load_index_csv(ctx, src_dir, idx_text);
        free(idx_text);
    }

    {
        wchar_t *oto_w = read_file_acp(oto_path);
        if (oto_w != NULL) {
            char *utf8 = wchar_to_utf8(oto_w);
            lua_getglobal(L, "config");
            lua_pushstring(L, utf8);
            lua_setfield(L, -2, "in_oto");
            lua_settop(L, -2);
            free(utf8);
            free(oto_w);
        }
    }
    lua_getglobal(L, "lconfig");
    err = lua_pcall(L, 0, 0, 0);
    if (err != 0) {
        lua_settop(L, -2);
        log_tee_printf("Error: failed to configure oto generation (error code = %d).\n", err);
        goto bug_fail;
    }

    log_tee_printf("Enter a suffix to be inserted after all entries (or leave it blank): ");
    fgets(buf, 256, stdin);
    {
        wchar_t *suf = mbs_to_wchar(buf);
        signed int sl = (signed int)wcslen(suf);
        if (sl > 0) {
            suf[sl - 1] = 0;
            if (sl != 1) {
                char *utf8 = wchar_to_utf8(suf);
                lua_getglobal(L, "config");
                lua_pushstring(L, utf8);
                lua_setfield(L, -2, "suffix");
                lua_settop(L, -2);
                free(utf8);
                for (int i = 0; i < ctx->nfile; i++) {
                    const wchar_t *al = ctx->aliases[i];
                    signed int aln = (signed int)wcslen(al);
                    if (sl - 1 < aln && wcscmp(&al[aln - (sl - 1)], suf) == 0)
                        ctx->aliases[i][aln - (sl - 1)] = 0;
                }
            }
        }
        free(suf);
    }

    log_tee_printf("Listing files containing unidentified characters:\n");
    {
        int bad = 0;
        for (int i = 0; i < ctx->nfile; i++) {
            wchar_t *base = path_basename(ctx->wav_paths[i]);
            if (greedy_unmatched(ctx->g2p, ctx->aliases[i])) {
                char *m = wchar_to_mbs(base);
                log_tee_printf("%s\n", m);
                free(m);
                bad++;
            }
            free(base);
        }
        log_tee_printf("(%d files in total)\n", bad);
        if (bad != 0)
            log_tee_printf("Removing these files may improve estimation accuracy.\n");
    }

    log_tee_printf("Loading and analyzing audio...\n");
    if (otogen_analyze_audio(ctx) == 0)
        goto wait_fail;
    if (ctx->observset == NULL)
        goto wait_fail;

    log_tee_printf("Initializing segmentation...\n");
    otogen_init_segmentation(ctx);
    if (ctx->segset == NULL)
        goto wait_fail;

    log_tee_printf("Initializing model...\n");
    otogen_init_model(ctx, 0);
    otogen_load_boundary_model(ctx);
    if (ctx->model == NULL)
        goto wait_fail;

    lrh_duration_vfloor = 30.0f;
    lrh_output_vfloor = 0.5f;
    ctx->model->streams[1]->weight = 0.5f;

    log_tee_printf("Training (1st stage)...\n");
    {
        int it = 0;
        FP_TYPE prev = 0.0f;

        for (;;) {
            ++it;
            printf("Iteration %d/%d: ", it, 5);
            fflush(stdout);
            lrh_model_stat *st = lrh_model_stat_from_model(ctx->model);
            FP_TYPE sum = 0.0f;
            if (ctx->nfile > 0) {
                for (int fi = 0; fi < ctx->nfile; fi++) {
                    lrh_observ *ob = ctx->observset->samples[fi];
                    lrh_seg *seg = ctx->segset->samples[fi];

                    seg->time[seg->nseg - 1] = ob->nt;
                    lrh_inference_duration_extra = ctx->duration_extra[fi];
                    FP_TYPE ll = lrh_estimate_geometric(st, ctx->model, ob, seg);
                    if (ll < -1000000000.0)
                        fprintf(stderr,
                            "Warning: unsuccessful inference on sample %d/%d.\n",
                            fi + 1, ctx->nfile);
                    sum += ll;
                }
            }
            FP_TYPE mean = sum / (FP_TYPE)ctx->nfile;
            printf("Mean log likelihood = %f\n", (double)mean);
            lrh_model_update(ctx->model, st, 1);
            pool_vowel_gmms(ctx);
            lrh_delete_model_stat(st);
            if ((unsigned)(it - 1) > 1 && prev + 1.0 >= (double)mean) {
                printf("Convergence reached at iteration %d.\n", it);
                break;
            }
            prev = mean;
            if (it == 5)
                break;
        }
    }

    log_tee_printf("Training (2st stage)...\n");
    otogen_train(ctx, 7, 1);

    log_tee_printf("Editing model...\n");
    otogen_limit_consonant_durations(ctx);

    lrh_duration_vfloor = 1.0f;
    lrh_output_vfloor = 0.01f;
    puts("Training (3rd stage)...");
    otogen_train(ctx, 6, 1);
    puts("Aligning...");
    otogen_align(ctx, 0);
    puts("Refining alignment...");
    otogen_refine_alignment(ctx, 1);
    otogen_fill_label_times(ctx);

    log_tee_printf("Generating oto.ini...\n");
    lua_getglobal(L, "lmain");
    lua_createtable(L, 0, 0);
    lua_createtable(L, 0, 0);
    lua_pushstring(L, lang);
    lua_setfield(L, -2, "language");
    lua_pushstring(L, variant);
    lua_setfield(L, -2, "variant");
    lua_setfield(L, -2, "format");
    lua_createtable(L, 0, 0);
    for (int i = 0; i < ctx->nfile; i++) {
        push_label_table(L, ctx, i);
        lua_rawseti(L, -2, i + 1);
    }
    lua_setfield(L, -2, "label_list");
    {
        otogen_ctx **box = (otogen_ctx **)lua_newuserdata(L, sizeof(otogen_ctx *));
        *box = ctx;
    }
    lua_setfield(L, -2, "ptr");
    err = lua_pcall(L, 1, 1, 0);
    if (err != 0) {
        lua_settop(L, -2);
        log_tee_printf("Error: failed to generate oto (error code = %d).\n", err);
        goto bug_fail;
    }

    const char *result = lua_tolstring(L, -1, NULL);
    wchar_t *result_w = utf8_to_wchar(result);
    FILE *out = _wfopen(oto_path, L"w");
    if (out == NULL) {
        free(result_w);
        log_tee_printf("Error: can't write oto.ini.\n");
        goto wait_fail;
    }
    log_tee_printf("Saving...\n");
    char *result_mbs = wchar_to_mbs(result_w);
    fputs(result_mbs, out);
    fclose(out);
    free(result_mbs);
    free(result_w);
    system("pause");
    rc = 0;
    goto cleanup;

interp_fail:
    log_tee_printf("Error: failed to initialize interpreter (error code = %d).\n", err);
bug_fail:
    log_tee_printf("It's likely that you ran into a bug. Please send a bug report to the author <k.hua.kanru [at] ieee.org>\n");
    log_tee_printf("Oto generation terminated.\n");
    goto cleanup;
wait_fail:
    getchar();
cleanup:
    free(src_dir);
    free(oto_path);
    if (ctx != NULL)
        otogen_ctx_free(ctx);
    free(hiragana);
    free(romaji);
    free(english);
    lua_close(L);
    return rc;
}
