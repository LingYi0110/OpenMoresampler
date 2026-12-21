#include "otogen.h"

#include "../utils.h"

otogen_hnode *otogen_node_create(const wchar_t *key, int index)
{
    otogen_hnode *node = (otogen_hnode *)malloc(sizeof(otogen_hnode));
    node->key = wstr_dup(key);
    node->index = index;
    node->next = NULL;
    return node;
}

otogen_hnode *otogen_node_find(otogen_hnode *node, const wchar_t *key)
{
    do {
        if (wcscmp(node->key, key) == 0)
            break;
        node = node->next;
    } while (node != NULL);
    return node;
}

int otogen_chain_length(otogen_hnode *node)
{
    int n = 0;
    while (node != NULL) {
        node = node->next;
        n++;
    }
    return n;
}

void otogen_node_free(otogen_hnode *node)
{
    if (node != NULL) {
        free(node->key);
        free(node);
    }
}

void otogen_chain_free(otogen_hnode *node)
{
    if (node != NULL) {
        free(node->key);
        otogen_chain_free(node->next);
        free(node);
    }
}

static unsigned hash_wchar(const wchar_t *s, int nbucket)
{
    int n = (int)wcslen(s);
    unsigned hash = 0;
    for (int i = 0; i < n; i++)
        hash = (33 * hash) ^ s[i];
    return n > 0 ? hash % (unsigned)nbucket : 0;
}

otogen_hash *otogen_hash_create(int nbucket)
{
    otogen_hash *h = (otogen_hash *)malloc(sizeof(otogen_hash));
    h->count = 0;
    h->nbucket = nbucket;
    h->head = (otogen_hnode **)calloc(nbucket, sizeof(otogen_hnode *));
    h->tail = (otogen_hnode **)calloc(nbucket, sizeof(otogen_hnode *));
    return h;
}

void otogen_hash_insert(otogen_hash *h, const wchar_t *key, int index)
{
    unsigned b = hash_wchar(key, h->nbucket);
    otogen_hnode *node = otogen_node_create(key, index);
    if (h->head[b] != NULL) {
        h->tail[b]->next = node;
        h->tail[b] = node;
    } else {
        h->head[b] = node;
        h->tail[b] = node;
    }
    h->count++;
}

otogen_hnode *otogen_hash_find(otogen_hash *h, const wchar_t *key)
{
    unsigned b = hash_wchar(key, h->nbucket);
    otogen_hnode *node = h->head[b];
    return node ? otogen_node_find(node, key) : NULL;
}

otogen_label *otogen_label_create(size_t count)
{
    otogen_label *lab = (otogen_label *)malloc(sizeof(otogen_label));
    lab->tbegin = (FP_TYPE *)calloc(count, sizeof(FP_TYPE));
    lab->tend = (FP_TYPE *)calloc(count, sizeof(FP_TYPE));
    lab->phoneme = (wchar_t **)calloc(count, sizeof(wchar_t *));
    lab->grapheme = (wchar_t **)calloc(count, sizeof(wchar_t *));
    lab->nseg = (int)count;
    return lab;
}

void otogen_label_free(otogen_label *lab)
{
    if (lab == NULL)
        return;
    free(lab->tbegin);
    free(lab->tend);
    otogen_free_strings(lab->phoneme, lab->nseg);
    otogen_free_strings(lab->grapheme, lab->nseg);
    free(lab);
}

void otogen_hash_free(otogen_hash *h)
{
    if (h == NULL)
        return;
    for (int i = 0; i < h->nbucket; i++)
        otogen_chain_free(h->head[i]);
    free(h->head);
    free(h->tail);
    free(h);
}

otogen_hnode *otogen_split(const wchar_t *text, wchar_t sep, int limit)
{
    size_t n = 0;
    while (text[n] && text[n] != sep)
        n++;
    wchar_t *token = limit ? wstr_ndup(text, n) : wstr_dup(text);
    otogen_hnode *node = otogen_node_create(token, 0);
    free(token);
    if (limit && text[n])
        node->next = otogen_split(text + n + 1, sep, limit - 1);
    return node;
}

otogen_g2p *otogen_g2p_from_csv(const wchar_t *text)
{
    signed int n = (signed int)wcslen(text);
    int nline;
    if (n <= 0) {
        nline = 0;
    } else {
        int breaks = 0;
        signed int p = 0;
        wchar_t c = *text;
        while (1) {
            while (c != 10 && c != 13) {
                if (n <= ++p)
                    goto counted;
                c = text[p];
            }
            if (n <= p)
                break;
            while (c == 10 || c == 13) {
                if (n == ++p)
                    goto counted;
                c = text[p];
            }
            ++breaks;
        }
    counted:
        nline = breaks + 1;
    }

    otogen_g2p *g = (otogen_g2p *)malloc(sizeof(otogen_g2p));
    g->map = otogen_hash_create(nline);
    g->chains = (otogen_hnode **)malloc((size_t)nline * sizeof(otogen_hnode *));
    g->max_glen = 0;
    int line_i = 0;
    signed int i = 0;
    while (i < n) {
        signed int start = i;
        while (i < n && text[i] != 10 && text[i] != 13)
            i++;
        wchar_t *line = wstr_ndup(text + start, i - start);
        otogen_hnode *fields = otogen_split(line, L',', -1);
        otogen_hash_insert(g->map, fields->key, line_i);
        g->chains[line_i++] = fields->next;
        size_t glen = wcslen(fields->key);
        if (g->max_glen < glen)
            g->max_glen = glen;
        otogen_node_free(fields);
        free(line);
        while (i < n && (text[i] == 10 || text[i] == 13))
            i++;
    }
    return g;
}

void otogen_g2p_free(otogen_g2p *g)
{
    if (g == NULL)
        return;
    for (int i = 0; i < g->map->count; i++)
        otogen_chain_free(g->chains[i]);
    free(g->chains);
    otogen_hash_free(g->map);
    free(g);
}

otogen_label *otogen_g2p_apply(otogen_g2p *g, const wchar_t *text)
{
    int n = (int)wcslen(text);
    otogen_hnode *head = otogen_node_create(L"sil1", -1);
    otogen_hnode *cur = head;
    int pos = 0;
    while (pos < n) {
        int take = (int)g->max_glen;
        otogen_hnode *hit = NULL;

        if (n - pos < take)
            take = n - pos;
        while (take > 0) {
            wchar_t *slice = wstr_ndup(&text[pos], (size_t)take);
            hit = otogen_hash_find(g->map, slice);
            free(slice);
            if (hit != NULL)
                break;
            take--;
        }
        if (hit == NULL) {
            wchar_t *one = wstr_ndup(&text[pos], 1);
            char *mbs = wchar_to_mbs(one);
            fprintf(stderr, "Unidentified grapheme: %s (skipped)\n", mbs);
            free(mbs);
            free(one);
            pos++;
            continue;
        }
        pos += (int)wcslen(hit->key);
        cur->next = otogen_node_create(hit->key, hit->index);
        cur = cur->next;
    }
    cur->next = otogen_node_create(L"sil2", -2);

    int nseg = 0;
    for (cur = head; cur != NULL; cur = cur->next)
        nseg += cur->index < 0 ? 1 : otogen_chain_length(g->chains[cur->index]);

    otogen_label *lab = otogen_label_create(nseg);
    int out = 0;
    for (cur = head; cur != NULL; cur = cur->next) {
        if (cur->index < 0) {
            lab->phoneme[out++] = wstr_dup(cur->key);
        } else {
            otogen_hnode *ph = g->chains[cur->index];
            if (ph != NULL)
                lab->grapheme[out] = wstr_dup(cur->key);
            for (; ph != NULL; ph = ph->next)
                lab->phoneme[out++] = wstr_dup(ph->key);
        }
    }
    otogen_chain_free(head);
    return lab;
}

static void add_category(otogen_hash *category, otogen_hash *all, cJSON *it)
{
    while (it != NULL) {
        wchar_t *w = mbs_to_wchar(it->valuestring);
        otogen_hnode *node = otogen_hash_find(all, w);
        if (node == NULL) {
            fprintf(stderr, "Unidentified phoneme '%s' in phoneme dictionary.\n", it->valuestring);
            free(w);
            /* The original retries the same entry on lookup failure. */
            continue;
        }
        otogen_hash_insert(category, w, node->index);
        it = it->next;
        free(w);
    }
}

otogen_phdict *otogen_phdict_from_json(cJSON *root)
{
    cJSON *phoneme = cJSON_GetObjectItem(root, "phoneme-list");
    cJSON *cons = cJSON_GetObjectItem(root, "consonant-list");
    cJSON *vowel = cJSON_GetObjectItem(root, "vowel-list");
    cJSON *voiced = cJSON_GetObjectItem(root, "voiced-list");
    cJSON *unvoiced = cJSON_GetObjectItem(root, "unvoiced-list");
    cJSON *semi = cJSON_GetObjectItem(root, "semi-list");
    cJSON *silence = cJSON_GetObjectItem(root, "silence-list");
    if (phoneme == NULL || cons == NULL || vowel == NULL || voiced == NULL
        || unvoiced == NULL || semi == NULL || silence == NULL) {
        return NULL;
    }
    int n = cJSON_GetArraySize(phoneme);
    cJSON *it = cJSON_GetArrayItem(phoneme, 0);
    cons = cJSON_GetArrayItem(cons, 0);
    otogen_phdict *d = (otogen_phdict *)malloc(sizeof(otogen_phdict));
    d->names = (wchar_t **)malloc((size_t)n * sizeof(wchar_t *));
    d->all = otogen_hash_create(n);
    d->consonant = otogen_hash_create(n);
    d->vowel = otogen_hash_create(n);
    d->voiced = otogen_hash_create(n);
    d->unvoiced = otogen_hash_create(n);
    d->semi = otogen_hash_create(n);
    d->silence = otogen_hash_create(n);
    for (int i = 0; it != NULL; it = it->next, i++) {
        wchar_t *w = mbs_to_wchar(it->valuestring);
        otogen_hash_insert(d->all, w, i);
        d->names[i] = w;
    }
    vowel = cJSON_GetArrayItem(vowel, 0);
    voiced = cJSON_GetArrayItem(voiced, 0);
    unvoiced = cJSON_GetArrayItem(unvoiced, 0);
    semi = cJSON_GetArrayItem(semi, 0);
    silence = cJSON_GetArrayItem(silence, 0);
    add_category(d->consonant, d->all, cons);
    add_category(d->vowel, d->all, vowel);
    add_category(d->voiced, d->all, voiced);
    add_category(d->unvoiced, d->all, unvoiced);
    add_category(d->semi, d->all, semi);
    add_category(d->silence, d->all, silence);
    return d;
}

void otogen_phdict_free(otogen_phdict *d)
{
    if (d == NULL)
        return;
    otogen_free_strings(d->names, d->all->count);
    otogen_hash_free(d->consonant);
    otogen_hash_free(d->vowel);
    otogen_hash_free(d->voiced);
    otogen_hash_free(d->unvoiced);
    otogen_hash_free(d->semi);
    otogen_hash_free(d->silence);
    otogen_hash_free(d->all);
    free(d);
}

int otogen_is_consonant(otogen_phdict *d, const wchar_t *ph)
{
    return otogen_hash_find(d->consonant, ph) != NULL;
}

int otogen_is_vowel(otogen_phdict *d, const wchar_t *ph)
{
    return otogen_hash_find(d->vowel, ph) != NULL;
}

int otogen_is_voiced(otogen_phdict *d, const wchar_t *ph)
{
    return otogen_hash_find(d->voiced, ph) != NULL;
}

int otogen_is_unvoiced(otogen_phdict *d, const wchar_t *ph)
{
    return otogen_hash_find(d->unvoiced, ph) != NULL;
}

int otogen_is_semi(otogen_phdict *d, const wchar_t *ph)
{
    return otogen_hash_find(d->semi, ph) != NULL;
}

int otogen_is_silence(otogen_phdict *d, const wchar_t *ph)
{
    return otogen_hash_find(d->silence, ph) != NULL;
}

int otogen_phoneme_index(otogen_phdict *d, const wchar_t *ph)
{
    otogen_hnode *node = otogen_hash_find(d->all, ph);
    return node ? node->index : -1;
}
