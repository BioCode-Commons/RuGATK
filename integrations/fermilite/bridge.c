/* Borrow the input only for this call. FermiLite takes ownership of the copies. */
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include "native/fml.h"

typedef struct {
    const unsigned char *bases, *qualities;
    int32_t length;
} input_read;

int rugatk_fml_assemble(const input_read *input, int count, int pop,
                        fml_utg_t **out, int *size) {
    *size = 0;
    *out = NULL;
    if (count <= 0) return 0;
    bseq1_t *reads = calloc((size_t)count, sizeof(*reads));
    if (!reads) return -1;
    for (int i = 0; i < count; ++i) {
        int len = input[i].length;
        if (len <= 0) goto fail;
        reads[i].l_seq = len;
        reads[i].seq = malloc((size_t)len + 1);
        reads[i].qual = malloc((size_t)len + 1);
        if (!reads[i].seq || !reads[i].qual) goto fail;
        memcpy(reads[i].seq, input[i].bases, len);
        memcpy(reads[i].qual, input[i].qualities, len);
        reads[i].seq[len] = reads[i].qual[len] = 0;
    }
    fml_opt_t opt;
    fml_opt_init(&opt);
    if (pop) opt.mag_opt.flag = MAG_F_AGGRESSIVE | MAG_F_POPOPEN;
    *out = fml_assemble(&opt, count, reads, size);
    return 0;
fail:
    for (int i = 0; i < count; ++i) {
        free(reads[i].seq);
        free(reads[i].qual);
    }
    free(reads);
    return -1;
}

/* Decode bit fields in C to avoid making the Rust side compiler dependent. */
void rugatk_fml_link(const fml_ovlp_t *edges, size_t i, int32_t *fields) {
    fields[0] = edges[i].id;
    fields[1] = edges[i].len;
    fields[2] = !edges[i].from;
    fields[3] = edges[i].to;
}
