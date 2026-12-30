/* Rename the seven plain C entry points; no JNI translation unit is built. */
#define bwa_idx_build rugatk_bwa_index_build
#define mem_opt_init rugatk_bwa_options_init
#define jnibwa_createIndexFile rugatk_bwa_image_create
#define jnibwa_openIndex rugatk_bwa_image_open
#define jnibwa_destroyIndex rugatk_bwa_image_close
#define jnibwa_getRefContigNames rugatk_bwa_contig_names
#define jnibwa_createAlignments rugatk_bwa_align
