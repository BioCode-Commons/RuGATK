//! Formats supported by HtsgetReader, in GATK declaration order.

super::htsget_class::htsget_enum!(HtsgetFormat {
    BAM,
    CRAM,
    VCF,
    BCF
});
