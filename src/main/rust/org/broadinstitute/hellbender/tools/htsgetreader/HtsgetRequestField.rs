//! HtsgetRequestBuilder serializes its EnumSet in declaration order.

super::htsget_class::htsget_enum!(HtsgetRequestField {
    QNAME,
    FLAG,
    RNAME,
    POS,
    MAPQ,
    CIGAR,
    RNEXT,
    PNEXT,
    TLEN,
    SEQ,
    QUAL,
});
