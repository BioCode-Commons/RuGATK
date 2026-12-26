//! Integer quality-to-error-probability cache for RecalDatum.
#![allow(non_snake_case)]
pub(crate) const MAX_REASONABLE_Q_SCORE: usize = 60;
// The posterior visits 0..=60, the SAM quantization histogram 0..=93.
// To regenerate on the target JVM (Temurin 17.0.21.1+2, x86_64), for
// q = 0..QualityUtils.MAX_SAM_QUAL_SCORE inclusive, take the raw bits
// of QualityUtils.qualToErrorProb((double)q) = Math.pow(10.0, q / -10.0).
// This avoids dependence on the platform C library's pow rounding.
pub(crate) const ERROR_PROB: [f64; 94] = [
    f64::from_bits(0x3ff0000000000000), // Q0
    f64::from_bits(0x3fe96b230bcdc434), // Q1
    f64::from_bits(0x3fe430cd74f6d478), // Q2
    f64::from_bits(0x3fe009b9cf334252), // Q3
    f64::from_bits(0x3fd97a967f7524b2), // Q4
    f64::from_bits(0x3fd43d136248490f), // Q5
    f64::from_bits(0x3fd0137987dd704c), // Q6
    f64::from_bits(0x3fc98a13577c93c0), // Q7
    f64::from_bits(0x3fc44960c576b375), // Q8
    f64::from_bits(0x3fc01d3f2d9684d0), // Q9
    f64::from_bits(0x3fb999999999999a), // Q10
    f64::from_bits(0x3fb455b5a30b035c), // Q11
    f64::from_bits(0x3fb0270ac3f8a9fa), // Q12
    f64::from_bits(0x3fa9a9294b8536e9), // Q13
    f64::from_bits(0x3fa46211ff90ea2a), // Q14
    f64::from_bits(0x3fa030dc4ea03a72), // Q15
    f64::from_bits(0x3f99b8c272fbe6de), // Q16
    f64::from_bits(0x3f946e75df96dc9a), // Q17
    f64::from_bits(0x3f903ab3d12bc2c4), // Q18
    f64::from_bits(0x3f89c86515bda14e), // Q19
    f64::from_bits(0x3f847ae147ae147b), // Q20
    f64::from_bits(0x3f8044914f3c02b0), // Q21
    f64::from_bits(0x3f79d811398ddcc0), // Q22
    f64::from_bits(0x3f7487543c6a9257), // Q23
    f64::from_bits(0x3f704e74cc73ee88), // Q24
    f64::from_bits(0x3f69e7c6e43390b7), // Q25
    f64::from_bits(0x3f6493cec2631f18), // Q26
    f64::from_bits(0x3f60585e4c78b079), // Q27
    f64::from_bits(0x3f59f7861b7937a3), // Q28
    f64::from_bits(0x3f54a050de314dd8), // Q29
    f64::from_bits(0x3f50624dd2f1a9fc), // Q30
    f64::from_bits(0x3f4a074ee52cd119), // Q31
    f64::from_bits(0x3f44acda94717d66), // Q32
    f64::from_bits(0x3f406c4363887513), // Q33
    f64::from_bits(0x3f3a1721471fe40d), // Q34
    f64::from_bits(0x3f34b96be9c2da2c), // Q35
    f64::from_bits(0x3f30763f01e8e5ad), // Q36
    f64::from_bits(0x3f2a26fd472780c1), // Q37
    f64::from_bits(0x3f24c604e2c75fb6), // Q38
    f64::from_bits(0x3f208040b1c10b13), // Q39
    f64::from_bits(0x3f1a36e2eb1c432d), // Q40
    f64::from_bits(0x3f14d2a58423da81), // Q41
    f64::from_bits(0x3f108a4876c1311e), // Q42
    f64::from_bits(0x3f0a46d238da54eb), // Q43
    f64::from_bits(0x3f04df4dd27fe99e), // Q44
    f64::from_bits(0x3f009456549be1bd), // Q45
    f64::from_bits(0x3efa56cb36416f83), // Q46
    f64::from_bits(0x3ef4ebfdd286009a), // Q47
    f64::from_bits(0x3ef09e6a4f05e62b), // Q48
    f64::from_bits(0x3eea66cde934de7d), // Q49
    f64::from_bits(0x3ee4f8b588e368f1), // Q50
    f64::from_bits(0x3ee0a88469b64867), // Q51
    f64::from_bits(0x3eda76da579b81ca), // Q52
    f64::from_bits(0x3ed50574fa4843ef), // Q53
    f64::from_bits(0x3ed0b2a4a866547e), // Q54
    f64::from_bits(0x3eca86f0875fcf94), // Q55
    f64::from_bits(0x3ec5123c2b678c69), // Q56
    f64::from_bits(0x3ec0bccb0ed19a15), // Q57
    f64::from_bits(0x3eba97107e6fd6ab), // Q58
    f64::from_bits(0x3eb51f0b20f71864), // Q59
    f64::from_bits(0x3eb0c6f7a0b5ed8d), // Q60
    f64::from_bits(0x3eaaa73a42bd40a5), // Q61
    f64::from_bits(0x3ea52be1dfaf9b08), // Q62
    f64::from_bits(0x3ea0d12a61d3698c), // Q63
    f64::from_bits(0x3e9ab76dda3d53fd), // Q64
    f64::from_bits(0x3e9538c06c4ca610), // Q65
    f64::from_bits(0x3e90db6355ec7054), // Q66
    f64::from_bits(0x3e8ac7ab4ae8f688), // Q67
    f64::from_bits(0x3e8545a6cb8cabbc), // Q68
    f64::from_bits(0x3e80e5a280c5ad1d), // Q69
    f64::from_bits(0x3e7ad7f29abcaf48), // Q70
    f64::from_bits(0x3e75529502310084), // Q71
    f64::from_bits(0x3e70efe7e62615a0), // Q72
    f64::from_bits(0x3e6ae843cfb8a8e0), // Q73
    f64::from_bits(0x3e655f8b14fddcca), // Q74
    f64::from_bits(0x3e60fa3389d6eb40), // Q75
    f64::from_bits(0x3e5af89eefe0b3b9), // Q76
    f64::from_bits(0x3e556c8908ba5ed3), // Q77
    f64::from_bits(0x3e5104856fa3bc97), // Q78
    f64::from_bits(0x3e4b0904013c482e), // Q79
    f64::from_bits(0x3e45798ee2308c3a), // Q80
    f64::from_bits(0x3e410edd9b5a66d0), // Q81
    f64::from_bits(0x3e3b197309d68910), // Q82
    f64::from_bits(0x3e35869ca62d53da), // Q83
    f64::from_bits(0x3e31193c10cb1708), // Q84
    f64::from_bits(0x3e2b29ec0fbe4534), // Q85
    f64::from_bits(0x3e2593b259808fc7), // Q86
    f64::from_bits(0x3e2123a0d3c84be6), // Q87
    f64::from_bits(0x3e1b3a6f1905fa7b), // Q88
    f64::from_bits(0x3e15a0d000fd068c), // Q89
    f64::from_bits(0x3e112e0be826d695), // Q90
    f64::from_bits(0x3e0b4afc2bc3d7b3), // Q91
    f64::from_bits(0x3e05adf5a1786da6), // Q92
    f64::from_bits(0x3e01387d51bddcae), // Q93
];
