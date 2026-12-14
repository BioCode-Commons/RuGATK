"""Typed JVM callbacks and exception sites for the FORMAT/AD annotation."""
from allele_fraction_abi import DESCRIPTOR, GATK, HTS
from base_quality_abi import frame, object_type, static
from code_metadata import with_metadata
from native_overlay import u2

LIKELIHOODS = GATK + "utils/genotyper/AlleleLikelihoods"
ALLELE = HTS + "Allele"
MAP = "java/util/Map"
WITH_LIKELIHOODS = ("(L" + HTS + "VariantContext;L" + HTS + "Genotype;"
                    "Ljava/util/Set;L" + LIKELIHOODS + ";)[I")


def methods(key, initial, reference_slot, guards):
    def annotate(pool, content, owner, bridge):
        src = bytearray(content[8:8 + int.from_bytes(content[4:8], "big")])
        if len(src) != 85 or (src[16], src[23], src[28]) != (0xc6, 0x99, 0xc7):
            raise ValueError("Unexpected DepthPerAlleleBySample.annotate")
        # Preserve the two Utils validations, lazy Genotype.isCalled, the
        # containsAll validation supplier, and the original virtual AD setter.
        if guards[3] != "1":
            raise ValueError("Unsupported always-reject AD eligibility")
        src[16] = {"0": 0xc6, "1": 0xc7}[guards[0]]
        src[23] = {"0": 0x99, "1": 0x9a}[guards[1]]
        src[28] = {"0": 0xc7, "1": 0xc6}[guards[2]]
        return content[:8] + src + content[8+len(src):], []

    def counts(pool, content, owner, bridge):
        def edit(src):
            if (len(src) != 213 or src[46] != 3 or src[145] != 3 or
                    src[173:184] != bytes.fromhex("0464a20023190715080460") or
                    src[204:210] != bytes.fromhex("840801a7ffd8")):
                raise ValueError("Unexpected DepthPerAlleleBySample.annotateWithLikelihoods")
            # Leave JDK collection/stream traversal, likelihoods.marginalize,
            # virtual tie breaking, isInformative, and all Map callbacks intact.
            code = bytearray(src[:173])
            code[46] = 3 + initial
            code[145] = 3 + reference_slot
            binding = ("adAlternateSlot", "(II)I")
            code += static(pool, bridge, binding)
            # Retain the Rust-produced slot for iastore, or drop the zero
            # terminator. Each iteration fetches getNAlleles, even on exit.
            code += bytes.fromhex("5999002019075f")
            code += src[184:207] + bytes.fromhex("a7ffd957") + src[210:]

            def offset(pc):
                if pc < 178:
                    return pc
                if pc < 184:
                    return pc + 2
                return pc - 1 if pc < 210 else pc

            args = [object_type(pool, k) for k in (HTS + "VariantContext", HTS + "Genotype", "java/util/Set", LIKELIHOODS)]
            table = object_type(pool, MAP)
            loop = args + [table, table, object_type(pool, LIKELIHOODS), object_type(pool, "[I")]
            int_type = b"\x01"
            maps = [
                frame(20, -1, args + [table, object_type(pool, "java/util/Iterator")]),
                frame(59, 20, args + [table]),
                frame(167, 59, loop + [int_type]),
                frame(209, 167, loop, [int_type]),
            ]
            return code, offset, maps, [binding]
        return with_metadata(pool, content, edit)

    def increment(pool, content, owner, bridge):
        def edit(src):
            if len(src) != 10 or src[4:6] != b"\x04\x60":
                raise ValueError("Unexpected DepthPerAlleleBySample count callback")
            binding = ("adCountInformative", "(I)I")
            code = src[:4] + static(pool, bridge, binding) + src[6:]
            return code, lambda pc: pc + (pc >= 6), [], [binding]
        return with_metadata(pool, content, edit)

    def keys(pool, content, owner, bridge):
        code = content[8:15]
        if len(code) != 7 or code[0] != 0x13 or code[3] != 0xb8:
            raise ValueError("Unexpected DepthPerAlleleBySample.getKeyNames")
        return content[:9] + u2(pool.string(key)) + content[11:], []

    return {
        ("annotate", DESCRIPTOR): annotate,
        ("annotateWithLikelihoods", WITH_LIKELIHOODS): counts,
        ("lambda$annotateWithLikelihoods$4", "(L" + ALLELE
         + ";Ljava/lang/Integer;)Ljava/lang/Integer;"): increment,
        ("getKeyNames", "()Ljava/util/List;"): keys,
    }
