"""Connect ExcessHet to the release compiler's stream predicate and JVM type checks."""
from native_overlay import attr, u2, u4
from code_metadata import with_metadata

VARIANT = "Lhtsjdk/variant/variantcontext/VariantContext;"
GENOTYPES = "Lhtsjdk/variant/variantcontext/GenotypesContext;"
COUNTS = "Lorg/broadinstitute/hellbender/utils/GenotypeCounts;"
PAIR = "Lorg/apache/commons/lang3/tuple/Pair;"


def genotype_stream(round_counts):
    def install(pool, content, owner, bridge):
        def change(body):
            if (len(body)!=34 or body[:3]!=bytes.fromhex("2a2b04") or body[26]!=0x88
                    or round_counts not in (0,1)):
                raise ValueError("Unexpected pinned ExcessHet genotype stream")
            method=("excessSampleCount","(J)I")
            # The release method reference still invokes GenotypeUtils on the
            # real custom stream. Narrow the resulting long in Rust.
            code=body[:2]+bytes([3+round_counts])+body[3:26]+b"\xb8"+u2(pool.method(bridge,*method))+body[27:]
            return code, lambda pc: pc+2*(pc>=27), [], [method]
        return with_metadata(pool,content,change)
    return install


def count_access(pool, content, owner, bridge):
    from base_quality_abi import frame, object_type
    def change(body):
        if len(body)!=77 or bytes(body[i] for i in (4,10,16,33,59,61))!=bytes.fromhex("8e8e8e986b63"):
            raise ValueError("Unexpected pinned ExcessHet count/score method")
        count=("excessGenotypeCount","(D)I")
        limit=("excessUseLimit","(D)Z")
        phred=("excessPhred","(D)D")
        call=lambda binding: b"\xb8"+u2(pool.method(bridge,*binding))
        # Call Java exactTest with its own frame, then apply Rust's threshold.
        # Read PHRED_SCALED_MIN_P_VALUE only if that branch is reached.
        code=(body[:4]+call(count)+body[5:10]+call(count)+body[11:16]+call(count)+
              body[17:30]+call(limit)+bytes.fromhex("00990011")+body[37:51]+
              body[54:59]+call(phred)+bytes(3)+body[62:])
        def offset(pc):
            return pc+2*sum(pc>=bound for bound in (5,11,17))
        locals_=[object_type(pool,"org/broadinstitute/hellbender/utils/GenotypeCounts"),
                 b"\x01",b"\x01",b"\x01",b"\x01",b"\x03"]
        return code,offset,[frame(offset(51),-1,locals_)],[count,limit,phred]
    return with_metadata(pool,content,change)


def typed_keys(key):
    def install(pool, content, owner, bridge):
        source = content[8:8 + int.from_bytes(content[4:8], "big")]
        if len(source) != 7 or source[0] != 0x13 or source[3] != 0xb8:
            raise ValueError("Unexpected ExcessHet.getKeyNames")
        code = b"\x13" + u2(pool.string(key)) + source[3:]
        return content[:8] + code + content[15:], []
    return install


def typed_annotate(guards, pattern):
    from base_quality_abi import frame, object_type

    def install(pool, content, owner, bridge):
        def change(original):
            src = bytearray(original)
            if len(src) != 109 or src[65:71].hex() != "150604a20007" or src[88] != 0x12:
                raise ValueError("Unexpected ExcessHet.annotate")

            absent, empty, variant = guards
            boolean = {"0 1": 0x9a, "1 0": 0x99}
            src[9] = {"1 0": 0xc6, "0 1": 0xc7}[absent]
            src[17], src[24] = boolean[empty], boolean[variant]
            target = ("excessHasSamples", "(I)Z")
            # Both typed Pair getters and their unboxing precede Rust's
            # threshold, just as in the original method, even on rejection.
            code = (src[:67] + b"\xb8" + u2(pool.method(bridge, *target))
                    + bytes.fromhex("9a0007") + src[71:88] + b"\x13"
                    + u2(pool.string(pattern)) + src[90:])

            def offset(pc):
                return pc + 2 * (pc >= 71) + (pc >= 90)

            prefix = "org/broadinstitute/hellbender/"
            loc = [object_type(pool, name) for name in (
                owner, prefix + "engine/ReferenceContext", "htsjdk/variant/variantcontext/VariantContext",
                prefix + "utils/genotyper/AlleleLikelihoods", "htsjdk/variant/variantcontext/GenotypesContext")]
            extended = loc + [object_type(pool, "org/apache/commons/lang3/tuple/Pair"), b"\x01", b"\x03"]
            maps = [frame(27, -1, loc), frame(31, 27, loc), frame(offset(75), 31, extended)]
            return code, offset, maps, [target]

        return with_metadata(pool, content, change)
    return install


def exact(pool, content, owner, bridge):
    source=content[8:8+int.from_bytes(content[4:8],"big")]
    if len(source)!=427 or source[420:427].hex()!="b800fdb80100af":
        raise ValueError("Unexpected release exactTest min/max call sites")
    method=("excessExact","(III)D")
    # Use the same JDK min/max methods for NaN and signed-zero handling.
    # Rust still owns validation, midpoint, both tails and checked allocation.
    code=bytes.fromhex("0e0f1a1b1c")+b"\xb8"+u2(pool.method(bridge,*method))+source[420:427]
    lines=attr(pool.utf("LineNumberTable"),u2(2)+u2(0)+u2(138)+u2(8)+u2(212))
    return u2(7)+u2(3)+u4(len(code))+code+u2(0)+u2(1)+lines,[method]
