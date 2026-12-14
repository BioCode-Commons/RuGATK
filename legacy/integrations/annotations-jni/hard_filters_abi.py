"""Retain original HTSJDK attribute access, JVM unboxing and exception locations."""
from native_overlay import Reader, attr, u2, u4

VC = "Lhtsjdk/variant/variantcontext/VariantContext;"
ENGINE = "Lorg/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2FilteringEngine;"


def original_code(content, expected_length):
    reader = Reader(content)
    reader.take(4)
    code = reader.take(reader.u4())
    if len(code) != expected_length or reader.u2():
        raise ValueError("Unexpected pinned hard-filter bytecode")
    return code


def result(pool, owner, bridge, binding, prefix, stack, lines, locals_, frames=b""):
    body = prefix + bytes([0xb8]) + u2(pool.method(bridge, *binding)) + bytes([0xac])
    params = [(0, 0, "this", "L" + owner + ";"), (0, 1, "vc", VC), (0, 2, "filteringEngine", ENGINE)]
    variables = params + locals_
    line_info = u2(len(lines)) + b"".join(u2(pc) + u2(line) for pc, line in lines)
    scopes = u2(len(variables)) + b"".join(u2(start) + u2(len(body) - start)
             + u2(pool.utf(name)) + u2(pool.utf(desc)) + u2(slot) for start, slot, name, desc in variables)
    attributes = attr(pool.utf("LineNumberTable"), line_info) + attr(pool.utf("LocalVariableTable"), scopes)
    if frames:
        attributes += attr(pool.utf("StackMapTable"), frames)
    slots = max(slot + (2 if desc in ("D", "J") else 1) for _, slot, _, desc in variables)
    return (u2(stack) + u2(slots) + u4(len(body)) + body + u2(0)
            + u2(3 if frames else 2) + attributes), [binding]


def fragment_length(pool, content, owner, bridge):
    code = original_code(content, 53)
    if code[34:39] != bytes.fromhex("64 b8 0034 87"):
        raise ValueError("Unexpected MFRL integer difference")
    # Both List.get/intValue calls execute in the original order before the limit is read.
    return result(pool, owner, bridge, ("fragmentLengthArtifact", "(IID)Z"), code[:34] + code[39:43],
                  4, [(0, 22), (8, 24)], [(8, 3, "fragmentLengthByAllele", "Ljava/util/List;")])


def clustered_events(pool, content, owner, bridge):
    code = original_code(content, 63)
    if code[41:48] != bytes.fromhex("2a b4 0016 a3 000c"):
        raise ValueError("Unexpected ECNTH comparison")
    # The original stream and OptionalInt.getAsInt also retain their empty-list exception.
    return result(pool, owner, bridge, ("clusteredEventsArtifact", "(IIII)Z"), code[:45] + code[48:54],
                  4, [(0, 23), (8, 24), (17, 25)],
                  [(8, 3, "haplotypeEventCounts", "Ljava/util/List;"), (17, 4, "regionEventCounts", "I")])


def multiallelic(pool, content, owner, bridge):
    code = original_code(content, 43)
    if code[5:14] != bytes.fromhex("2d b8 002f ba 0040 0000") or code[24:34] != bytes.fromhex("37 04 16 04 2a b4 0017 85 94"):
        raise ValueError("Unexpected pinned tumor LOD stream or allele count")
    # The JDK stream links the original lambda at its original invokedynamic site.
    return result(pool, owner, bridge, ("multiallelicArtifact", "(JI)Z"), code[:32], 3,
                  [(0, 23), (5, 24), (14, 25), (19, 26), (26, 28)],
                  [(5, 3, "tumorLods", "[D"), (26, 4, "numPassingAltAlleles", "J")])


def multiallelic_lod(pool, content, owner, bridge):
    original = original_code(content, 14)
    if original != bytes.fromhex("26 14 000f 97 9e 0007 04 a7 0004 03 ac"):
        raise ValueError("Unexpected pinned multiallelic LOD predicate")
    binding = ("multiallelicLodPasses", "(D)Z")
    body = b"\x26\xb8" + u2(pool.method(bridge, *binding)) + b"\xac"
    line = attr(pool.utf("LineNumberTable"), u2(1) + u2(0) + u2(25))
    local = attr(pool.utf("LocalVariableTable"), u2(1) + u2(0) + u2(len(body))
                 + u2(pool.utf("lod")) + u2(pool.utf("D")) + u2(0))
    return (u2(2) + u2(2) + u4(len(body)) + body + u2(0) + u2(2) + line + local), [binding]


def targets(package):
    signature = ("isArtifact", "(" + VC + ENGINE + ")Z")
    return {
        package + "FragmentLengthFilter": {signature: fragment_length},
        package + "ClusteredEventsFilter": {signature: clustered_events},
        package + "MultiallelicFilter": {
            signature: multiallelic,
            ("lambda$isArtifact$0", "(D)Z"): multiallelic_lod,
        },
    }
