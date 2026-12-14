"""Bind filtering decisions in the pinned classes, at their original call sites."""
from filtering_output_stats_abi import straight
from native_overlay import attr, u2, u4

VC = "Lhtsjdk/variant/variantcontext/VariantContext;"
GENOTYPE = "Lhtsjdk/variant/variantcontext/Genotype;"
ENTRY = "Ljava/util/Map$Entry;"


def code(content, size):
    if int.from_bytes(content[4:8], "big") != size:
        raise ValueError("Unexpected method in the pinned GATK release")
    return content[8:8 + size]


def invoke(pool, owner, method):
    return b"\xb8" + u2(pool.method(owner, *method))


def n_ratio(pool, content, owner, bridge):
    original = code(content, 56)
    if original[12:19] != bytes.fromhex("88 2d 03 2e 64 36 04"):
        raise ValueError("Unexpected allele-depth subtraction")
    depth = ("alternateDepth", "([I)I")
    ratio = ("ratioArtifact", "(IID)Z")
    # A null or empty array returned by a custom engine must throw in the
    # original MathUtils.sum / iaload frame. No NCount lookup in either case.
    body = (original[:8] + bytes.fromhex("2d c6 000f 2d be 99 000a 2d")
            + invoke(pool, bridge, depth) + bytes.fromhex("a7 000c") + original[8:17]
            + original[17:35] + original[35:37] + original[38:40] + original[42:46]
            + invoke(pool, bridge, ratio) + b"\xac")
    stackmap = (bytes.fromhex("0003 fc 0018 07") + u2(pool.clazz("[I"))
                + bytes.fromhex("48 01 fc 0008 01"))
    lines = [(0, 22), (8, 23), (35, 26), (40, 27), (42, 30), (51, 32)]
    line_table = b"".join(u2(pc) + u2(line) for pc, line in lines)
    engine = "L" + owner.rsplit("/", 1)[0] + "/Mutect2FilteringEngine;"
    variables = [(0, 0, "this", "L" + owner + ";"), (0, 1, "vc", VC),
                 (0, 2, "filteringEngine", engine), (8, 3, "ADs", "[I"),
                 (35, 4, "altCount", "I"), (51, 5, "NCount", "I")]
    variable_table = b"".join(u2(pc) + u2(len(body) - pc) + u2(pool.utf(name))
                              + u2(pool.utf(descriptor)) + u2(slot)
                              for pc, slot, name, descriptor in variables)
    tables = (attr(pool.utf("StackMapTable"), stackmap)
              + attr(pool.utf("LineNumberTable"), u2(len(lines)) + line_table)
              + attr(pool.utf("LocalVariableTable"), u2(len(variables)) + variable_table))
    return u2(4) + u2(6) + u4(len(body)) + body + u2(0) + u2(3) + tables, [depth, ratio]


def genotype_precondition(pool, content, owner, bridge):
    original = code(content, 23)
    if original[6:9] != bytes.fromhex("99 000f"):
        raise ValueError("Unexpected AF-presence predicate")
    method = ("acceptsGenotype", "(ZZ)Z")
    # A filtered-out genotype must never dispatch engine.isTumor, including
    # on subclasses. Keep both virtual calls and exceptions in the GATK frame.
    # Save hasExtendedAttribute, load the virtual sample-role result only when
    # available, then pass both observed inputs to the native predicate.
    body = (original[:6] + bytes.fromhex("3d 1c 99 000b") + original[9:14]
            + bytes.fromhex("a7 0004 03 1c") + invoke(pool, bridge, method) + b"\xac")
    engine = "L" + owner.rsplit("/", 1)[0] + "/Mutect2FilteringEngine;"
    base = straight(pool, body, 2, 3, [(0, "filteringEngine", engine), (1, "g", GENOTYPE)], 31)
    at = len(body) + 10
    frame = attr(pool.utf("StackMapTable"), bytes.fromhex("0002 fc 0013 01 40 01"))
    return base[:at] + u2(3) + base[at + 2:] + frame, [method]


def non_reference(pool, content, owner, bridge):
    original = code(content, 24)
    if original[15:18] != bytes.fromhex("9a 0007"):
        raise ValueError("Unexpected reference allele predicate")
    method = ("includesAllele", "(Z)Z")
    body = original[:15] + invoke(pool, bridge, method) + b"\xac"
    return straight(pool, body, 2, 2, [(0, "vc", VC), (1, "entry", ENTRY)], 33), [method]


def minimum_fraction(pool, content, owner, bridge):
    original = code(content, 54)
    if original[41:50] != bytes.fromhex("98 9c 0007 04 a7 0004 03"):
        raise ValueError("Unexpected minimum allele-fraction decision")
    method = ("fractionArtifact", "(DD)Z")
    body = original[:41] + invoke(pool, bridge, method) + original[50:]
    return straight(pool, body, 4, 2, [(0, "this", "L" + owner + ";"), (1, "entry", ENTRY)], 34), [method]


def targets(package):
    engine = "L" + package + "Mutect2FilteringEngine;"
    prefix = "lambda$areAllelesArtifacts$"
    return {
        package + "NRatioFilter": {("isArtifact", "(" + VC + engine + ")Z"): n_ratio},
        package + "MinAlleleFractionFilter": {
            (prefix + "1", "(" + engine + GENOTYPE + ")Z"): genotype_precondition,
            (prefix + "2", "(" + VC + ENTRY + ")Z"): non_reference,
            (prefix + "3", "(" + ENTRY + ")Ljava/lang/Boolean;"): minimum_fraction,
        },
    }
