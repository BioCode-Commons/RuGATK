"""Keep original caller, JDK Stream callbacks/closure, and locale formatting."""
from native_overlay import Pool, Reader, attr, code, u2, u4
from allele_data_abi import original_code
from coverage_abi import body


HOLDER = "org/rugatk/bindings/MappingQualityZeroPredicate"
MASK_METHOD = ("mappingQualityZeroMask", "()I")


def predicate_holder(native):
    pool = Pool()
    this, parent = pool.clazz(HOLDER), pool.clazz("java/lang/Object")
    name, sig = pool.utf("acceptedSigns"), pool.utf("I")
    field = pool.add(9, u2(this) + u2(pool.add(12, u2(name) + u2(sig))))
    fields = u2(0x001a) + u2(name) + u2(sig) + u2(0)  # private static final int
    init = b"\xb8" + u2(pool.method(native, *MASK_METHOD)) + b"\xb3" + u2(field) + b"\xb1"
    initializer = u2(8) + u2(pool.utf("<clinit>")) + u2(pool.utf("()V")) + u2(1) + code(pool, init, 0, 1)
    # Look up the sign class of the actual int. Integer.signum handles the
    # complete signed domain, including Integer.MIN_VALUE, without boxing.
    test = (b"\xb2" + u2(field) + b"\x1a\xb8" + u2(pool.method("java/lang/Integer", "signum", "(I)I"))
            + bytes.fromhex("04607c047eac"))
    matches = u2(9) + u2(pool.utf("test")) + u2(pool.utf("(I)Z")) + u2(1) + code(pool, test, 1, 3)
    return (bytes.fromhex("cafebabe0000003d") + pool.emit() + u2(0x31) + u2(this) + u2(parent) +
            u2(0) + u2(1) + fields + u2(2) + initializer + matches + u2(0))


def with_string(literal, length, line):
    """Load the Rust-owned literal and call the unchanged release JDK helper."""
    def install(pool, original, owner, native):
        src, variables = original_code(original, pool)
        if len(src) != length or src[0] != 0x12:
            raise ValueError("Unexpected string constant in pinned MappingQualityZero")
        replaced = b"\x13" + u2(pool.string(literal)) + src[2:]
        header = Reader(original)
        stack, locals_ = header.u2(), header.u2()
        return body(pool, replaced, [(0, line)], [], variables, stack, locals_), []
    return install


def accepted_read(pool, original, owner, native):
    src, variables = original_code(original, pool)
    if len(src) != 15 or src[0:2] != b"\x2a\xb9" or src[6] != 0x9a:
        raise ValueError("Unexpected MappingQualityZero read predicate")
    # A caller may override getMappingQuality or throw here. The original
    # invokevirtual-style interface dispatch stays in this exact Java frame.
    src = src[:6] + b"\xb8" + u2(pool.method(HOLDER, "test", "(I)Z")) + b"\xac"
    return body(pool, src, [(0, 51)], [], variables, 1, 1), [MASK_METHOD]


def annotate(pool, original, owner, native):
    r = Reader(original)
    header = r.take(4)
    src = r.take(r.u4())
    if len(src) != 83 or src[9:16] != bytes.fromhex("9900072dc70007"):
        raise ValueError("Unexpected MappingQualityZero.annotate")
    method = ("mappingQualityZeroEnabled", "(ZLjava/lang/Object;)Z")
    # Utils.nonNull and the virtual isVariant run before the native decision.
    # Both branches retain their original PCs, JDK immutable collections,
    # two lambda bootstraps, long count and the exact formatting call site.
    gate = b"\x2d\xb8" + u2(pool.method(native, *method)) + bytes.fromhex("9a0007")
    replaced = src[:9] + gate + src[16:]
    data = header + u4(len(replaced)) + replaced + original[r.pos:]
    return data, [method]
