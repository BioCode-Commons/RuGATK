"""Leave opaque JVM callbacks at their GATK source locations while Rust owns data and validation."""
from native_overlay import Reader, attr, u2


def map_access(name, pool, content, owner, bridge):
    # getfield ReducibleAnnotationData.attributeMap and this Rust projection
    # have identical operand stack effects and instruction lengths.
    size = int.from_bytes(content[4:8], "big")
    code = content[8:8+size]
    field = bytes.fromhex("b4 0017")
    if code.count(field) != 1:
        raise ValueError("Unexpected ReducibleAnnotationData.attributeMap access")
    binding = (name, "(L" + owner + ";)Ljava/util/Map;")
    call = b"\xb8" + u2(pool.method(bridge, *binding))
    return content[:8] + code.replace(field, call) + content[8+size:], [binding]


def validation(pool, content, owner, bridge):
    source = Reader(content)
    limits = source.take(4)
    code = bytearray(source.take(source.u4()))
    if len(code) != 74 or code[37:56] != bytes.fromhex("99 0013 1b 99 000d bb 0073 59 12 75 b7 0077 bf 04 3c"):
        raise ValueError("Unexpected release allele validation bytecode")
    step = ("dataValidateReference", "(ZZ)I")
    finish = ("dataValidateFinished", "(I)Z")
    # The incoming predicate is the return value of the original, virtual Allele.isReference().
    # Rust returns the next state or a negative duplicate-reference result.
    code[37:56] = (b"\x1b\xb8" + u2(pool.method(bridge, *step)) + bytes.fromhex("3c 1b 9c 000d") + code[44:54])
    # The same JVM exception construction and message literals are retained for public callers.
    # The final Rust predicate consumes the state. Keep the JDK callback loop and its source locations.
    code[59:63] = b"\x1b\xb8" + u2(pool.method(bridge, *finish)) + bytes.fromhex("9a 000d")
    # 59..63 grew by three bytes; the last byte was the original return at 73.
    exceptions = source.take(2)
    if exceptions != b"\0\0":
        raise ValueError("Unexpected release allele validation handlers")
    nattrs = source.u2()
    attrs = bytearray()
    for _ in range(nattrs):
        name = source.u2()
        value = source.take(source.u4())
        kind = pool.utf8[name]
        if kind == b"StackMapTable":
            # At 12 the frame appends state and Iterator. 56 keeps them, 59 drops Iterator,
            # and the shared success return at 76 retains the resulting locals.
            if value[:3] != bytes.fromhex("0005 fd"):
                raise ValueError("Unexpected release validation stack map")
            value = u2(4) + value[2:9] + bytes([43,250]) + u2(2) + bytes([16])
        elif kind == b"LineNumberTable":
            lines = [(0,82),(2,83),(31,84),(37,85),(46,86),(56,90),(59,91),(66,92),(76,94)]
            value = u2(len(lines)) + b"".join(u2(offset) + u2(line) for offset,line in lines)
        elif kind in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            value = bytearray(value)
            for i in range(int.from_bytes(value[:2],"big")):
                at = 2 + 10*i
                start = int.from_bytes(value[at:at+2], "big")
                length = int.from_bytes(value[at+2:at+4], "big")
                if start+length == 74:
                    value[at+2:at+4] = u2(length+3)
        attrs.extend(attr(name,value))
    return limits + len(code).to_bytes(4,"big") + code + exceptions + u2(nattrs) + attrs, [step,finish]
