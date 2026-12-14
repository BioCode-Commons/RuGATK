"""Keep callback, final-field and exception sites in the verified release's Java frame."""
from struct import pack
from native_overlay import Pool, Reader, attr, code, rewrite, u2, u4

OWNER = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AlleleSpecificAnnotationData"
SELF = "L" + OWNER + ";"
LIST = "Ljava/util/List;"


class Instructions:
    def __init__(self):
        self.body = bytearray()
        self.labels = {}
        self.fixups = []
        self.lines = []

    def mark(self, name, line=None):
        self.labels[name] = len(self.body)
        if line is not None:
            self.lines.append((len(self.body), line))

    def emit(self, data):
        self.body.extend(data)

    def switch(self, low, labels, default):
        pc = len(self.body)
        self.emit(b"\xaa" + bytes((-pc - 1) % 4))
        at = len(self.body)
        self.emit(bytes(4) + pack(">ii", low, low + len(labels) - 1))
        self.fixups.append((at, pc, 4, default))
        for label in labels:
            self.fixups.append((len(self.body), pc, 4, label))
            self.emit(bytes(4))

    def finish(self):
        for at, pc, width, label in self.fixups:
            self.body[at:at+width] = (self.labels[label] - pc).to_bytes(width, "big", signed=True)
        return bytes(self.body)


def original_code(data, pool):
    r = Reader(data)
    r.take(4)
    body = r.take(r.u4())
    if r.u2():
        raise ValueError("Unexpected handler in pinned allele-specific method")
    retained = []
    for _ in range(r.u2()):
        name = r.u2()
        raw = r.take(r.u4())
        if pool.utf8[name] in (b"LocalVariableTable", b"LocalVariableTypeTable"):
            entries = Reader(raw)
            retained.append((name, [entries.take(10) for _ in range(entries.u2())]))
    return body, retained


def assemble(pool, program, variables, stack, locals_count, frames, types, long_start=None):
    body = program.finish()
    offsets = sorted({program.labels[key] for key in frames})
    previous = -1
    table = bytearray(u2(len(offsets)))
    for i, offset in enumerate(offsets):
        delta = offset - previous - 1
        if i == 0:
            table.extend(b"\xff" + u2(delta) + u2(len(types)) + b"".join(types) + u2(0))
        elif delta < 64:
            table.append(delta)
        else:
            table.extend(b"\xfb" + u2(delta))
        previous = offset
    attrs = [attr(pool.utf("StackMapTable"), table)]
    attrs.append(attr(pool.utf("LineNumberTable"), u2(len(program.lines)) +
                      b"".join(u2(pc) + u2(line) for pc, line in program.lines)))
    for name, rows in variables:
        entries = []
        for row in rows:
            start = long_start if long_start is not None and int.from_bytes(row[-2:], "big") == 1 else 0
            entries.append(u2(start) + u2(len(body) - start) + row[4:])
        attrs.append(attr(name, u2(len(entries)) + b"".join(entries)))
    return attr(pool.utf("Code"), u2(stack)+u2(locals_count)+u4(len(body))+body+
                u2(0)+u2(len(attrs))+b"".join(attrs))


def constructor(pool, original, bridge, actions):
    src, variables = original_code(original, pool)
    if len(src) != 73 or src[:5] != bytes.fromhex("2a2cb70016"):
        raise ValueError("Unexpected pinned AlleleSpecificAnnotationData constructor")
    initialize = b"\x2a\xb8" + u2(pool.method(bridge, "asDataInit", "(" + SELF + ")V"))
    # These fragments retain the exact pinned invokedynamic sites, Java interface
    # dispatches, verifier-required final writes, and helpful-NPE expressions.
    fragments = {
        "InitializeAttributeMap": (20, initialize),
        "ForEachPutNull": (21, src[16:28]),
        "StoreInputList": (22, src[28:33]),
        "FindAndStoreReference": (23, src[33:68]),
        "CheckRefAlleles": (24, src[68:72]),
    }
    if set(actions) != fragments.keys() or len(actions) != len(fragments):
        raise ValueError("Unexpected actions in the Rust constructor")
    p = Instructions()
    p.mark("super", 19)
    p.emit(src[:5])
    for action in actions:
        line, body = fragments[action]
        p.mark(action, line)
        p.emit(body)
    p.mark("done", 25)
    p.emit(b"\xb1")
    return assemble(pool, p, variables, 4, 3, [], [])


def reference_check(pool, original, bridge):
    src, variables = original_code(original, pool)
    if len(src) != 58 or src[24:26] != bytes.fromhex("401f"):
        raise ValueError("Unexpected pinned reference check")
    p = Instructions()
    p.mark("count", 43)
    p.emit(src[:25])  # exact JDK Stream count and the long local
    p.mark("classify", 44)
    p.emit(b"\x1f\xb8"+u2(pool.method(bridge,"asDataRefStatus","(J)I")))
    p.switch(1, ["multiple", "absent"], "done")
    for label,line,a,b in (("multiple",45,31,41),("absent",48,47,57)):
        p.mark(label,line)
        p.emit(src[a:b])
    p.mark("done",50)
    p.emit(b"\xb1")
    types=[b"\x07"+u2(pool.clazz(OWNER)),b"\x04"]
    return assemble(pool,p,variables,3,3,["multiple","absent","done"],types,long_start=25)


def rewrite_class(data, bridge, actions):
    declared = [("asDataInit","("+SELF+")V"),("asDataRefStatus","(J)I"),
                ("asDataAlleles","("+SELF+")"+LIST)]
    data, simple = rewrite(data,OWNER,{
        ("getRefAllele","()Lhtsjdk/variant/variantcontext/Allele;"):("asDataRef",35),
        ("setAttributeMap","(Ljava/util/Map;)V"):("asDataSetMap",39),
    },bridge)
    r=Reader(data)
    version=r.take(8)
    pool=Pool(r)
    start=r.pos
    r.take(6)
    r.take(2*r.u2())
    for _ in range(r.u2()):
        r.take(6)
        for _ in range(r.u2()):
            r.u2()
            r.take(r.u4())
    prefix=data[start:r.pos]
    count=r.u2()
    out=bytearray(u2(count))
    seen=set()
    for _ in range(count):
        head=r.take(6)
        number=r.u2()
        out+=head+u2(number)
        name=pool.utf8[int.from_bytes(head[2:4],"big")]
        for _ in range(number):
            kind=r.u2()
            raw=r.take(r.u4())
            if pool.utf8[kind]!=b"Code" or name not in (b"<init>",b"checkRefAlleles",b"getAlleles"):
                out+=attr(kind,raw)
            elif name==b"<init>":
                out+=constructor(pool,raw,bridge,actions)
                seen.add(name)
            elif name==b"checkRefAlleles":
                out+=reference_check(pool,raw,bridge)
                seen.add(name)
            else:
                src,_=original_code(raw,pool)
                if len(src)!=8 or src[4]!=0xb8:
                    raise ValueError("Unexpected pinned getAlleles accessor")
                call=pool.method(bridge,"asDataAlleles","("+SELF+")"+LIST)
                out+=code(pool,b"\x2a\xb8"+u2(call)+src[4:],1,1,28)
                seen.add(name)
    if seen!={b"<init>",b"checkRefAlleles",b"getAlleles"}:
        raise ValueError("Missing allele-specific methods")
    return version+pool.emit()+prefix+out+data[r.pos:],declared+simple
