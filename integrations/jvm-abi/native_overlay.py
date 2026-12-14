"""Replace selected Code attributes with typed calls, preserving the release class ABI."""
from struct import pack

def u2(value):
    return pack(">H", value)


def u4(value):
    return pack(">I", value)


def executable_manifest(manifest, pinned_jar_name):
    # java -jar takes Add-Opens and the main class from its executable JAR.
    # Keep the original folded lines and per-entry sections byte for byte.
    main, end, rest = manifest.partition(b"\r\n\r\n")
    if not end or b"\r\nClass-Path:" in main:
        raise ValueError("Unexpected manifest in the locked GATK release")
    return main + b"\r\nClass-Path: " + pinned_jar_name.encode("ascii") + end + rest


class Reader:
    def __init__(self, data):
        self.data = data
        self.pos = 0

    def take(self, n):
        start = self.pos
        self.pos += n
        if self.pos > len(self.data):
            raise ValueError("Truncated class file")
        return self.data[start:self.pos]

    def u1(self):
        return self.take(1)[0]
    def u2(self):
        return int.from_bytes(self.take(2), "big")
    def u4(self):
        return int.from_bytes(self.take(4), "big")


class Pool:
    def __init__(self, r=None):
        self.count = 1
        self.raw = bytearray()
        self.utf8 = {}
        if r is None:
            return
        count = r.u2()
        start = r.pos
        sizes = {3:4,4:4,5:8,6:8,7:2,8:2,9:4,10:4,11:4,12:4,15:3,16:2,17:4,18:4,19:2,20:2}
        while self.count < count:
            tag = r.u1()
            if tag == 1:
                self.utf8[self.count] = r.take(r.u2())
            else:
                r.take(sizes[tag])
            self.count += 2 if tag in (5,6) else 1
        self.raw += r.data[start:r.pos]

    def emit(self):
        return u2(self.count) + self.raw

    def add(self, tag, value):
        i = self.count
        self.count += 1
        self.raw += bytes([tag]) + value
        return i

    def utf(self, value):
        raw = value.encode("ascii")
        for i, s in self.utf8.items():
            if raw == s:
                return i
        i = self.add(1, u2(len(raw)) + raw)
        self.utf8[i] = raw
        return i

    def clazz(self, name):
        return self.add(7, u2(self.utf(name)))
    def string(self, value):
        return self.add(8, u2(self.utf(value)))
    def method(self, owner, name, sig):
        target = self.clazz(owner)
        types = self.add(12, u2(self.utf(name)) + u2(self.utf(sig)))
        return self.add(10, u2(target) + u2(types))


def attr(name, value):
    return u2(name) + u4(len(value)) + value

def code(pool, body, locals_, stack, line=None):
    nested = b""
    if line is not None:
        nested = attr(pool.utf("LineNumberTable"), u2(1) + u2(0) + u2(line))
    return attr(pool.utf("Code"), u2(stack)+u2(locals_)+u4(len(body))+body+u2(0)+u2(bool(nested))+nested)

def signature(desc, static, owner):
    return desc if static else "(L" + owner + ";" + desc[1:]

def forwarding(pool, desc, static, owner, native, line, native_owner, prefix=b""):
    sig = signature(desc, static, owner)
    text = sig[1:sig.index(")")]
    body = bytearray(prefix)
    locals_ = 0
    while text:
        is_array = text.startswith("[")
        text = text.lstrip("[")
        kind = text[0]
        text = text[text.index(";")+1:] if kind == "L" else text[1:]
        kind = "L" if is_array else kind
        body.extend([{"L":0x19,"D":0x18,"I":0x15,"Z":0x15,"B":0x15}[kind],locals_])
        locals_ += 2 if kind == "D" else 1
    body += b"\xb8" + u2(pool.method(native_owner,native,sig))
    body.append({"L":0xb0,"V":0xb1,"I":0xac,"Z":0xac,"B":0xac,"D":0xaf}[desc[desc.index(")")+1]])
    return code(pool,body,locals_,max(2,locals_),line),sig

def members(r, pool, table, owner, native_owner, declarations, constructor_prefix=b"", active_fields=None):
    count = r.u2()
    out = bytearray(u2(count))
    for _ in range(count):
        start = r.pos
        flags,name,sig,nattr = (r.u2() for _ in range(4))
        out += r.data[start:r.pos]
        key = (pool.utf8[name].decode(),pool.utf8[sig].decode())
        for _ in range(nattr):
            kind = r.u2()
            content = r.take(r.u4())
            if key in table and pool.utf8[kind] == b"Code":
                target = table.pop(key)
                if callable(target):
                    body, bindings = target(pool, content, owner, native_owner)
                    out += attr(kind, body)
                    for binding in bindings:
                        if binding not in declarations:
                            declarations.append(binding)
                    continue
                new_name,line = target
                prefix = constructor_prefix if key[0] == "<init>" else b""
                if key[0] == "<init>" and (not prefix or content[8:8+len(prefix)] != prefix):
                    raise ValueError(f"Unexpected constructor initialization in {owner}")
                if active_fields and key in active_fields:
                    field_owner, field_name, descriptor = active_fields[key]
                    types = pool.add(12, u2(pool.utf(field_name)) + u2(pool.utf(descriptor)))
                    field = pool.add(9, u2(pool.clazz(field_owner)) + u2(types))
                    prefix += b"\xb2" + u2(field) + b"\x57"
                new_code,desc = forwarding(pool,key[1],bool(flags&8),owner,new_name,line,native_owner,prefix)
                out += new_code
                declarations.append((new_name, desc))
            else:
                out += attr(kind,content)
    return bytes(out)

def rewrite(data, owner, targets, native_owner, constructor_prefix=b"", active_fields=None, extra_methods=()):
    r = Reader(data)
    version = r.take(8)
    p = Pool(r)
    start = r.pos
    r.take(6)
    r.take(2*r.u2())
    prefix = r.data[start:r.pos]
    declared = []
    fields = members(r, p, {}, owner, native_owner, declared)
    chosen = dict(targets)
    methods = members(r, p, chosen, owner, native_owner, declared, constructor_prefix, active_fields)
    if extra_methods:
        added = b"".join(make(p) for make in extra_methods)
        methods = u2(int.from_bytes(methods[:2], "big") + len(extra_methods)) + methods[2:] + added
    if chosen:
        raise ValueError(f"Missing original methods in {owner}: {chosen}")
    return version + p.emit() + prefix + fields + methods + data[r.pos:], declared

def bridge(methods, native_owner, library_property):
    p = Pool()
    this, parent = p.clazz(native_owner),p.clazz("java/lang/Object")
    path = p.string(library_property)
    prop = p.method("java/lang/System","getProperty","(Ljava/lang/String;)Ljava/lang/String;")
    load = p.method("java/lang/System","load","(Ljava/lang/String;)V")
    init = b"\x13"+u2(path)+b"\xb8"+u2(prop)+b"\xb8"+u2(load)+b"\xb1"
    decls = u2(8)+u2(p.utf("<clinit>"))+u2(p.utf("()V"))+u2(1)+code(p,init,0,1)
    for name,sig in methods:
        decls += u2(0x109)+u2(p.utf(name))+u2(p.utf(sig))+u2(0)
    return bytes.fromhex("cafebabe0000003d")+p.emit()+u2(0x31)+u2(this)+u2(parent)+u2(0)+u2(0)+u2(len(methods)+1)+decls+u2(0)
