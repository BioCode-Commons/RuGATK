"""Emit the JVM's erased collection access and checkcast instructions for the Rust reducer."""
from native_overlay import Pool, code, u2

OWNER = "org/rugatk/bindings/RawGtTypes"
DATA = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/ReducibleAnnotationData"


def accessors():
    pool = Pool()
    this, parent = pool.clazz(OWNER), pool.clazz("java/lang/Object")
    def checkcast(owner):
        return b"\xc0" + u2(pool.clazz(owner))

    def invokeinterface(owner, name, desc, slots):
        target = pool.clazz(owner)
        types = pool.add(12, u2(pool.utf(name)) + u2(pool.utf(desc)))
        return b"\xb9" + u2(pool.add(11, u2(target) + u2(types))) + bytes([slots, 0])

    object_type = "Ljava/lang/Object;"
    list_type = "Ljava/util/List;"
    next_value = invokeinterface("java/util/Iterator", "next", "()" + object_type, 1)
    list_get = invokeinterface("java/util/List", "get", "(I)" + object_type, 2)
    int_value = b"\xb6" + u2(pool.method("java/lang/Integer", "intValue", "()I"))
    builder = "Ljava/lang/StringBuilder;"
    stringify = pool.method("java/lang/String", "valueOf", "(Ljava/lang/Object;)Ljava/lang/String;")
    append = pool.method("java/lang/StringBuilder", "append", "(Ljava/lang/String;)" + builder)
    # Construct exactly the JDK Arrays.asList(Integer...) varargs object for a
    # parsed triple. The Rust caller has already parsed and validated each count.
    integer_type = "java/lang/Integer"
    box = pool.method(integer_type, "valueOf", "(I)Ljava/lang/Integer;")
    counts_list = b"\x06\xbd" + u2(pool.clazz(integer_type))
    for index, argument in enumerate([0x1a, 0x1b, 0x1c]):
        counts_list += bytes([0x59, 0x03 + index, argument, 0xb8]) + u2(box) + b"\x53"
    as_list = pool.method("java/util/Arrays", "asList", "([Ljava/lang/Object;)" + list_type)
    counts_list += b"\xb8" + u2(as_list) + b"\xb0"
    methods = [
        ("countList", "(III)" + list_type, counts_list, 4),
        # Do the JDK conversion before appending. Keep both operations in a single JNI call.
        ("appendValue", "(" + builder + object_type + ")V",
         b"\x2a\x2b\xb8" + u2(stringify) + b"\xb6" + u2(append) + b"\x57\xb1", 2),
        ("nextData", "(Ljava/util/Iterator;)" + object_type,
         b"\x2a" + next_value + checkcast(DATA) + b"\xb0", 1),
        ("asList", "(" + object_type + ")" + list_type,
         b"\x2a" + checkcast("java/util/List") + b"\xb0", 1),
        ("integer", "(" + object_type + "I)I",
         b"\x2a" + checkcast("java/util/List") + b"\x1b" + list_get
         + checkcast("java/lang/Integer") + int_value + b"\xac", 2),
    ]
    declarations = bytearray()
    for name, desc, instructions, slots in methods:
        declarations += (u2(0x1009) + u2(pool.utf(name)) + u2(pool.utf(desc)) + u2(1)
                         + code(pool, instructions, slots, slots))
    return (bytes.fromhex("cafebabe0000003d") + pool.emit() + u2(0x31)
            + u2(this) + u2(parent) + u2(0) + u2(0) + u2(len(methods)) + declarations + u2(0))
