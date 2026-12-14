"""Build the read-orientation runtime in the pinned release's class-discovery order."""
from copy import copy
from shutil import copyfileobj
from zipfile import ZipFile

from native_overlay import Pool, Reader, attr, rewrite, u2, u4
import pileup_counts_abi
import pileup_summaries_abi
from release_jar import write_entry

READ_UTILS = "org/broadinstitute/hellbender/utils/read/ReadUtils"
PILEUP = "org/rugatk/Pileup"
COUNTS = ("countPileupBases", "([IJI)V")
SAMPLES = ("samplesFromReadGroups", "(Ljava/util/Set;Ljava/util/Iterator;)Ljava/util/Set;")


def native_method(pool, binding, flags):
    name, signature = binding
    return u2(flags) + u2(pool.utf(name)) + u2(pool.utf(signature)) + u2(0)


def pileup_entry_point():
    # The VM resolves this method in the loaded agent. The class has no <clinit>.
    pool = Pool()
    owner = pool.clazz(PILEUP)
    parent = pool.clazz("java/lang/Object")
    method = native_method(pool, COUNTS, 0x0109)
    return (bytes.fromhex("cafebabe0000003d") + pool.emit() + u2(0x31) + u2(owner)
            + u2(parent) + u2(0) + u2(0) + u2(1) + method + u2(0))


def member_table(reader):
    count = reader.u2()
    start = reader.pos
    for _ in range(count):
        reader.take(6)
        for _ in range(reader.u2()):
            reader.take(2)
            reader.take(reader.u4())
    return count, reader.data[start:reader.pos]


def read_utils_entry_points(data):
    # Keep both calls on an already initialized class. Initializing a new Java adapter
    # here changes HotSpot's enum identity hashes before DepthOneHistograms is built.
    targets = {("getSamplesFromHeader", "(Lhtsjdk/samtools/SAMFileHeader;)Ljava/util/Set;"):
               pileup_summaries_abi.sample_names}
    mapped, bindings = rewrite(data, READ_UTILS, targets, READ_UTILS)
    if bindings != [SAMPLES]:
        raise ValueError("Unexpected read-group native signature")
    reader = Reader(mapped)
    version = reader.take(8)
    pool = Pool(reader)
    start = reader.pos
    reader.take(6)
    reader.take(2 * reader.u2())
    header = reader.data[start:reader.pos]
    fields, field_data = member_table(reader)
    methods, method_data = member_table(reader)
    # Retain the pinned JVM checkcast, including the behavior of an overriding iterator.
    it = pool.clazz("java/util/Iterator")
    next_type = pool.add(12, u2(pool.utf("next")) + u2(pool.utf("()Ljava/lang/Object;")))
    next_method = pool.add(11, u2(it) + u2(next_type))
    group = "htsjdk/samtools/SAMReadGroupRecord"
    code = (b"\x2a\xb9" + u2(next_method) + b"\x01\x00\xc0" + u2(pool.clazz(group))
            + b"\xb6" + u2(pool.method(group, "getSample", "()Ljava/lang/String;")) + b"\xb0")
    body = attr(pool.utf("Code"), u2(1) + u2(1) + u4(len(code)) + code + u2(0) + u2(0))
    helper = (u2(0x100a) + u2(pool.utf("nextSample"))
              + u2(pool.utf("(Ljava/util/Iterator;)Ljava/lang/String;")) + u2(1) + body)
    native = native_method(pool, SAMPLES, 0x110a)
    return (version + pool.emit() + header + u2(fields) + field_data + u2(methods + 2)
            + method_data + native + helper + mapped[reader.pos:])


def install(stock, destination):
    owner = pileup_counts_abi.READ_PILEUP
    read_pileup, bindings = rewrite(stock.read(owner + ".class"), owner,
                                    pileup_counts_abi.targets()[owner], PILEUP)
    if bindings != [COUNTS]:
        raise ValueError("Unexpected pileup native signature")
    replacements = {owner + ".class": read_pileup,
                    READ_UTILS + ".class": read_utils_entry_points(stock.read(READ_UTILS + ".class"))}
    with ZipFile(destination, "w") as jar:
        for info in stock.infolist():
            if info.filename in replacements:
                jar.writestr(copy(info), replacements.pop(info.filename))
            else:
                with stock.open(info) as source, jar.open(copy(info), "w") as target:
                    copyfileobj(source, target, length=1024 * 1024)
        write_entry(jar, PILEUP + ".class", pileup_entry_point())
        jar.comment = stock.comment
