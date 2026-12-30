#!/usr/bin/env python3
"""Compare the original 1.0.4 C ABI and the JNI-free library on valid inputs.

No Java process or JDK is used. The original library is a test oracle only.
Image files contain process-address fields, so compatibility is checked by
cross-loading both producers' images and comparing decoded alignment records.
"""
import argparse
import ctypes as C
import hashlib
import json
import os
from pathlib import Path
import random
import re
import struct
import subprocess
import sys

ORIGINAL_SHA256 = '91454971318dc1b7890926964ee7cf12c2933a5267e233f4eabe96ab764c7e41'
NAMES = {
    'build': ('bwa_idx_build', 'rugatk_bwa_index_build'),
    'create': ('jnibwa_createIndexFile', 'rugatk_bwa_image_create'),
    'open': ('jnibwa_openIndex', 'rugatk_bwa_image_open'),
    'close': ('jnibwa_destroyIndex', 'rugatk_bwa_image_close'),
    'names': ('jnibwa_getRefContigNames', 'rugatk_bwa_contig_names'),
    'options': ('mem_opt_init', 'rugatk_bwa_options_init'),
    'align': ('jnibwa_createAlignments', 'rugatk_bwa_align'),
}

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def load(path, new):
    lib = C.CDLL(path, mode=os.RTLD_LOCAL | os.RTLD_NOW)
    signatures = {
        'build': (C.c_int, [C.c_char_p, C.c_char_p, C.c_int, C.c_int]),
        'create': (C.c_int, [C.c_char_p, C.c_char_p]),
        'open': (C.c_void_p, [C.c_int]),
        'close': (C.c_int, [C.c_void_p]),
        'names': (C.c_void_p, [C.c_void_p, C.POINTER(C.c_size_t)]),
        'options': (C.c_void_p, []),
        'align': (C.c_void_p, [C.c_void_p, C.c_void_p, C.c_void_p, C.POINTER(C.c_size_t)]),
    }
    result = {}
    for key, (result_type, arguments) in signatures.items():
        fun = getattr(lib, NAMES[key][int(new)])
        fun.restype, fun.argtypes = result_type, arguments
        result[key] = fun
    return lib, result

def decode_alignments(data, count):
    offset = 0
    def integer():
        nonlocal offset
        value = struct.unpack_from('=i', data, offset)[0]
        offset += 4
        return value
    def tag():
        nonlocal offset
        n = integer()
        value = data[offset:offset+n].decode('ascii')
        offset += (n + 3) & ~3
        return value
    records = []
    for _ in range(count):
        alignments = []
        for _ in range(integer()):
            word = integer() & 0xffffffff
            flag = word >> 16
            record = {'flag': flag, 'mapq': word & 0xff}
            if not flag & 4:
                record.update(zip(('rid', 'pos', 'nm', 'score', 'sub'), [integer() for _ in range(5)]))
                record['cigar'] = [integer() for _ in range(integer())]
                record['md'], record['xa'] = tag(), tag()
            if flag & 9 == 1:
                record['mate'] = [integer() for _ in range(3)]
            alignments.append(record)
        records.append(alignments)
    assert offset == len(data), (offset, len(data))
    return records

def worker(config):
    lib, api = load(config['library'], config['new'])
    libc = C.CDLL(None)
    libc.free.argtypes = [C.c_void_p]
    libc.free.restype = None
    if config['action'] == 'build':
        prefix = config['prefix'].encode()
        assert api['build'](config['reference'].encode(), prefix, 0, -1) == 0
        assert api['create'](prefix, config['image'].encode()) == 0
        return {'index_files': {s: digest(config['prefix'] + '.' + s) for s in ('amb','ann','bwt','pac','sa')}, 'image_bytes': Path(config['image']).stat().st_size}
    index = api['open'](os.open(config['image'], os.O_RDONLY))
    assert index
    try:
        size = C.c_size_t()
        names_ptr = api['names'](index, C.byref(size))
        assert names_ptr
        try:
            data = C.string_at(names_ptr, size.value)
            n = struct.unpack_from('=i', data, 0)[0]
            names, position = [], 4
            for _ in range(n):
                length = struct.unpack_from('=i', data, position)[0]
                position += 4
                names.append(data[position:position+length].decode())
                position += length
        finally:
            libc.free(names_ptr)
        options = api['options']()
        assert options
        try:
            defaults = C.string_at(options, 168).hex()
            C.c_int.from_address(options + 60).value |= config['flags']
            C.c_int.from_address(options + 92).value = config['threads']
            if config['custom']:
                C.c_int.from_address(options + 64).value = 15
                C.c_float.from_address(options + 76).value = 1.7
                C.c_float.from_address(options + 104).value = 0.45
            sequences = config['sequences']
            payload = struct.pack('=I', len(sequences)) + b''.join(s.encode() + b'\0' for s in sequences)
            buf = C.create_string_buffer(payload)
            output = api['align'](index, options, buf, C.byref(size))
            assert output
            try:
                records = decode_alignments(C.string_at(output, size.value), len(sequences))
            finally:
                libc.free(output)
            return {'contigs': names, 'default_options': defaults, 'alignments': records}
        finally:
            libc.free(options)
    finally:
        assert api['close'](index) == 0

def fasta_sequences(path):
    sequences = []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            sequences.append('')
        else:
            sequences[-1] += line.strip().upper()
    return sequences

def reads(sequences):
    result = []
    complement = str.maketrans('ACGTN','TGCAN')
    for ref in sequences:
        for start in (0,31,97,211,401):
            seq = ref[start:start+100]
            if len(seq) < 70:
                continue
            mismatch = seq[:25] + ('A' if seq[25] != 'A' else 'C') + seq[26:]
            result += [seq, seq.translate(complement)[::-1], mismatch, seq[:45] + seq[47:], seq[:45] + 'AC' + seq[45:], 'NNN' + seq[3:]]
    return result + ['N'*100, 'A'*100]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--original-library', required=True)
    parser.add_argument('--new-library', required=True)
    parser.add_argument('--upstream-reference', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    expected = re.search(r'BWA_SHA256: &str = "([0-9a-f]{64})"', Path(__file__).with_name('release.rs').read_text()).group(1)
    assert digest(args.original_library) == ORIGINAL_SHA256
    assert digest(args.new_library) == expected
    out = Path(args.output).resolve()
    out.mkdir(exist_ok=False)
    rng = random.Random(104)
    seq = ''.join(rng.choice('ACGT') for _ in range(5000))
    references = {'upstream': Path(args.upstream_reference).resolve()}
    for name, contents in {'single': '>ref\n' + seq + '\n', 'multi': '>alpha\n' + seq[:1900] + 'N'*21 + seq[1921:] + '\n>beta\n' + seq[::-1] + '\n>repeat\n' + ('ACGT'*500) + '\n'}.items():
        p = out/(name+'.fa');p.write_text(contents);references[name] = p
    counter = 0
    def run(config):
        nonlocal counter
        counter += 1
        config_path = out/f'case-{counter:03}.json'
        config_path.write_text(json.dumps(config))
        p = subprocess.run([sys.executable, str(Path(__file__).resolve()), '--worker', str(config_path)], capture_output=True, text=True, timeout=60)
        (out/f'case-{counter:03}.stderr').write_text(p.stderr)
        (out/f'case-{counter:03}.stdout').write_text(p.stdout)
        if p.returncode:
            raise RuntimeError(f'Case {counter}: exit {p.returncode}; see stderr')
        return json.loads(p.stdout)
    summary = []
    comparisons = 0
    for name, reference in references.items():
        images, built = {}, {}
        for engine, library in [('original',args.original_library),('new',args.new_library)]:
            directory = out/f'{name}-{engine}';directory.mkdir()
            images[engine] = str(directory/'reference.img')
            built[engine] = run({'action':'build','library':str(Path(library).resolve()),'new':engine=='new','reference':str(reference),'prefix':str(directory/'index'),'image':images[engine]})
        assert built['original'] == built['new'], (name, 'index file content or image size differs')
        seqs = reads(fasta_sequences(reference))
        for flags, threads, custom in [(0,1,False),(8,2,False),(2,1,False),(10,2,True)]:
            baseline = None
            for producer, image in images.items():
                for engine, library in [('original',args.original_library),('new',args.new_library)]:
                    result = run({'action':'align','library':str(Path(library).resolve()),'new':engine=='new','image':image,'sequences':seqs,'flags':flags,'threads':threads,'custom':custom})
                    if baseline is None:
                        baseline = result
                    else:
                        assert result == baseline, (name, flags, threads, custom, producer, engine)
                        comparisons += 1
            summary.append({'reference':name,'reads':len(seqs),'flags':flags,'threads':threads,'custom_options':custom,'four_way_image_alignment_match':True})
    result = {'status':'PASS','reference_sets':len(references),'worker_cases':counter,'cross_comparisons':comparisons,'index_file_hashes_equal':True,'original_sha256':ORIGINAL_SHA256,'new_sha256':expected,'scenarios':summary,'note':'Serialized image pointer fields and unused alignment padding are not compared; image format verified by both engines loading both image producers.'}
    (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--worker':
        print(json.dumps(worker(json.loads(Path(sys.argv[2]).read_text()))))
    else:
        main()
