#!/usr/bin/env python3
"""Audit the native Linux package; it does not execute any genomic tools."""
import argparse,hashlib,json,pathlib,re,subprocess,sys
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('directory',type=pathlib.Path)
parser.add_argument('--require-bwa',action='store_true')
args=parser.parse_args();root=args.directory.resolve()
required=['gatk','gatk-rs','gatk-genotype-math','gatk-reference-output','gatk-reference-input','gatk-variant-input','gatk-read-input','gatk-feature-index']
if args.require_bwa:required.append('librugatk_bwa.so')
errors=[];files=[]
for name in required:
 if not (root/name).is_file():errors.append('missing native artifact: '+name)
for path in sorted(root.rglob('*')):
 if not path.is_file():continue
 relative=str(path.relative_to(root))
 if path.suffix.lower() in {'.jar','.class','.java'}:errors.append('Java artifact: '+relative)
 if path.name.lower() in {'java','javaw','javac','libjvm.so','libjli.so'}:errors.append('Java runtime artifact: '+relative)
 with path.open('rb') as stream:magic=stream.read(4)
 if path.name in required and magic!=b'\x7fELF':errors.append('not an ELF native artifact: '+relative)
 if magic!=b'\x7fELF':continue
 dynamic=subprocess.run(['readelf','-d',str(path)],capture_output=True,text=True)
 if dynamic.returncode:errors.append('readelf failed: '+relative)
 needed=re.findall(r'Shared library: \[([^]]+)\]',dynamic.stdout)
 if any(re.search(r'jvm|jli',lib,re.I) for lib in needed):errors.append('JVM-linked artifact: '+relative)
 symbols=subprocess.run(['nm','-D','--defined-only',str(path)],capture_output=True,text=True)
 exported=[line.split()[-1] for line in symbols.stdout.splitlines() if line.split()]
 forbidden=[name for name in exported if name.startswith(('Java_','JNI_','JVM_'))]
 if forbidden:errors.append('Java/JNI exports: '+relative+': '+', '.join(forbidden))
 h=hashlib.sha256()
 with path.open('rb') as stream:
  for chunk in iter(lambda:stream.read(1024*1024),b''):h.update(chunk)
 files.append({'path':relative,'sha256':h.hexdigest(),'needed':needed,'java_exports':forbidden})
report={'directory':str(root),'passed':not errors,'errors':errors,'native_files':files,'scope':'Package contents, native entry points, exported JNI symbols and ELF dependencies. Static libraries and unexecuted optional process paths require source/dependency review and data-run traces.'}
print(json.dumps(report,indent=2));sys.exit(1 if errors else 0)
