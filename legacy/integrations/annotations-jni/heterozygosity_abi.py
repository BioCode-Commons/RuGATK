"""Bind the ordinary HTSJDK no-PL case to the Rust normalizer at its original caller."""
import os
from pathlib import Path
import subprocess
from zipfile import ZipFile
from native_overlay import Reader, attr, code, rewrite, u2, u4

OWNER = "org/broadinstitute/hellbender/tools/walkers/annotator/HeterozygosityCalculator"
ADAPTER = "org/rugatk/bindings/RuGATKNormalizedGQ"
G = "Lhtsjdk/variant/variantcontext/Genotype;"
V = "Lhtsjdk/variant/variantcontext/VariantContext;"

# This JVM adapter reads the library-owned scalar inputs and materializes the
# already normalized Rust output as the array used by the original map updates.
SOURCE = """package org.rugatk.bindings;
import org.broadinstitute.hellbender.utils.GenotypeUtils;
import java.util.ArrayList;
import htsjdk.variant.variantcontext.*;
public final class RuGATKNormalizedGQ {
    private RuGATKNormalizedGQ() {}
    public static boolean eligible(Genotype g, VariantContext v, int n) {
        if ((n!=2 && n!=3) || !(g instanceof FastGenotype) || v.getClass()!=VariantContext.class) return false;
        return g.getAlleles().getClass()==ArrayList.class && v.getAlleles().getClass()==ArrayList.class
            && v.getNAlleles()==n && g.getPloidy()==2 && g.hasGQ();
    }
    public static double[] observed(Genotype g, int n) {
        int het=g.getGQ();
        int second=g.getGQ();
        double[][] entries=null;
        if (het==second && het>=0 && het<4096) {
            entries=Cache.VALUES.get()[n-2];
            double[] found=entries[het];
            if (found!=null) return found.clone();
        }
        // HTSJDK converts three scalar inputs. The Rust implementation fills
        // the complete genotype likelihood vector and normalizes it.
        int hom=GenotypeUtils.rugatkHomVarScale()*second;
        double[] quality=GenotypeLikelihoods.fromPLs(new int[]{hom,het,0}).getAsVector();
        Native.load();
        double[] result=normalized(n,quality[0],quality[1],quality[2]);
        if (entries!=null) entries[het]=result.clone();
        return result;
    }
    // The private cache only reuses results previously computed in native Rust.
    // Return distinct arrays to preserve the original allocation/alias semantics.
    private static final class Cache {
        static final ThreadLocal<double[][][]> VALUES=ThreadLocal.withInitial(()->new double[2][4096][]);
    }
    private static final class Native {
        static {System.load(System.getProperty("rugatk.annotations.library"));}
        static void load() {}
    }
    private static native double[] normalized(int n,double hom,double het,double ref);
    private static double[] output(int length,double a,double b,double c,double d,double e,double f) {
        return length==3 ? new double[]{a,b,c} : new double[]{a,b,c,d,e,f};
    }
}
"""

GENOTYPE_UTILS = "org/broadinstitute/hellbender/utils/GenotypeUtils"


def hom_var_scale(pool, flags=0x1009):
    name_type = pool.add(12, u2(pool.utf("PLOIDY_2_HOM_VAR_SCALE_FACTOR")) + u2(pool.utf("I")))
    field = pool.add(9, u2(pool.clazz(GENOTYPE_UTILS)) + u2(name_type))
    instructions = b"\xb2" + u2(field) + b"\xac"
    return (u2(flags) + u2(pool.utf("rugatkHomVarScale")) + u2(pool.utf("()I")) + u2(1)
            + code(pool, instructions, 0, 1))


def compile_adapter(stage, release):
    f = stage / "RuGATKNormalizedGQ.java"
    f.write_text(SOURCE)
    home = os.environ.get("JAVA_HOME")
    javac = Path(home) / "bin/javac" if home else "javac"
    # javac ignores synthetic methods. Compile against the same field accessor
    # with the synthetic flag cleared, then ship its synthetic form in GenotypeUtils.
    api = stage / "gq-compile-api"
    class_path = GENOTYPE_UTILS + ".class"
    target = api / class_path
    target.parent.mkdir(parents=True)
    with ZipFile(release) as jar:
        data, _ = rewrite(jar.read(class_path), GENOTYPE_UTILS, {}, GENOTYPE_UTILS,
                          extra_methods=(lambda pool: hom_var_scale(pool, flags=0x0009),))
    target.write_bytes(data)
    subprocess.run([javac, "--release", "17", "-g:none", "-cp", os.pathsep.join((str(api), str(release))),
                    "-d", str(stage), str(f)], check=True)
    return {str(f.relative_to(stage)): f.read_bytes() for f in (stage/ADAPTER).parent.glob("RuGATKNormalizedGQ*.class")}

def normalizer(pool, content, _owner, _bridge):
    r=Reader(content);stack,locals_,length=r.u2(),r.u2(),r.u4()
    body=bytearray(r.take(length))
    if length!=572 or body[243:246]!=bytes.fromhex("99 00 13") or body[262:268]!=bytes.fromhex("19 05 2a b4 00 1c"):
        raise ValueError("Unexpected pinned HeterozygosityCalculator no-PL branch")
    branch=lambda op,pc,target:bytes([op])+(target-pc).to_bytes(2,"big",signed=True)
    body[243:246]=branch(0x99,243,length)
    # On any external subclass or nonstandard allele list use original instructions
    # at bytecode 262. Its live callback and implicit-throw sites are untouched.
    tail=bytearray(body[262:268]+b"\x1c\xb8"+u2(pool.method(ADAPTER,"eligible","("+G+V+"I)Z")))
    tail+=branch(0x99,length+len(tail),262)
    tail+=bytes.fromhex("19 05 1c")+b"\xb8"+u2(pool.method(ADAPTER,"observed","("+G+"I)[D"))+bytes.fromhex("3a 09")
    tail+=branch(0xa7,length+len(tail),283)
    body+=tail
    if r.u2():raise ValueError("Unexpected pinned heterozygosity handlers")
    attrs=[]
    for _ in range(r.u2()):
        name=r.u2();data=r.take(r.u4())
        if pool.utf8[name]==b"StackMapTable":
            # The last original frame is at PC 571. This appended target has the
            # same live locals and empty operand stack as the original target 262.
            obj=lambda name:b"\x07"+u2(pool.clazz(name))
            types=[obj(OWNER),obj("htsjdk/variant/variantcontext/GenotypesContext"),b"\x01",b"\x00",
                   obj("java/util/Iterator"),obj("htsjdk/variant/variantcontext/Genotype"),b"\x01",
                   obj("java/util/Iterator"),obj("htsjdk/variant/variantcontext/Allele")]
            data=u2(int.from_bytes(data[:2],"big")+1)+data[2:]+b"\xff"+u2(0)+u2(len(types))+b"".join(types)+u2(0)
        elif pool.utf8[name]==b"LineNumberTable":
            data=u2(int.from_bytes(data[:2],"big")+1)+data[2:]+u2(length)+u2(74)
        attrs.append(attr(name,data))
    return u2(stack)+u2(locals_)+u4(len(body))+body+u2(0)+u2(len(attrs))+b"".join(attrs),[]
