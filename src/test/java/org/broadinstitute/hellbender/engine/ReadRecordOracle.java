package org.broadinstitute.hellbender.engine;

import htsjdk.samtools.*;
import org.broadinstitute.hellbender.engine.filters.WellformedReadFilter;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Independent projection from the pinned HTSJDK/GATK API to a private validation pipe. */
public final class ReadRecordOracle {
    private static void field(DataOutputStream out, byte[] value) throws IOException {
        out.writeInt(value.length); out.write(value);
    }
    private static void field(DataOutputStream out, Object value) throws IOException {
        field(out, String.valueOf(value).getBytes(StandardCharsets.UTF_8));
    }
    private static void attrs(DataOutputStream out, AbstractSAMHeaderRecord record) throws IOException {
        TreeMap<String,String> attrs = new TreeMap<>();
        for (var pair : record.getAttributes()) attrs.put(pair.getKey(),pair.getValue());
        field(out, String.join(",",attrs.keySet()));
        for (String value : attrs.values()) field(out,value);
    }
    private static String floating(float x) {
        return Long.toString(Integer.toUnsignedLong(Float.floatToRawIntBits(x)));
    }
    private static void aux(DataOutputStream out, SAMRecord r, SAMRecord.SAMTagAndValue tag) throws IOException {
        Object v=tag.value;
        if (v instanceof Float f) { field(out, "f:" + floating(f)); return; }
        if (v instanceof Number n) { field(out, "i:" + n.longValue()); return; }
        if (v instanceof Character c) { field(out, "A:" + c); return; }
        if (v instanceof String s) { field(out, "Z:" + s); return; }
        boolean unsigned=r.isUnsignedArrayAttribute(tag.tag);
        String type;
        if (v instanceof byte[]) type=unsigned ? "C" : "c";
        else if (v instanceof short[]) type=unsigned ? "S" : "s";
        else if (v instanceof int[]) type=unsigned ? "I" : "i";
        else if (v instanceof float[]) type="f";
        else throw new IOException("unknown auxiliary type for tag " + tag.tag);
        StringJoiner values = new StringJoiner(",", "B:" + type + ":", "");
        for (int i=0;i<Array.getLength(v);i++) {
            Number n=(Number)Array.get(v,i);
            String item=switch(type) {
                case "C" -> Integer.toString(Byte.toUnsignedInt(n.byteValue()));
                case "S" -> Integer.toString(Short.toUnsignedInt(n.shortValue()));
                case "I" -> Long.toString(Integer.toUnsignedLong(n.intValue()));
                case "f" -> floating(n.floatValue());
                default -> Long.toString(n.longValue());
            };
            values.add(item);
        }
        field(out,values);
    }
    public static void main(String[] args) throws Exception {
        var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        if (!args[1].isEmpty()) factory=factory.referenceSequence(new File(args[1]));
        try(var reader=factory.open(new File(args[0]));
            var out=new DataOutputStream(new BufferedOutputStream(System.out,65536))) {
            SAMFileHeader h=reader.getFileHeader();
            field(out,h.getSequenceDictionary().size());
            for(var s:h.getSequenceDictionary().getSequences()) {
                field(out,s.getSequenceName()); field(out,s.getSequenceLength()); attrs(out,s);
            }
            field(out,h.getReadGroups().size());
            for(var g:h.getReadGroups()) { field(out,g.getId()); attrs(out,g); }
            var filter=new WellformedReadFilter(h);
            long count=0;
            for (SAMRecord r:reader) {
                field(out,++count); field(out,r.getReadName()); field(out,r.getFlags());
                field(out,r.getReferenceIndex()); field(out,r.getReferenceName()); field(out,r.getAlignmentStart());
                field(out,r.getMappingQuality()); field(out,r.getMateReferenceIndex()); field(out,r.getMateReferenceName());
                field(out,r.getMateAlignmentStart()); field(out,r.getInferredInsertSize()); field(out,r.getCigarString());
                field(out,r.getReadBases()); field(out,r.getBaseQualities());
                TreeMap<String,SAMRecord.SAMTagAndValue> tags=new TreeMap<>();
                for(var tag:r.getAttributes()) tags.put(tag.tag,tag);
                field(out,String.join(",",tags.keySet()));
                for(var tag:tags.values()) aux(out,r,tag);
                field(out,filter.test(new SAMRecordToGATKReadAdapter(r)));
            }
            field(out,"END");
        }
    }
}
