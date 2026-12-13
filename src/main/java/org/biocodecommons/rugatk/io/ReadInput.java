package org.biocodecommons.rugatk.io;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFileFactory;
import java.nio.file.Path;

/** HTSJDK decoding only. Big-endian, length-framed header and records, ending with a zero frame. */
public final class ReadInput {
    private static void blob(DataOutputStream d, byte[] bytes) throws IOException {
        d.writeInt(bytes.length);
        d.write(bytes);
    }
    private static void text(DataOutputStream d, String s) throws IOException {
        blob(d, s.getBytes(StandardCharsets.UTF_8));
    }
    private static void headerTags(DataOutputStream d, AbstractSAMHeaderRecord group) throws IOException {
        Map<String,String> tags = new TreeMap<>();
        for (Map.Entry<String,String> t : group.getAttributes()) tags.put(t.getKey(), t.getValue());
        d.writeInt(tags.size());
        for (Map.Entry<String,String> t : tags.entrySet()) {
            d.writeBytes(t.getKey());
            text(d, t.getValue());
        }
    }
    private static void header(DataOutputStream d, SAMFileHeader h) throws IOException {
        d.writeInt(h.getSequenceDictionary().size());
        for (SAMSequenceRecord s : h.getSequenceDictionary().getSequences()) {
            text(d, s.getSequenceName());
            d.writeInt(s.getSequenceLength());
            headerTags(d, s);
        }
        d.writeInt(h.getReadGroups().size());
        for (SAMReadGroupRecord g : h.getReadGroups()) {
            text(d, g.getId());
            headerTags(d, g);
        }
    }
    private static void tagValue(DataOutputStream d, SAMRecord r, SAMRecord.SAMTagAndValue t) throws IOException {
        Object v = t.value;
        if (v instanceof String s) { d.writeByte('Z'); d.write(s.getBytes(StandardCharsets.UTF_8)); }
        else if (v instanceof Character c) { d.writeByte('A'); d.writeByte(c); }
        else if (v instanceof Float f) { d.writeByte('f'); d.writeInt(Float.floatToRawIntBits(f)); }
        else if (v instanceof Byte || v instanceof Short || v instanceof Integer || v instanceof Long) {
            d.writeByte('i'); d.writeLong(((Number) v).longValue());
        } else if (v instanceof byte[] a) {
            d.writeByte('B'); d.writeByte(r.isUnsignedArrayAttribute(t.tag) ? 'C' : 'c'); d.write(a);
        } else if (v instanceof short[] a) {
            d.writeByte('B'); d.writeByte(r.isUnsignedArrayAttribute(t.tag) ? 'S' : 's');
            for (short x : a) d.writeShort(x);
        } else if (v instanceof int[] a) {
            d.writeByte('B'); d.writeByte(r.isUnsignedArrayAttribute(t.tag) ? 'I' : 'i');
            for (int x : a) d.writeInt(x);
        } else if (v instanceof float[] a) {
            d.writeByte('B'); d.writeByte('f');
            for (float x : a) d.writeInt(Float.floatToRawIntBits(x));
        } else throw new IOException("Unsupported HTSJDK tag type for " + t.tag);
    }
    private static void record(DataOutputStream d, SAMRecord r) throws IOException {
        text(d, r.getReadName()); d.writeShort(r.getFlags());
        d.writeInt(r.getReferenceIndex()); text(d, r.getReferenceName());
        d.writeInt(r.getAlignmentStart()); d.writeByte(r.getMappingQuality());
        d.writeInt(r.getMateReferenceIndex()); text(d, r.getMateReferenceName());
        d.writeInt(r.getMateAlignmentStart()); d.writeInt(r.getInferredInsertSize());
        List<CigarElement> ops = r.getCigar().getCigarElements();
        d.writeInt(ops.size());
        for (CigarElement op : ops) { d.writeInt(op.getLength()); d.writeByte(CigarOperator.enumToCharacter(op.getOperator())); }
        blob(d, r.getReadBases()); blob(d, r.getBaseQualities());
        List<SAMRecord.SAMTagAndValue> tags = r.getAttributes();
        d.writeInt(tags.size());
        ByteArrayOutputStream buf = new ByteArrayOutputStream();
        DataOutputStream value = new DataOutputStream(buf);
        for (SAMRecord.SAMTagAndValue t : tags) {
            d.writeBytes(t.tag); buf.reset(); tagValue(value, r, t); blob(d, buf.toByteArray());
        }
    }
    private static void referenceDictionary(DataOutputStream d, String path) throws IOException {
        if (path.isEmpty()) {
            d.writeInt(0);
            return;
        }
        try (ReferenceSequenceFile ref = ReferenceSequenceFileFactory.getReferenceSequenceFile(Path.of(path))) {
            if (!ref.isIndexed()) throw new IOException("reference FASTA must have an index");
            SAMSequenceDictionary dict = ref.getSequenceDictionary();
            if (dict == null || dict.isEmpty()) throw new IOException("reference FASTA must have a dictionary");
            d.writeInt(dict.size());
            for (SAMSequenceRecord sequence : dict.getSequences()) {
                text(d, sequence.getSequenceName());
                d.writeInt(sequence.getSequenceLength());
            }
        }
    }
    public static void main(String[] args) throws Exception {
        if (args.length != 3 || !(args[2].equals("header") || args[2].equals("records"))) {
            throw new IllegalArgumentException("Usage: ReadInput input reference-or-empty header|records");
        }
        SamReaderFactory factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        if (!args[1].isEmpty()) factory = factory.referenceSequence(new File(args[1]));
        try (SamReader reader = factory.open(new File(args[0]));
             DataOutputStream out = new DataOutputStream(new BufferedOutputStream(System.out, 65536))) {
            out.writeBytes("RGR2");
            ByteArrayOutputStream buf = new ByteArrayOutputStream();
            DataOutputStream data = new DataOutputStream(buf);
            SAMFileHeader h = reader.getFileHeader();
            header(data, h); referenceDictionary(data, args[1]);
            out.writeInt(buf.size()); buf.writeTo(out);
            if (args[2].equals("records")) {
                for (SAMRecord r : reader) {
                    buf.reset(); record(data, r);
                    out.writeInt(buf.size()); buf.writeTo(out);
                }
            }
            out.writeInt(0);
        }
    }
}
