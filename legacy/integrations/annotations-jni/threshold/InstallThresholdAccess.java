import java.nio.file.Files;
import java.nio.file.Path;
import jersey.repackaged.org.objectweb.asm.ClassReader;
import jersey.repackaged.org.objectweb.asm.ClassVisitor;
import jersey.repackaged.org.objectweb.asm.ClassWriter;
import jersey.repackaged.org.objectweb.asm.MethodVisitor;
import jersey.repackaged.org.objectweb.asm.Opcodes;

/** Build-time installation using the ASM classes from the locked release JAR. */
public final class InstallThresholdAccess {
    public static void main(String[] args) throws Exception {
        Path target = Path.of(args[0]);
        ClassReader original = new ClassReader(Files.readAllBytes(target));
        ClassReader helpers = new ClassReader(Files.readAllBytes(Path.of(args[1])));
        ClassWriter writer = new ClassWriter(original, 0);
        original.accept(writer, 0);
        helpers.accept(new ClassVisitor(Opcodes.ASM9) {
            @Override
            public MethodVisitor visitMethod(int access, String name, String desc,
                                             String signature, String[] exceptions) {
                if ("<init>".equals(name)) return null;
                if (!name.startsWith("rugatk") || (access & Opcodes.ACC_STATIC) == 0) {
                    throw new IllegalArgumentException("Unexpected threshold transport method " + name);
                }
                int flags = Opcodes.ACC_PRIVATE | Opcodes.ACC_STATIC | Opcodes.ACC_SYNTHETIC;
                MethodVisitor body = writer.visitMethod(flags, name, desc, signature, exceptions);
                return new MethodVisitor(Opcodes.ASM9, body) {
                    @Override
                    public void visitMethodInsn(int opcode, String owner, String method,
                                                String type, boolean itf) {
                        String declaringClass = helpers.getClassName().equals(owner)
                                ? original.getClassName() : owner;
                        super.visitMethodInsn(opcode, declaringClass, method, type, itf);
                    }
                };
            }
        }, 0);
        writer.visitEnd();
        Files.write(target, writer.toByteArray());
    }
}
