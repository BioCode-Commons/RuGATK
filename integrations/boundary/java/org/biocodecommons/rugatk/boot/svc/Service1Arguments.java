package org.biocodecommons.rugatk.boot.svc;

import java.lang.reflect.Field;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.broadinstitute.barclay.argparser.ArgumentDefinition;
import org.broadinstitute.barclay.argparser.BetaFeature;
import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.CommandLineParser;
import org.broadinstitute.barclay.argparser.CommandLinePluginDescriptor;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.barclay.argparser.ExperimentalFeature;
import org.broadinstitute.barclay.argparser.NamedArgumentDefinition;
import org.broadinstitute.barclay.argparser.TaggedArgument;
import org.broadinstitute.hellbender.cmdline.CommandLineArgumentValidator;
import org.broadinstitute.hellbender.cmdline.CommandLineProgram;
import org.broadinstitute.hellbender.cmdline.PicardCommandLineProgramExecutor;
import org.broadinstitute.hellbender.utils.ClassUtils;
import org.broadinstitute.hellbender.utils.config.ConfigFactory;
import org.biocodecommons.rugatk.boot.Effects;
import org.biocodecommons.rugatk.boot.Handles;
import org.biocodecommons.rugatk.boot.Msg;
import org.biocodecommons.rugatk.boot.Out;
import org.biocodecommons.rugatk.boot.Service;

/**
 * Service family 1, arguments: stock configuration set-up and a stock Barclay parse of the
 * stock tool object. Op numbers and the PARSE response layout are listed in rugatk-core's
 * {@code rugatk/spi/args.rs}. Barclay prints help, usage and argument errors itself.
 */
public final class Service1Arguments implements Service {
    @Override
    public void call(final int op, final long handle, final Msg req, final Out out) throws Throwable {
        switch (op) {
            case 1:
                ConfigFactory.getInstance().initializeConfigurationsFromCommandLineArgs(req.strs(0), req.str(1, 0));
                return;
            case 2:
                instantiate(req.str(0, 0), out);
                return;
            case 3:
                parse((CommandLineProgram) Handles.get((int) handle), req.strs(0), out);
                return;
            case 4: {
                final String usage = ((CommandLineProgram) Handles.get((int) handle)).getUsage();
                out.strs(new String[] {usage}, 1);
                return;
            }
            case 5:
                scan(req.strs(0), out);
                return;
            default:
                throw new Msg.Malformed("arguments op " + op);
        }
    }

    /**
     * The command scan of stock {@code Main.extractCommandLineProgram}, statement for
     * statement: it loads every command class of the packages, which fixes JVM-internal
     * state (class loading order, and with it the order of reflected members) as stock does.
     * Writes the simple-name map in its iteration order: STR simple name, STR class, BOOL
     * Picard program.
     */
    private static void scan(final String[] packageList, final Out out) {
        final ClassFinder classFinder = new ClassFinder();
        for (final String pkg : packageList) {
            classFinder.find(pkg, picard.cmdline.CommandLineProgram.class);
            classFinder.find(pkg, CommandLineProgram.class);
        }
        String missingAnnotationClasses = "";
        final Set<Class<?>> toCheck = classFinder.getClasses();
        final Map<String, Class<?>> simpleNameToClass = new LinkedHashMap<>();
        for (final Class<?> clazz : toCheck) {
            if (clazz.equals(PicardCommandLineProgramExecutor.class) ||
                    clazz.equals(CommandLineArgumentValidator.class)) {
                continue;
            }
            if (ClassUtils.canMakeInstances(clazz)) {
                final CommandLineProgramProperties property = clazz.getAnnotation(CommandLineProgramProperties.class);
                if (null == property) {
                    if (missingAnnotationClasses.isEmpty()) {
                        missingAnnotationClasses += clazz.getSimpleName();
                    } else {
                        missingAnnotationClasses += ", " + clazz.getSimpleName();
                    }
                } else {
                    if (simpleNameToClass.containsKey(clazz.getSimpleName())) {
                        throw new RuntimeException("Simple class name collision: " + clazz.getName());
                    }
                    simpleNameToClass.put(clazz.getSimpleName(), clazz);
                }
            }
        }
        if (!missingAnnotationClasses.isEmpty()) {
            throw new RuntimeException("The following classes are missing the required CommandLineProgramProperties annotation: " + missingAnnotationClasses);
        }
        final Out.Strs names = new Out.Strs();
        final Out.Strs classes = new Out.Strs();
        final Out.Bools picardPrograms = new Out.Bools();
        for (final Map.Entry<String, Class<?>> e : simpleNameToClass.entrySet()) {
            names.add(e.getKey());
            classes.add(e.getValue().getName());
            picardPrograms.add(picard.cmdline.CommandLineProgram.class.isAssignableFrom(e.getValue()));
        }
        out.strs(names);
        out.strs(classes);
        out.bools(picardPrograms);
    }

    @Override
    public void effect(final int code, final Effects.Cursor c) {
        throw new Msg.Malformed("arguments effect " + code);
    }

    private static void instantiate(final String className, final Out out) throws ReflectiveOperationException {
        final Class<?> k = Class.forName(className, false, Service1Arguments.class.getClassLoader());
        final Object tool = k.getDeclaredConstructor().newInstance();
        out.handles(new int[] {Handles.put(tool)}, 1);
        out.bools(new boolean[] {
            tool instanceof picard.cmdline.CommandLineProgram,
            k.getAnnotation(BetaFeature.class) != null,
            k.getAnnotation(ExperimentalFeature.class) != null,
            k.getAnnotation(CommandLineProgramProperties.class) != null,
        }, 4);
    }

    private static final int NULL = 0;
    private static final int BOOL = 1;
    private static final int BYTE = 2;
    private static final int SHORT = 3;
    private static final int CHAR = 4;
    private static final int INT = 5;
    private static final int LONG = 6;
    private static final int FLOAT = 7;
    private static final int DOUBLE = 8;
    private static final int STR = 9;
    private static final int ENUM = 10;
    private static final int OBJECT = 11;

    private static void parse(final CommandLineProgram tool, final String[] argv, final Out out) throws ReflectiveOperationException {
        // CommandLineProgram.parseArgs, without customCommandLineValidation (ported in Rust).
        final CommandLineParser parser = tool.getCommandLineParser();
        // Barclay drops the arguments of plugins that are not enabled from its list when it
        // parses; keep them all (their fields still exist) and report which stayed active.
        final List<ArgumentDefinition> registered = new ArrayList<>();
        if (parser instanceof CommandLineArgumentParser) {
            registered.addAll(((CommandLineArgumentParser) parser).getNamedArgumentDefinitions());
        }
        final boolean ok = parser.parseArguments(System.err, argv);
        final String commandLine = parser.getCommandLine();
        final Field commandLineField = CommandLineProgram.class.getDeclaredField("commandLine");
        commandLineField.setAccessible(true);
        commandLineField.set(tool, commandLine);
        out.tag(ok ? 1 : 0);
        out.strs(new String[] {commandLine}, 1);

        final List<ArgumentDefinition> defs = new ArrayList<>();
        final Set<ArgumentDefinition> active = Collections.newSetFromMap(new IdentityHashMap<>());
        final Map<CommandLinePluginDescriptor<?>, Integer> descriptorIndex = new IdentityHashMap<>();
        final List<CommandLinePluginDescriptor<?>> descriptors = new ArrayList<>();
        if (parser instanceof CommandLineArgumentParser) {
            final CommandLineArgumentParser p = (CommandLineArgumentParser) parser;
            defs.addAll(registered);
            active.addAll(p.getNamedArgumentDefinitions());
            if (p.getPositionalArgumentDefinition() != null) {
                defs.add(p.getPositionalArgumentDefinition());
                active.add(p.getPositionalArgumentDefinition());
            }
            final Field f = CommandLineArgumentParser.class.getDeclaredField("pluginDescriptors");
            f.setAccessible(true);
            final Map<?, ?> map = (Map<?, ?>) f.get(p);
            for (final Object d : map.values()) {
                final CommandLinePluginDescriptor<?> descriptor = (CommandLinePluginDescriptor<?>) d;
                descriptorIndex.put(descriptor, descriptors.size());
                descriptors.add(descriptor);
            }
        }

        final Out.Strs longNames = new Out.Strs();
        final Out.Strs shortNames = new Out.Strs();
        final Out.Strs fields = new Out.Strs();
        final Out.Strs declaring = new Out.Strs();
        final Out.Ints containers = new Out.Ints();
        final Out.Strs containerClasses = new Out.Strs();
        final Out.Strs genericTypes = new Out.Strs();
        final Out.Bools collections = new Out.Bools();
        final Out.Bools set = new Out.Bools();
        final Out.Ints controlling = new Out.Ints();
        final Out.Bools nulls = new Out.Bools();
        final Out.Ints valueOffsets = new Out.Ints();
        final Out.Bytes tags = new Out.Bytes();
        final Out.Longs payloads = new Out.Longs();
        final Out.Strs texts = new Out.Strs();
        final Out.Strs classes = new Out.Strs();
        final Out.Ints handles = new Out.Ints();
        final Out.Strs tagNames = new Out.Strs();
        final Out.Ints attributeOffsets = new Out.Ints();
        final Out.Strs keys = new Out.Strs();
        final Out.Strs values = new Out.Strs();
        final Out.Bools activeColumn = new Out.Bools();
        valueOffsets.add(0);
        attributeOffsets.add(0);

        final Map<Object, Integer> containerHandles = new IdentityHashMap<>();
        for (final ArgumentDefinition def : defs) {
            final Field field = def.getUnderlyingField();
            final Object container = def.getContainingObject();
            if (def instanceof NamedArgumentDefinition) {
                final NamedArgumentDefinition named = (NamedArgumentDefinition) def;
                longNames.add(named.getLongName());
                shortNames.add(named.getShortName());
                set.add(named.getHasBeenSet());
                final CommandLinePluginDescriptor<?> d = named.getDescriptorForControllingPlugin();
                controlling.add(d == null || !descriptorIndex.containsKey(d) ? -1 : descriptorIndex.get(d));
            } else {
                longNames.add(null);
                shortNames.add(null);
                set.add(def.getOriginalCommandLineValues() != null && !def.getOriginalCommandLineValues().isEmpty());
                controlling.add(-1);
            }
            activeColumn.add(active.contains(def));
            fields.add(field.getName());
            declaring.add(field.getDeclaringClass().getName());
            containers.add(containerHandles.computeIfAbsent(container, Handles::put));
            containerClasses.add(container == null ? null : container.getClass().getName());
            genericTypes.add(field.getGenericType().getTypeName());
            collections.add(def.isCollection());
            final Object value = def.getArgumentValue();
            nulls.add(value == null);
            if (def.isCollection() && value instanceof Collection) {
                for (final Object v : (Collection<?>) value) {
                    value(v, tags, payloads, texts, classes, handles, tagNames, attributeOffsets, keys, values);
                }
            } else {
                value(value, tags, payloads, texts, classes, handles, tagNames, attributeOffsets, keys, values);
            }
            valueOffsets.add(tags.n);
        }

        out.strs(longNames);
        out.strs(shortNames);
        out.strs(fields);
        out.strs(declaring);
        out.handles(containers);
        out.strs(containerClasses);
        out.strs(genericTypes);
        out.bools(collections);
        out.bools(set);
        out.i32s(controlling);
        out.bools(nulls);
        out.i32s(valueOffsets);
        out.i8s(tags);
        out.i64s(payloads);
        out.strs(texts);
        out.strs(classes);
        out.handles(handles);
        out.strs(tagNames);
        out.i32s(attributeOffsets);
        out.strs(keys);
        out.strs(values);

        final Out.Strs descriptorClasses = new Out.Strs();
        final Out.Ints resolvedOffsets = new Out.Ints();
        final Out.Strs resolvedClasses = new Out.Strs();
        final Out.Ints resolvedHandles = new Out.Ints();
        resolvedOffsets.add(0);
        for (final CommandLinePluginDescriptor<?> d : descriptors) {
            descriptorClasses.add(d.getClass().getName());
            if (ok) {
                for (final Object plugin : d.getResolvedInstances()) {
                    resolvedClasses.add(plugin.getClass().getName());
                    resolvedHandles.add(Handles.put(plugin));
                }
            }
            resolvedOffsets.add(resolvedClasses.n);
        }
        out.strs(descriptorClasses);
        out.i32s(resolvedOffsets);
        out.strs(resolvedClasses);
        out.handles(resolvedHandles);
        out.bools(activeColumn);
    }

    private static void value(final Object v, final Out.Bytes tags, final Out.Longs payloads, final Out.Strs texts,
                              final Out.Strs classes, final Out.Ints handles, final Out.Strs tagNames,
                              final Out.Ints attributeOffsets, final Out.Strs keys, final Out.Strs values) {
        int tag = OBJECT;
        long payload = 0;
        String text = null;
        String cls = null;
        int handle = 0;
        String tagName = null;
        if (v == null) {
            tag = NULL;
        } else if (v instanceof Boolean) {
            tag = BOOL;
            payload = (Boolean) v ? 1 : 0;
        } else if (v instanceof Byte) {
            tag = BYTE;
            payload = (Byte) v;
        } else if (v instanceof Short) {
            tag = SHORT;
            payload = (Short) v;
        } else if (v instanceof Character) {
            tag = CHAR;
            payload = (Character) v;
        } else if (v instanceof Integer) {
            tag = INT;
            payload = (Integer) v;
        } else if (v instanceof Long) {
            tag = LONG;
            payload = (Long) v;
        } else if (v instanceof Float) {
            tag = FLOAT;
            payload = Float.floatToRawIntBits((Float) v);
        } else if (v instanceof Double) {
            tag = DOUBLE;
            payload = Double.doubleToRawLongBits((Double) v);
        } else if (v instanceof String) {
            tag = STR;
            text = (String) v;
        } else if (v instanceof Enum) {
            tag = ENUM;
            text = ((Enum<?>) v).name();
            cls = ((Enum<?>) v).getDeclaringClass().getName();
        } else {
            text = String.valueOf(v);
            cls = v.getClass().getName();
            handle = Handles.put(v);
            if (v instanceof TaggedArgument) {
                final TaggedArgument t = (TaggedArgument) v;
                tagName = t.getTag();
                final Map<String, String> attributes = t.getTagAttributes();
                if (attributes != null) {
                    for (final Map.Entry<String, String> e : attributes.entrySet()) {
                        keys.add(e.getKey());
                        values.add(e.getValue());
                    }
                }
            }
        }
        tags.add(tag);
        payloads.add(payload);
        texts.add(text);
        classes.add(cls);
        handles.add(handle);
        tagNames.add(tagName);
        attributeOffsets.add(keys.n);
    }
}
