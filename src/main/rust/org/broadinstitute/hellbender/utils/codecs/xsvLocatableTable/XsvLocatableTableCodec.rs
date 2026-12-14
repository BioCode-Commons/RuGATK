//! XsvLocatableTableCodec: config selection, header fields and location decoding.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
pub(crate) fn validateInputFileCanBeRead(env: &mut JNIEnv, path: &JObject) -> HtsResult<bool> {
    let opts = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
    let readable = env
        .call_static_method(
            "java/nio/file/Files",
            "isReadable",
            "(Ljava/nio/file/Path;)Z",
            &[path.into()],
        )?
        .z()?;
    Ok(readable
        && !env
            .call_static_method(
                "java/nio/file/Files",
                "isDirectory",
                "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
                &[path.into(), (&opts).into()],
            )?
            .z()?)
}
pub(crate) fn getAndValidateConfigFileContentsOnPath<'j>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    uri: &str,
) -> HtsResult<Option<JObject<'j>>> {
    if !validateInputFileCanBeRead(env, path)? {
        return Ok(None);
    }
    let opts = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
    let input = env
        .call_static_method(
            "java/nio/file/Files",
            "newInputStream",
            "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/InputStream;",
            &[path.into(), (&opts).into()],
        )?
        .l()?;
    let properties = env.new_object("java/util/Properties", "()V", &[])?;
    let loaded = env.call_method(
        &properties,
        "load",
        "(Ljava/io/InputStream;)V",
        &[(&input).into()],
    );
    if loaded.is_err() {
        if env.exception_check()? {
            env.exception_clear()?;
        }
        env.call_method(&input, "close", "()V", &[])?;
        return Err(Failure(
            2,
            format!("Bad input: Unable to read from XSV config file: {uri}"),
        ));
    }
    env.call_method(&input, "close", "()V", &[])?;
    for key in [
        "src_file",
        "version",
        "origin_location",
        "preprocessing_script",
        "contig_column",
        "start_column",
        "end_column",
        "xsv_delimiter",
        "name",
    ] {
        let key = env.new_string(key)?;
        if !env
            .call_method(
                &properties,
                "containsKey",
                "(Ljava/lang/Object;)Z",
                &[(&key).into()],
            )?
            .z()?
        {
            return Ok(None);
        }
    }
    Ok(Some(properties))
}

pub(crate) fn canDecodeFileChecks(
    env: &mut JNIEnv,
    path: &JObject,
    uri: &str,
) -> HtsResult<Option<Config>> {
    let Some(properties) = getAndValidateConfigFileContentsOnPath(env, path, uri)? else {
        return Ok(None);
    };
    let key = env.new_string("src_file")?;
    let value = JString::from(
        env.call_method(
            &properties,
            "getProperty",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )?
        .l()?,
    );
    let raw = env
        .call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "getPath",
            "(Ljava/lang/String;)Ljava/nio/file/Path;",
            &[(&value).into()],
        )?
        .l()?;
    let backing = if env.call_method(&raw, "isAbsolute", "()Z", &[])?.z()? {
        raw
    } else {
        env.call_method(
            path,
            "resolveSibling",
            "(Ljava/lang/String;)Ljava/nio/file/Path;",
            &[(&value).into()],
        )?
        .l()?
    };
    if !validateInputFileCanBeRead(env, &backing)? {
        return Ok(None);
    }
    Ok(Some(Config::from_properties(env, &properties, &backing)?))
}
use crate::{
    feature_codec::{parseInt, Feature},
    index_lines::Lines,
};
use jni::objects::JObjectArray;
pub(crate) struct Config {
    name: String,
    columns: [String; 3],
    delimiter: String,
    preamble: char,
}
impl Config {
    pub(crate) fn from_properties(
        env: &mut JNIEnv,
        props: &JObject,
        backing: &JObject,
    ) -> HtsResult<Self> {
        let mut get = |key: &str| -> HtsResult<String> {
            let key = env.new_string(key)?;
            let v = JString::from(
                env.call_method(
                    props,
                    "getProperty",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&key).into()],
                )?
                .l()?,
            );
            let s: String = env.get_string(&v)?.into();
            Ok(s)
        };
        let name = get("name")?.trim().to_owned();
        let columns = [
            get("contig_column")?.trim().to_owned(),
            get("start_column")?.trim().to_owned(),
            get("end_column")?.trim().to_owned(),
        ];
        let mut delimiter = get("xsv_delimiter")?;
        if delimiter == "\\t" {
            delimiter = "\t".to_owned()
        }
        let input = env
            .call_static_method(
                "htsjdk/samtools/util/IOUtil",
                "openFileForReading",
                "(Ljava/nio/file/Path;)Ljava/io/InputStream;",
                &[backing.into()],
            )?
            .l()?;
        let bytes = jni::objects::JByteArray::from(
            env.call_method(&input, "readNBytes", "(I)[B", &[7.into()])?
                .l()?,
        );
        let bytes = env.convert_byte_array(bytes)?;
        env.call_method(&input, "close", "()V", &[])?;
        Ok(Self {
            name,
            columns,
            delimiter,
            preamble: if bytes == b"@HD\tVN:" { '@' } else { '#' },
        })
    }
}
pub(crate) struct XsvLocatableTableCodec {
    config: Config,
    columns: [usize; 3],
    header: Vec<String>,
    line: usize,
    seen: bool,
}
fn split(env: &mut JNIEnv, line: &str, regex: &str) -> HtsResult<Vec<String>> {
    let text = env.new_string(line)?;
    let regex = env.new_string(regex)?;
    let arr = JObjectArray::from(
        env.call_method(
            &text,
            "split",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[(&regex).into()],
        )?
        .l()?,
    );
    let n = env.get_array_length(&arr)?;
    let mut values = Vec::with_capacity(n as usize);
    for i in 0..n {
        let obj = JString::from(env.get_object_array_element(&arr, i)?);
        let value = env.get_string(&obj)?.into();
        values.push(value);
        env.delete_local_ref(obj)?
    }
    Ok(values)
}
impl XsvLocatableTableCodec {
    pub(crate) fn readActualHeader(
        env: &mut JNIEnv,
        lines: &mut Lines,
        config: Config,
        annotated: bool,
    ) -> HtsResult<Self> {
        let mut preamble = Vec::new();
        let mut n = 0;
        while let Some(line) = lines.take(env)? {
            n += 1;
            if line.starts_with(config.preamble) {
                preamble.push(line);
                continue;
            }
            let raw = split(env, &line, &config.delimiter)?;
            let prefix = if config.name.is_empty() {
                String::new()
            } else {
                format!("{}_", config.name)
            };
            let header: Vec<_> = raw.iter().map(|s| format!("{prefix}{s}")).collect();
            let mut used = std::collections::HashMap::new();
            for (i, k) in header.iter().enumerate() {
                if let Some(p) = used.insert(k, i) {
                    return Err(Failure(3,format!("java.lang.IllegalStateException: Duplicate key {k} (attempted merging values {p} and {i})")));
                }
            }
            let mut columns = [0; 3];
            for (i, choice) in config.columns.iter().enumerate() {
                columns[i] = if !choice.is_empty() && choice.bytes().all(|c| c.is_ascii_digit()) {
                    let idx = choice.parse::<usize>().unwrap_or(usize::MAX);
                    if idx >= header.len() {
                        return Err(Failure(3,format!("java.lang.IndexOutOfBoundsException: Index {idx} out of bounds for length {}",header.len())));
                    }
                    idx
                } else {
                    choice.split(',').find_map(|field|raw.iter().position(|s|s==field)).ok_or_else(||Failure(2,format!("Bad input: Input did not contain any headers from the list: {choice}")))?
                }
            }
            if columns[0] == columns[1] || columns[0] == columns[2] {
                return Err(Failure(2,format!("Bad input: Contig column: {} is the same as start or end column.  Start: {}  End: {}",header[columns[0]],header[columns[1]],header[columns[2]])));
            }
            if annotated && preamble.first().is_some_and(|s| s.starts_with("@HD\tVN:")) {
                crate::count_codec::samHeader(env, &preamble)?;
            }
            return Ok(Self {
                config,
                columns,
                header,
                line: n,
                seen: false,
            });
        }
        Err(Failure(
            2,
            "Bad input: Given file is malformed - does not contain a header!".into(),
        ))
    }
    pub(crate) fn decode(
        &mut self,
        env: &mut JNIEnv,
        line: &str,
        annotated: bool,
    ) -> HtsResult<Option<Feature>> {
        self.line += 1;
        if line.starts_with(self.config.preamble) {
            return Ok(None);
        }
        let mut values = split(env, line, &self.config.delimiter)?;
        if values.is_empty() {
            return Err(Failure(
                2,
                format!(
                    "Bad input: XSV file has a line with no delimiter at line number: {}",
                    self.line
                ),
            ));
        }
        if values.len() != self.header.len() {
            values.resize(self.header.len(), String::new())
        } else if !self.seen && values == self.header {
            return Ok(None);
        }
        self.seen = true;
        let mut int = |i| {
            let value: &String = &values[i];
            parseInt(env,value).map_err(|_|Failure(2,format!("Unknown file is malformed: Could not convert value (For input string: \"{value}\") from input file into a number for Data Source: {}",self.config.name)))
        };
        let [c, s, e] = self.columns;
        let start = int(s)?;
        let end = int(e)?;
        if annotated {
            let x = crate::simple_interval::SimpleInterval::new(Some(&values[c]), start, end)
                .map_err(|e| Failure(3, e.to_string()))?;
            return Ok(Some(x.into()));
        }
        Ok(Some(Feature::new(&values[c], start, end)))
    }
}
