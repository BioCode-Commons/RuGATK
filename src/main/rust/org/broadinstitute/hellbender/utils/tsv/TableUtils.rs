//! Shared GATK TSV format and mandatory-column checks.
#![allow(non_snake_case)]
use crate::table_column_collection::TableColumnCollection;
use jni::errors::{Error as JniError, Result as JniResult};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

pub const COLUMN_SEPARATOR: char = '\t';
pub const COLUMN_SEPARATOR_STRING: &str = "\t";
pub const COMMENT_PREFIX: &str = "#";
pub const QUOTE_CHARACTER: char = '"';
pub const QUOTE_STRING: &str = "\"";
pub const ESCAPE_CHARACTER: char = '\\';
pub const ESCAPE_STRING: &str = "\\";
pub const SAMPLE_METADATA_TAG: &str = "SAMPLE";

fn hashSet<'j>(env: &mut JNIEnv<'j>, names: &[&str]) -> JniResult<JObject<'j>> {
    let array = env.new_object_array(names.len() as i32, "java/lang/String", JObject::null())?;
    for (i, name) in names.iter().enumerate() {
        let name = env.auto_local(env.new_string(name)?);
        env.set_object_array_element(&array, i as i32, &name)?;
    }
    let list = env
        .call_static_method(
            "java/util/Arrays",
            "asList",
            "([Ljava/lang/Object;)Ljava/util/List;",
            &[(&array).into()],
        )?
        .l()?;
    env.new_object(
        "java/util/HashSet",
        "(Ljava/util/Collection;)V",
        &[(&list).into()],
    )
}

/// Restore the release HashSet iteration order before rendering the missing names.
fn missingColumnMessage<'j>(env: &mut JNIEnv<'j>, mandatory: &JObject, actual: &JObject) -> JniResult<JString<'j>> {
    let difference = env.call_static_method(
        "org/broadinstitute/hellbender/relocated/com/google/common/collect/Sets", "difference",
        "(Ljava/util/Set;Ljava/util/Set;)Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/Sets$SetView;",
        &[mandatory.into(), actual.into()],
    )?.l()?;
    let separator = env.new_string(", ")?;
    let joined = env.call_static_method("org/apache/commons/lang3/StringUtils", "join",
        "(Ljava/lang/Iterable;Ljava/lang/String;)Ljava/lang/String;", &[(&difference).into(),(&separator).into()])?.l()?;
    let prefix=env.new_string("Bad header in file.  Not all mandatory columns are present.  Missing: ")?;
    Ok(JString::from(env.call_method(prefix,"concat","(Ljava/lang/String;)Ljava/lang/String;", &[(&joined).into()])?.l()?))
}

/// Return Java's original message object to the GATK exception factory at its original caller site.
pub fn checkMandatoryColumnsInJvm<'j>(env: &mut JNIEnv<'j>, columns:&JObject, required:&JObject) -> JniResult<JObject<'j>> {
    let names=env.get_field(required,"names","Ljava/util/List;")?.l()?;
    let index=env.get_field(columns,"indexByName","Ljava/util/Map;")?.l()?;
    let keyset=env.call_method(index,"keySet","()Ljava/util/Set;",&[])?.l()?;
    if env.call_method(&keyset,"containsAll","(Ljava/util/Collection;)Z",&[(&names).into()])?.z()? {
        return Ok(JObject::null());
    }
    let actual=env.get_field(columns,"names","Ljava/util/List;")?.l()?;
    let to_set=|env:&mut JNIEnv<'j>, values:&JObject| env.new_object("java/util/HashSet","(Ljava/util/Collection;)V",&[values.into()]);
    let required=to_set(env,&names)?;
    let actual=to_set(env,&actual)?;
    Ok(missingColumnMessage(env,&required,&actual)?.into())
}

pub fn checkMandatoryColumns<E: From<JniError>>(
    env: &mut JNIEnv,
    columns: &TableColumnCollection,
    mandatoryColumns: &TableColumnCollection,
    formatExceptionFactory: impl FnOnce(String) -> E,
) -> Result<(), E> {
    if columns.containsAll(mandatoryColumns.names()) { return Ok(()); }
    let message = env.with_local_frame(16, |env| -> JniResult<String> {
        let required = hashSet(env, mandatoryColumns.names())?;
        let actual = hashSet(env, columns.names())?;
        let value = missingColumnMessage(env,&required,&actual)?;
        let text = env.get_string(&value)?.into();
        Ok(text)
    })?;
    Err(formatExceptionFactory(message))
}
