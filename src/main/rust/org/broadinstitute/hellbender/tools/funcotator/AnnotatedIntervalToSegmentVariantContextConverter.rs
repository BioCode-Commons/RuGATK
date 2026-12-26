use super::{AnnotatedInterval, HtsResult, ReferenceContext};
use rupicard_jdk::java::lang::j_str::JStr;
use rupicard_jdk::java::util::hash_map::StringValueMap;
pub(super) struct Segment<'a> {
    pub record: &'a AnnotatedInterval,
    pub reference: char,
    pub alternate: &'static str,
    pub fields: Vec<(String, String)>,
}
impl Segment<'_> {
    pub(super) fn field(&self, name: &str) -> &str {
        self.fields.iter().find(|(k, _)| k == name)
            .map_or("", |(_, value)| value.as_str())
    }

    pub(super) fn diagnostic(&self) -> String {
        let mut attrs = self
            .fields
            .iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>();
        attrs.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        format!(
            "[VC null @ {}:{}-{} Q. of type=SYMBOLIC alleles=[{}*, {}] attr={{{}}} GT=[] filters=",
            self.record.getContig(),
            self.record.getStart(),
            self.record.getEnd(),
            self.reference,
            self.alternate,
            attrs.join(", ")
        )
    }
}

fn retrieveCall(record: &AnnotatedInterval) -> Option<&str> {
    ["CALL", "Segment_Call", "Call"]
        .iter()
        .find_map(|&name| record.getAnnotationValue(&JStr::from(name)))
}
fn convertActualSegCallToAllele(call: Option<&str>) -> &'static str {
    match call {
        Some("-") => "<DEL>",
        Some("+") => "<INS>",
        Some("0") => "<COPY_NEUTRAL>",
        _ => "<*>",
    }
}
pub(super) fn convert<'a>(
    record: &'a AnnotatedInterval,
    reference: &mut ReferenceContext,
) -> HtsResult<Segment<'a>> {
    let base = reference.getBase(record.getContig(), record.getStart())?;
    // Attribute insertion starts with END, followed by the input's
    // SortedMap. FuncotateSegments later iterates this map BEFORE it
    // translates column aliases. That order breaks ties in the new map.
    let end_key = JStr::from("END");
    let end_value = record.getEnd().to_string();
    let mut input = StringValueMap::default();
    input.put(Some(end_key.clone()), (&end_key, &end_value));
    for (key, value) in record.getAnnotations() {
        input.put(Some(key.clone()), (key, value));
    }
    let fields = input.values().map(|&(key, value)| {
        (key.to_string_lossy(), value.clone())
    }).collect();
    Ok(Segment {
        record,
        reference: base as char,
        alternate: convertActualSegCallToAllele(retrieveCall(record)),
        fields,
    })
}
