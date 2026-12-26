//! LinkedHashMap order: a repeated field replaces its value in place.
use super::metadata::FuncotationMetadata;
use ruhtsjdk::htsjdk::variant::vcf::VCFInfoHeaderLine;
use std::collections::HashMap;

pub(super) struct VcfFuncotationMetadata {
    order: Vec<VCFInfoHeaderLine>,
    by_name: HashMap<String, usize>,
}
impl VcfFuncotationMetadata {
    pub(super) fn create(headers: Vec<VCFInfoHeaderLine>) -> Self {
        let mut by_name = HashMap::with_capacity(headers.len());
        let mut order = Vec::with_capacity(headers.len());
        for line in headers {
            let i = *by_name
                .entry(line.getID().to_owned())
                .or_insert(order.len());
            if i == order.len() {
                order.push(line)
            } else {
                order[i] = line
            }
        }
        Self { order, by_name }
    }
}

impl FuncotationMetadata for VcfFuncotationMetadata {
    fn retrieveHeaderInfo(&self, field_name: &str) -> Option<&VCFInfoHeaderLine> {
        self.by_name.get(field_name).map(|&i| &self.order[i])
    }
    fn retrieveAllHeaderInfo(&self) -> &[VCFInfoHeaderLine] {
        &self.order
    }
}
