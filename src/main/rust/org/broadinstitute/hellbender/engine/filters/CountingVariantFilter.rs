//! State and reporting for GATK's nested counting filters.
#![allow(non_snake_case)]
use crate::{
    variant_filter::VariantFilter,
    variant_filter_library::{VariantFilterLibrary, ALLOW_ALL_VARIANTS},
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use std::{cell::Cell, rc::Rc};

#[derive(Clone)]
pub struct CountingVariantFilter(Rc<State>);
struct State {
    filteredCount: Cell<i64>,
    delegate: Delegate,
}
/// A named predicate held by the counting filter. The name follows Java Class.getSimpleName().
#[derive(Clone)]
pub enum NamedVariantFilter {
    Builtin(VariantFilterLibrary),
    Custom(String, Rc<dyn VariantFilter>),
}
impl From<VariantFilterLibrary> for NamedVariantFilter {
    fn from(filter: VariantFilterLibrary) -> Self {
        Self::Builtin(filter)
    }
}
enum Delegate {
    Leaf(NamedVariantFilter),
    And(CountingVariantFilter, CountingVariantFilter),
    Or(CountingVariantFilter, CountingVariantFilter),
    Not(CountingVariantFilter),
}
impl CountingVariantFilter {
    fn with(delegate: Delegate) -> Self {
        Self(Rc::new(State {
            filteredCount: Cell::new(0),
            delegate,
        }))
    }
    pub fn new(filter: impl Into<NamedVariantFilter>) -> Self {
        Self::with(Delegate::Leaf(filter.into()))
    }
    pub fn from_named(name: String, filter: impl VariantFilter + 'static) -> Self {
        Self::new(NamedVariantFilter::Custom(name, Rc::new(filter)))
    }
    pub fn fromList(variantFilters: Option<&[NamedVariantFilter]>) -> Self {
        let mut filters = variantFilters
            .unwrap_or_default()
            .iter()
            .cloned()
            .map(Self::new);
        match filters.next() {
            None => Self::new(ALLOW_ALL_VARIANTS),
            Some(first) => filters.fold(first, |a, b| a.and(&b)),
        }
    }
    pub fn getFilteredCount(&self) -> i64 {
        self.0.filteredCount.get()
    }
    pub fn resetFilteredCount(&self) {
        self.0.filteredCount.set(0);
        // Only the binary subclasses override resetFilteredCount. A
        // negation resets its own count and preserves its delegate's count.
        if let Delegate::And(lhs, rhs) | Delegate::Or(lhs, rhs) = &self.0.delegate {
            lhs.resetFilteredCount();
            rhs.resetFilteredCount();
        }
    }
    pub fn getName(&self) -> String {
        match &self.0.delegate {
            Delegate::Leaf(NamedVariantFilter::Builtin(f)) => f.name().to_owned(),
            Delegate::Leaf(NamedVariantFilter::Custom(n, _)) => n.clone(),
            Delegate::And(l, r) => format!("({} AND {})", l.getName(), r.getName()),
            Delegate::Or(l, r) => format!("({} OR {})", l.getName(), r.getName()),
            Delegate::Not(f) => format!("Not {}", f.getName()),
        }
    }
    pub fn getSummaryLine(&self) -> String {
        self.getSummaryLineForLevel(0)
    }
    fn getIndentString(indentLevel: i32) -> String {
        "  ".repeat(indentLevel.max(0) as usize)
    }
    fn getSummaryLineForLevel(&self, indentLevel: i32) -> String {
        let n = self.getFilteredCount();
        if n == 0 {
            return format!("No variants filtered by: {}", self.getName());
        }
        let indent = Self::getIndentString(indentLevel);
        if let Delegate::And(lhs, rhs) | Delegate::Or(lhs, rhs) = &self.0.delegate {
            let mut summary = format!("{indent}{n} variant(s) filtered by: {}\n", self.getName());
            for child in [lhs, rhs] {
                if child.getFilteredCount() > 0 {
                    summary.push_str(&indent);
                    summary.push_str(&child.getSummaryLineForLevel(indentLevel.wrapping_add(1)));
                }
            }
            summary
        } else {
            format!("{indent}{n} variant(s) filtered by: {} \n", self.getName())
        }
    }
    pub fn and(&self, other: &Self) -> Self {
        Self::with(Delegate::And(self.clone(), other.clone()))
    }
    pub fn or(&self, other: &Self) -> Self {
        Self::with(Delegate::Or(self.clone(), other.clone()))
    }
    pub fn negate(&self) -> Self {
        Self::with(Delegate::Not(self.clone()))
    }
    pub fn test(&self, vc: &VariantContext) -> bool {
        let accept = match &self.0.delegate {
            Delegate::Leaf(NamedVariantFilter::Builtin(f)) => f.test(vc),
            Delegate::Leaf(NamedVariantFilter::Custom(_, f)) => f.test(vc),
            Delegate::And(l, r) => l.test(vc) && r.test(vc),
            Delegate::Or(l, r) => l.test(vc) || r.test(vc),
            Delegate::Not(f) => !f.test(vc),
        };
        if !accept {
            self.0
                .filteredCount
                .set(self.getFilteredCount().wrapping_add(1));
        }
        accept
    }
}

impl VariantFilter for CountingVariantFilter {
    fn test(&self, vc: &VariantContext) -> bool {
        CountingVariantFilter::test(self, vc)
    }
}
