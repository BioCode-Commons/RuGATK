//! Ordered plugin argument access. Borrow the two lists without constructing
//! a third list on every plugin lookup.
#![allow(non_snake_case)]
pub(crate) trait GATKReadFilterArgumentCollection {
    fn getUserEnabledReadFilterNames(&self) -> &[String];
    fn getUserEnabledInvertedReadFilterNames(&self) -> &[String];
    fn getUserDisabledReadFilterNames(&self) -> &[String];
    fn getDisableToolDefaultReadFilters(&self) -> bool;
    fn getAllUserEnabledReadFilterNames(&self) -> impl Iterator<Item = &String> {
        self.getUserEnabledReadFilterNames()
            .iter()
            .chain(self.getUserEnabledInvertedReadFilterNames())
    }
}
