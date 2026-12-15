//! Common arguments consumed by GATKAnnotationPluginDescriptor.
#![allow(non_snake_case)]
pub trait GATKAnnotationArgumentCollection {
    fn getUserEnabledAnnotationNames(&self) -> &[String];
    fn getUserEnabledAnnotationGroups(&self) -> &[String];
    fn getUserDisabledAnnotationNames(&self) -> &[String];
    fn getDisableToolDefaultAnnotations(&self) -> bool;
    fn getEnableAllAnnotations(&self) -> bool;
}
