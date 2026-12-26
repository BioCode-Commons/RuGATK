//! Only the read group survives Spark serialization. The parser supplies
//! tile and coordinates in the same signed short fields as the Java class.
#![allow(non_snake_case)]
use rupicard_core::picard::sam::util::physical_location::PhysicalLocation;
use rupicard_jdk::java::lang::throwable::JResult;

pub(crate) struct TransientFieldPhysicalLocation {
    pub(crate) readGroupIndex: i16,
    tile: i16,
    x: i16,
    y: i16,
    libraryId: i16,
}
impl Default for TransientFieldPhysicalLocation {
    fn default() -> Self {
        Self {
            readGroupIndex: -1,
            tile: -1,
            x: -1,
            y: -1,
            libraryId: -1,
        }
    }
}
impl PhysicalLocation for TransientFieldPhysicalLocation {
    fn getReadGroup(&self) -> JResult<i16> {
        Ok(self.readGroupIndex)
    }
    fn setReadGroup(&mut self, read_group: i16) -> JResult<()> {
        self.readGroupIndex = read_group;
        Ok(())
    }
    fn getTile(&self) -> i16 {
        self.tile
    }
    fn setTile(&mut self, tile: i16) {
        self.tile = tile;
    }
    fn getX(&self) -> i32 {
        i32::from(self.x)
    }
    fn setX(&mut self, x: i32) {
        self.x = x as i16;
    }
    fn getY(&self) -> i32 {
        i32::from(self.y)
    }
    fn setY(&mut self, y: i32) {
        self.y = y as i16;
    }
    fn getLibraryId(&self) -> JResult<i16> {
        Ok(self.libraryId)
    }
    fn setLibraryId(&mut self, library_id: i16) -> JResult<()> {
        self.libraryId = library_id;
        Ok(())
    }
}
