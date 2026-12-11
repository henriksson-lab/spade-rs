use std::hash::Hash;

/// A letter and the neighboring positions in a graph or sequence.
pub trait Cursor: Copy + Default + Eq + Hash + Ord {
    type Context: ?Sized;

    fn letter(self, context: &Self::Context) -> u8;
    fn is_empty(self) -> bool;
    fn prev(self, context: &Self::Context) -> Vec<Self>;
    fn next(self, context: &Self::Context) -> Vec<Self>;

    fn next_frame_shift(self, _: &Self::Context) -> Vec<Self> {
        Vec::new()
    }

    fn triplet_form(self) -> Self {
        self
    }
}
