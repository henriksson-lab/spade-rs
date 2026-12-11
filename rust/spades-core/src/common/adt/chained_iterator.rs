// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

/// Traverses the sections in the order they were joined.
#[derive(Clone)]
pub struct ChainedIterator<I> {
    sections: Vec<I>,
    section: usize,
}

impl<I> ChainedIterator<I> {
    pub fn new(iter: I) -> Self {
        Self {
            sections: vec![iter],
            section: 0,
        }
    }

    pub fn join(&mut self, iter: I) {
        self.sections.push(iter);
    }
}

impl<I: Iterator> Iterator for ChainedIterator<I> {
    type Item = I::Item;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(section) = self.sections.get_mut(self.section) {
            if let Some(item) = section.next() {
                return Some(item);
            }
            self.section += 1;
        }
        None
    }
}
