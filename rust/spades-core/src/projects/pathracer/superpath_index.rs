// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::HashMap, hash::Hash, ops::Index};

pub fn find_subpath<E: Eq>(subpath: &[E], path: &[E]) -> Option<usize> {
    if subpath.is_empty() {
        Some(0)
    } else {
        path.windows(subpath.len())
            .position(|window| window == subpath)
    }
}

pub fn find_subpaths<E: Eq>(subpath: &[E], path: &[E]) -> Vec<usize> {
    if subpath.is_empty() {
        (0..=path.len()).collect()
    } else {
        path.windows(subpath.len())
            .enumerate()
            .filter_map(|(i, window)| (window == subpath).then_some(i))
            .collect()
    }
}

pub struct SuperpathIndex<E> {
    superpaths: Vec<Vec<E>>,
    edge2paths: HashMap<E, Vec<usize>>,
}

impl<E: Copy + Eq + Hash> SuperpathIndex<E> {
    pub fn new(superpaths: Vec<Vec<E>>) -> Self {
        let mut edge2paths = HashMap::<_, Vec<_>>::new();
        for (i, path) in superpaths.iter().enumerate() {
            for &edge in path {
                edge2paths.entry(edge).or_default().push(i);
            }
        }
        Self {
            superpaths,
            edge2paths,
        }
    }

    pub fn size(&self) -> usize {
        self.superpaths.len()
    }

    pub fn empty(&self) -> bool {
        self.superpaths.is_empty()
    }

    pub fn get(&self, index: usize) -> Option<&[E]> {
        self.superpaths.get(index).map(Vec::as_slice)
    }

    pub fn iter(&self) -> impl Iterator<Item = &[E]> {
        self.superpaths.iter().map(Vec::as_slice)
    }

    pub fn query(&self, query: &[E]) -> Vec<(usize, usize)> {
        let mut result = Vec::new();
        for candidate in self.candidates(query) {
            result.extend(
                find_subpaths(query, &self.superpaths[candidate])
                    .into_iter()
                    .map(|position| (candidate, position)),
            );
        }
        result
    }

    fn candidates(&self, query: &[E]) -> Vec<usize> {
        let (&first, remaining) = query.split_first().expect("nonempty superpath query");
        let mut result = self.indices(first).to_vec();
        for &edge in remaining {
            let mut candidates = self.indices(edge).iter().copied().peekable();
            result.retain(|&id| {
                while candidates.peek().is_some_and(|&candidate| candidate < id) {
                    candidates.next();
                }
                if candidates.peek() == Some(&id) {
                    candidates.next();
                    true
                } else {
                    false
                }
            });
        }
        result
    }

    fn indices(&self, edge: E) -> &[usize] {
        self.edge2paths.get(&edge).map_or(&[], Vec::as_slice)
    }
}

impl<E> Index<usize> for SuperpathIndex<E> {
    type Output = [E];

    fn index(&self, index: usize) -> &Self::Output {
        &self.superpaths[index]
    }
}
