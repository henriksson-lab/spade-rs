// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::btree_map;

use crate::common::assembly_graph::core::graph_core::{DataMaster, EdgeId, GraphCore};

use super::index_point::IndexPointTraits;
use super::paired_info::{HistProxy, PairedIndex};
use super::paired_info_buffer::{EdgePair, InnerHistPtr, InnerMap, is_canonical};

type RowKeys<'a, P> = btree_map::Keys<'a, EdgeId, InnerHistPtr<P>>;

pub struct EdgePairIterator<'a, T: IndexPointTraits, M: DataMaster, const FULL: bool> {
    index: &'a PairedIndex<T>,
    graph: &'a GraphCore<M>,
    rows: btree_map::Iter<'a, EdgeId, InnerMap<T::Gapped>>,
    neighbors: Option<(EdgeId, RowKeys<'a, T::Gapped>)>,
}

impl<'a, T: IndexPointTraits, M: DataMaster, const FULL: bool> EdgePairIterator<'a, T, M, FULL> {
    pub fn new(index: &'a PairedIndex<T>, graph: &'a GraphCore<M>) -> Self {
        Self {
            index,
            graph,
            rows: index.data().iter(),
            neighbors: None,
        }
    }
}

impl<'a, T: IndexPointTraits, M: DataMaster, const FULL: bool> Iterator
    for EdgePairIterator<'a, T, M, FULL>
{
    type Item = (EdgePair, HistProxy<'a, T>);

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some((first, neighbors)) = &mut self.neighbors {
                let first = *first;
                if let Some(&second) =
                    neighbors.find(|&&second| FULL || is_canonical(self.graph, (first, second)))
                {
                    return Some(((first, second), self.index.get(self.graph, first, second)));
                }
            }
            let (&first, row) = self.rows.next()?;
            self.neighbors = Some((first, row.keys()));
        }
    }
}

pub fn pairs<'a, T: IndexPointTraits, M: DataMaster>(
    index: &'a PairedIndex<T>,
    graph: &'a GraphCore<M>,
) -> EdgePairIterator<'a, T, M, true> {
    EdgePairIterator::new(index, graph)
}

pub fn half_pairs<'a, T: IndexPointTraits, M: DataMaster>(
    index: &'a PairedIndex<T>,
    graph: &'a GraphCore<M>,
) -> EdgePairIterator<'a, T, M, false> {
    EdgePairIterator::new(index, graph)
}
