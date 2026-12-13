// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange};
use crate::common::sequence::range::Range;

#[cfg(feature = "legacy-bwa")]
mod legacy;
#[cfg(not(feature = "legacy-bwa"))]
mod mini;

#[cfg(feature = "legacy-bwa")]
pub use legacy::BwaIndex;
#[cfg(not(feature = "legacy-bwa"))]
pub use mini::BwaIndex;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum AlignmentMode {
    #[default]
    Default,
    Illumina,
    IntraCtg,
    PacBio,
    Ont2D,
    HiC,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum RetainAlignments {
    #[default]
    Default,
    All,
    OnlyPrimary,
    QualityPrimary,
}

impl RetainAlignments {
    fn for_mode(self, mode: AlignmentMode) -> Self {
        match (self, mode) {
            (Self::Default, AlignmentMode::PacBio | AlignmentMode::Ont2D) => Self::All,
            (Self::Default, _) => Self::OnlyPrimary,
            (retain, _) => retain,
        }
    }
}

struct AlignmentRegion {
    ref_id: usize,
    position: usize,
    ref_len: usize,
    query_begin: usize,
    query_end: usize,
    is_reverse: bool,
    primary: bool,
    score: i32,
}

struct MappingOptions {
    seq_len: usize,
    only_simple: bool,
    retain: RetainAlignments,
    score_threshold: i32,
}

fn mostly_in_vertex(ref_begin: usize, ref_end: usize, edge_len: usize, k: usize) -> bool {
    (ref_begin < k && 2 * k > ref_end + ref_begin)
        || (ref_end > edge_len && ref_end + ref_begin > 2 * edge_len)
}

fn get_mapping_path(
    graph: &PositionGraph,
    ids: &[EdgeId],
    alignments: impl IntoIterator<Item = AlignmentRegion>,
    mapping_quality: impl Fn(usize) -> i32,
    options: MappingOptions,
) -> MappingPath<EdgeId> {
    let mut result = MappingPath::default();
    let k = graph.master().k() as usize;
    let is_short = options.seq_len <= k;

    for (index, alignment) in alignments.into_iter().enumerate() {
        if alignment.score < options.score_threshold
            || (options.retain != RetainAlignments::All && !alignment.primary)
        {
            continue;
        }

        let query_len = alignment.query_end - alignment.query_begin;
        let ref_len = alignment.ref_len;
        if is_short {
            if query_len * 2 <= options.seq_len || ref_len * 2 <= options.seq_len {
                continue;
            }
        } else if query_len <= k || ref_len <= k {
            continue;
        }

        let edge = ids[alignment.ref_id];
        let edge_len = graph.edge_length(edge);
        let position = alignment.position;
        let query_begin = alignment.query_begin;
        let (initial_end, mapped_end) = if is_short {
            if position + 1 > edge_len {
                continue;
            }
            (query_begin + 1, position + 1)
        } else {
            (alignment.query_end - k, position + ref_len - k)
        };

        if mostly_in_vertex(position, position + ref_len, edge_len, k) {
            continue;
        }
        if options.retain == RetainAlignments::QualityPrimary && mapping_quality(index) < 20 {
            continue;
        }

        let initial = Range::new(query_begin, initial_end);
        let mapped = Range::new(position, mapped_end);
        let quality = f64::from(alignment.score) / query_len as f64;
        let (edge, mapped) = if alignment.is_reverse {
            (graph.conjugate_edge(edge), mapped.invert(edge_len))
        } else {
            (edge, mapped)
        };
        result.push_back(edge, MappingRange::with_quality(initial, mapped, quality));
        if options.only_simple && result.size() > 1 {
            return MappingPath::default();
        }
    }
    result
}
