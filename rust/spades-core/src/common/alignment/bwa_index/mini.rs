use std::cell::RefCell;
use std::io;

use minibwa_rs::bwt::mb_bwt_cache;
use minibwa_rs::index::mb_bwt_libsais;
use minibwa_rs::l2bit::{l2b_add_seq, l2b_t};
use minibwa_rs::map_algo::{mb_idx_t, mb_map, mb_tbuf_init, mb_tbuf_t};
use minibwa_rs::options::{MB_F_ADAP, MB_F_PE, MB_F_PRIMARY5, mb_opt_preset, mb_opt_t};

use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::MappingPath;
use crate::common::sequence::sequence::Sequence;

use super::{AlignmentMode, AlignmentRegion, MappingOptions, RetainAlignments, get_mapping_path};

thread_local! {
    static MAPPER_SCRATCH: RefCell<(String, mb_tbuf_t)> =
        RefCell::new((String::new(), mb_tbuf_init(1)));
}

pub struct BwaIndex<'a> {
    graph: &'a PositionGraph,
    memopt: mb_opt_t,
    index: Option<mb_idx_t>,
    ids: Vec<EdgeId>,
    retain: RetainAlignments,
}

impl<'a> BwaIndex<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        mode: AlignmentMode,
        retain: RetainAlignments,
    ) -> io::Result<Self> {
        let retain = retain.for_mode(mode);
        let mut memopt = graph_options(mode);
        if retain == RetainAlignments::All {
            // A zero ratio disables minibwa's secondary-hit trimming.
            memopt.pri_ratio = 0.0;
        }
        let mut index = Self {
            graph,
            memopt,
            index: None,
            ids: Vec::new(),
            retain,
        };
        index.init()?;
        Ok(index)
    }

    fn init(&mut self) -> io::Result<()> {
        self.ids.extend(self.graph.canonical_edges());
        if self.ids.is_empty() {
            return Ok(());
        }

        let mut l2b = l2b_t::default();
        let mut bases = Vec::new();
        let mut seed = 11;
        for &edge in &self.ids {
            let sequence = self.graph.edge_data(edge).nucls();
            let len = sequence.size();
            if len > i32::MAX as usize
                || l2b.tot_len + len as u64
                    > ((usize::MAX - 10_001) as u64 / 2).min(i64::MAX as u64 / 2)
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "graph reference exceeds minibwa length limit",
                ));
            }
            bases.clear();
            bases.extend((0..len).map(|i| sequence.get(i)));
            // Mapping uses numeric contig IDs in graph iteration order.
            l2b_add_seq(&mut l2b, len as u64, &bases, "", None, &mut seed);
        }
        if l2b.tot_len != 0 {
            let mut bwt = mb_bwt_libsais(&l2b, 4, 1, 0, 1)?;
            // A depth-ten cache has over a million entries even for a tiny graph.
            let cache_depth = (l2b.tot_len.ilog2() / 2).clamp(1, 10);
            mb_bwt_cache(&mut bwt, cache_depth as i32);
            self.index = Some(mb_idx_t {
                is_meth: 0,
                l2b,
                bwt,
            });
        }
        Ok(())
    }

    pub fn align_sequence(&self, sequence: &Sequence, only_simple: bool) -> MappingPath<EdgeId> {
        let Some(index) = &self.index else {
            return MappingPath::default();
        };
        let Ok(read_len) = i32::try_from(sequence.size()) else {
            return MappingPath::default();
        };
        if read_len < self.memopt.min_len {
            return MappingPath::default();
        }

        let mut n_hits = 0;
        let mut hits = MAPPER_SCRATCH.with_borrow_mut(|(query, scratch)| {
            query.clear();
            sequence.append_ascii_to(query);
            mb_map(
                &self.memopt,
                index,
                read_len,
                query.as_bytes(),
                0,
                &mut n_hits,
                Some(scratch),
                None,
            )
        });
        hits.truncate(n_hits as usize);
        if self.memopt.flag & MB_F_PRIMARY5 != 0 {
            // Match the graph API's ordering preference for the 5′ primary.
            if let Some(position) = hits.iter().position(|hit| hit.sam_pri() != 0) {
                hits[..=position].rotate_right(1);
            }
        }
        let alignments = hits.iter().map(|hit| AlignmentRegion {
            ref_id: hit.tid as usize,
            position: hit.ts as usize,
            ref_len: (hit.te - hit.ts) as usize,
            query_begin: hit.qs as usize,
            query_end: hit.qe as usize,
            is_reverse: hit.rev() != 0,
            primary: hit.parent == hit.id,
            score: hit.p.as_ref().map_or(0, |extra| extra.dp_score),
        });
        get_mapping_path(
            self.graph,
            &self.ids,
            alignments,
            |i| hits[i].mapq,
            MappingOptions {
                seq_len: sequence.size(),
                only_simple,
                retain: self.retain,
                score_threshold: self.memopt.min_dp_max,
            },
        )
    }
}

fn graph_options(mode: AlignmentMode) -> mb_opt_t {
    let mut options = mb_opt_t::default();
    let long_reads = matches!(mode, AlignmentMode::PacBio | AlignmentMode::Ont2D);
    mb_opt_preset(&mut options, if long_reads { "lr" } else { "sr" });
    options.flag &= !(MB_F_PE | MB_F_ADAP);
    // Keep the units of the legacy graph scores, including their use as
    // normalized path quality in the long-read aligner.
    options.a = 1;
    options.b = 4;
    options.q = 6;
    options.q2 = options.q;
    options.e = 1;
    options.e2 = options.e;
    options.min_chain_score = 19;
    options.min_dp_max = 30;
    options.seed = 42;
    match mode {
        AlignmentMode::Default | AlignmentMode::Illumina => {}
        AlignmentMode::IntraCtg => {
            options.q = 16;
            options.q2 = options.q;
            options.b = 9;
        }
        AlignmentMode::PacBio | AlignmentMode::Ont2D => {
            options.q = 1;
            options.q2 = options.q;
            options.b = 1;
            options.end_bonus = 0;
            options.min_len = 14;
            options.min_chain_score = 40;
            options.mask_level = 1.0;
        }
        AlignmentMode::HiC => {
            options.flag |= MB_F_PRIMARY5;
            options.end_bonus = 0;
        }
    }
    options
}
