// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::io::reads::single_read::SingleRead;

pub type BinId = String;
pub type ContigId = String;
pub type Bins = Vec<BinId>;
pub type BinSet = BTreeSet<BinId>;
pub type ContigAnnotation = (ContigId, Bins);

pub fn get_id(contig: &SingleRead) -> String {
    String::from_utf8_lossy(contig.name()).into_owned()
}

pub fn get_base_id(id: &str) -> Option<&str> {
    let tail = id.strip_prefix("NODE_")?;
    Some(tail.split('_').next().unwrap_or(tail))
}
