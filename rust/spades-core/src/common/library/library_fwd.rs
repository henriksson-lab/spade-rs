// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use serde::{Deserialize, Serialize};

/// Library type in upstream declaration order. Extender priorities are
/// assigned separately by the path extension pipeline.
#[repr(i32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Deserialize, Serialize)]
pub enum LibraryType {
    #[serde(rename = "single")]
    SingleReads,
    #[serde(rename = "sanger")]
    SangerReads,
    #[serde(rename = "pacbio")]
    PacBioReads,
    #[serde(rename = "nanopore")]
    NanoporeReads,
    #[serde(rename = "paired-end")]
    PairedEnd,
    #[serde(rename = "hq-mate-pairs")]
    HqMatePairs,
    #[serde(rename = "mate-pairs")]
    MatePairs,
    #[serde(rename = "trusted-contigs")]
    TrustedContigs,
    #[serde(rename = "tslr")]
    TslReads,
    #[serde(rename = "clouds10x")]
    Clouds10x,
    #[serde(rename = "path-extend-contigs")]
    PathExtendContigs,
    #[serde(rename = "untrusted-contigs")]
    UntrustedContigs,
    #[serde(rename = "fl-rna")]
    FlRnaReads,
    #[serde(rename = "tell-seq")]
    TellSeqReads,
    #[serde(rename = "assembly-graph")]
    AssemblyGraph,
}

#[repr(i32)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum LibraryOrientation {
    Fr,
    Ff,
    Rf,
    Rr,
    #[default]
    #[serde(skip)]
    Undefined,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
pub struct NoData;
