// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::collections::{HashMap, hash_map::RandomState};

/// A port of the flat hash map specialization using the SPAdes map encoding.
pub type FlatHashMap<K, V, S = RandomState> = HashMap<K, V, S>;

/// A port of the node hash map specialization using the same map encoding.
pub type NodeHashMap<K, V, S = RandomState> = HashMap<K, V, S>;
