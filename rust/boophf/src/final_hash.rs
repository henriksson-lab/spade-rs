use std::collections::HashMap;

use crate::{HashPair, internal_hash};

// Default libstdc++ unordered_map growth, measured with the compiler used by
// the pinned native build. Checkpoint readers do not depend on this order.
const GNU_BUCKET_COUNTS: &[u64] = &[
    13,
    29,
    59,
    127,
    257,
    541,
    1109,
    2357,
    5087,
    10273,
    20753,
    42043,
    85229,
    172933,
    351061,
    712697,
    1447153,
    2938679,
    5967347,
    12117689,
    24607243,
    49969847,
    101473717,
    206062531,
    418451333,
    849749479,
    1725587117,
    3504151727,
    8589934583,
    25769803693,
    68719476731,
    206158430123,
    412316860387,
    1099511627689,
    2199023255531,
    4398046511093,
    13194139533241,
    26388279066581,
    52776558133177,
    105553116266399,
    211106232532861,
    562949953421231,
    1125899906842597,
    4503599627370449,
    18014398509481951,
];

#[derive(Default)]
struct Buckets {
    groups: Vec<Vec<HashPair>>,
    positions: HashMap<u64, usize>,
}

impl Buckets {
    fn insert(&mut self, hash: HashPair, count: u64) {
        let bucket = (internal_hash(hash) as usize) as u64 % count;
        let index = *self.positions.entry(bucket).or_insert_with(|| {
            let index = self.groups.len();
            self.groups.push(Vec::new());
            index
        });
        self.groups[index].push(hash);
    }

    fn iter(&self) -> impl Iterator<Item = HashPair> + '_ {
        self.groups
            .iter()
            .rev()
            .flat_map(|group| group.iter().rev().copied())
    }
}

/// Native unique entries enter at the front of their existing bucket, or
/// start a bucket at the front of iteration. Rehash traverses the old order.
pub(crate) fn gnu_archive_order(insertion_order: &[HashPair]) -> Vec<HashPair> {
    let mut buckets = Buckets::default();
    let mut bucket_count = 0;
    let mut sizes = GNU_BUCKET_COUNTS.iter().copied();
    for (index, &hash) in insertion_order.iter().enumerate() {
        if index as u64 == bucket_count {
            bucket_count = sizes.next().unwrap_or(u64::MAX);
            let mut rehashed = Buckets::default();
            for entry in buckets.iter() {
                rehashed.insert(entry, bucket_count);
            }
            buckets = rehashed;
        }
        buckets.insert(hash, bucket_count);
    }
    buckets.iter().collect()
}
