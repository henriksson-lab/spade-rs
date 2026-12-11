// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::any::{Any, TypeId};
use std::collections::{HashMap, hash_map::Entry};

const DEFAULT_KEY: &str = "";

struct Record {
    value: Box<dyn Any>,
    invalidated: bool,
}

#[derive(Default)]
struct StorageUnit {
    records: HashMap<String, Record>,
}

impl StorageUnit {
    fn size(&self) -> usize {
        self.records.len()
    }

    fn empty(&self) -> bool {
        self.records.is_empty()
    }

    fn count(&self, key: &str) -> usize {
        usize::from(self.records.contains_key(key))
    }

    fn get_record(&self, key: &str) -> &Record {
        self.records.get(key).expect("missing pack key")
    }

    fn get_record_mut(&mut self, key: &str) -> &mut Record {
        self.records.get_mut(key).expect("missing pack key")
    }

    fn release<T: Any>(&mut self, key: &str) -> Box<T> {
        self.records
            .remove(key)
            .expect("missing pack key")
            .value
            .downcast::<T>()
            .expect("incorrect pack type")
    }

    fn get_const<T: Any>(&self, key: &str) -> &T {
        self.get_record(key)
            .value
            .downcast_ref()
            .expect("incorrect pack type")
    }

    fn get_mutable<T: Any>(&mut self, key: &str) -> &mut T {
        let record = self.get_record_mut(key);
        record.invalidated = true;
        record.value.downcast_mut().expect("incorrect pack type")
    }

    fn erase(&mut self, key: &str) -> usize {
        usize::from(self.records.remove(key).is_some())
    }

    fn acquire<T: Any>(&mut self, key: &str, value: Box<T>) -> &mut T {
        assert!(
            self.count(DEFAULT_KEY) == 0,
            "cannot mix default and named pack keys"
        );
        assert!(
            !key.is_empty() || self.empty(),
            "cannot mix default and named pack keys"
        );
        let Entry::Vacant(record) = self.records.entry(key.to_owned()) else {
            panic!("duplicate pack key");
        };
        record
            .insert(Record {
                value,
                invalidated: true,
            })
            .value
            .downcast_mut()
            .expect("incorrect pack type")
    }

    fn invalidated(&self, key: &str) -> bool {
        self.get_record(key).invalidated
    }

    fn invalidated_mut(&mut self, key: &str) -> &mut bool {
        &mut self.get_record_mut(key).invalidated
    }

    fn reset_invalidated(&mut self, invalidated: bool) {
        for record in self.records.values_mut() {
            record.invalidated = invalidated;
        }
    }
}

/// An owning store indexed first by Rust type and then by a key.
#[derive(Default)]
pub struct Pack {
    storage: HashMap<TypeId, StorageUnit>,
}

impl Pack {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn acquire<T: Any>(&mut self, value: Box<T>) -> &mut T {
        self.acquire_with_key(DEFAULT_KEY, value)
    }

    pub fn acquire_with_key<T: Any>(&mut self, key: &str, value: Box<T>) -> &mut T {
        self.get_or_create_storage_unit::<T>().acquire(key, value)
    }

    pub fn add<T: Any>(&mut self, value: T) -> &mut T {
        self.add_with_key(DEFAULT_KEY, value)
    }

    pub fn add_with_key<T: Any>(&mut self, key: &str, value: T) -> &mut T {
        self.acquire_with_key(key, Box::new(value))
    }

    pub fn emplace<T: Any>(&mut self, make: impl FnOnce() -> T) -> &mut T {
        self.acquire(Box::new(make()))
    }

    pub fn emplace_with_key<T: Any>(&mut self, key: &str, make: impl FnOnce() -> T) -> &mut T {
        self.acquire_with_key(key, Box::new(make()))
    }

    pub fn size_of_type<T: Any>(&self) -> usize {
        self.size_for_type(TypeId::of::<T>())
    }

    pub fn size(&self) -> usize {
        self.storage.values().map(StorageUnit::size).sum()
    }

    pub fn get<T: Any>(&self) -> &T {
        self.get_with_key(DEFAULT_KEY)
    }

    pub fn get_with_key<T: Any>(&self, key: &str) -> &T {
        self.get_storage_unit::<T>().get_const(key)
    }

    pub fn get_mutable<T: Any>(&mut self) -> &mut T {
        self.get_mutable_with_key(DEFAULT_KEY)
    }

    pub fn get_mutable_with_key<T: Any>(&mut self, key: &str) -> &mut T {
        self.get_storage_unit_mut::<T>().get_mutable(key)
    }

    pub fn release<T: Any>(&mut self) -> Box<T> {
        self.release_with_key(DEFAULT_KEY)
    }

    pub fn release_with_key<T: Any>(&mut self, key: &str) -> Box<T> {
        let storage = self.get_storage_unit_mut::<T>();
        let value = storage.release(key);
        if storage.empty() {
            self.erase_type::<T>();
        }
        value
    }

    pub fn empty(&self) -> bool {
        self.storage.is_empty()
    }

    pub fn clear(&mut self) -> usize {
        self.erase()
    }

    pub fn count<T: Any>(&self) -> usize {
        self.count_with_key::<T>(DEFAULT_KEY)
    }

    pub fn count_with_key<T: Any>(&self, key: &str) -> usize {
        self.count_for_type(TypeId::of::<T>(), key)
    }

    pub fn erase(&mut self) -> usize {
        let size = self.size();
        self.storage.clear();
        size
    }

    pub fn erase_type<T: Any>(&mut self) -> usize {
        self.erase_for_type(TypeId::of::<T>())
    }

    pub fn erase_with_key<T: Any>(&mut self, key: &str) -> usize {
        self.erase_key_for_type(TypeId::of::<T>(), key)
    }

    pub fn invalidated<T: Any>(&self) -> bool {
        self.invalidated_with_key::<T>(DEFAULT_KEY)
    }

    pub fn invalidated_with_key<T: Any>(&self, key: &str) -> bool {
        self.get_storage_unit::<T>().invalidated(key)
    }

    pub fn invalidated_mut<T: Any>(&mut self) -> &mut bool {
        self.invalidated_mut_with_key::<T>(DEFAULT_KEY)
    }

    pub fn invalidated_mut_with_key<T: Any>(&mut self, key: &str) -> &mut bool {
        self.get_storage_unit_mut::<T>().invalidated_mut(key)
    }

    pub fn reset_type_invalidated<T: Any>(&mut self, invalidated: bool) {
        self.reset_invalidated_for_type(TypeId::of::<T>(), invalidated);
    }

    pub fn reset_invalidated(&mut self, invalidated: bool) {
        for storage in self.storage.values_mut() {
            storage.reset_invalidated(invalidated);
        }
    }

    pub fn ntypes(&self) -> usize {
        self.storage.len()
    }

    fn size_for_type(&self, type_id: TypeId) -> usize {
        self.storage.get(&type_id).map_or(0, StorageUnit::size)
    }

    fn count_for_type(&self, type_id: TypeId, key: &str) -> usize {
        self.storage
            .get(&type_id)
            .map_or(0, |storage| storage.count(key))
    }

    fn erase_for_type(&mut self, type_id: TypeId) -> usize {
        // Upstream reports the default-key count while removing all keys of the type.
        let count = self.count_for_type(type_id, DEFAULT_KEY);
        self.storage.remove(&type_id);
        count
    }

    fn erase_key_for_type(&mut self, type_id: TypeId, key: &str) -> usize {
        let Some(storage) = self.storage.get_mut(&type_id) else {
            return 0;
        };
        let count = storage.erase(key);
        if storage.empty() {
            self.erase_for_type(type_id);
        }
        count
    }

    fn reset_invalidated_for_type(&mut self, type_id: TypeId, invalidated: bool) {
        if let Some(storage) = self.storage.get_mut(&type_id) {
            storage.reset_invalidated(invalidated);
        }
    }

    fn get_or_create_storage_unit<T: Any>(&mut self) -> &mut StorageUnit {
        self.storage.entry(TypeId::of::<T>()).or_default()
    }

    fn get_storage_unit<T: Any>(&self) -> &StorageUnit {
        self.storage
            .get(&TypeId::of::<T>())
            .expect("missing pack type")
    }

    fn get_storage_unit_mut<T: Any>(&mut self) -> &mut StorageUnit {
        self.storage
            .get_mut(&TypeId::of::<T>())
            .expect("missing pack type")
    }
}
