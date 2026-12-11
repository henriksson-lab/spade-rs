// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;

pub trait ParameterStorage<Element, Value> {
    fn get_value(&self, element: Element) -> Value;
}

pub struct MapParameterStorage<Element, Value> {
    storage: BTreeMap<Element, Value>,
    default_value: Value,
}

impl<Element: Ord, Value: Clone> MapParameterStorage<Element, Value> {
    pub fn new(default_value: Value) -> Self {
        Self::with_map(BTreeMap::new(), default_value)
    }

    pub fn with_map(storage: BTreeMap<Element, Value>, default_value: Value) -> Self {
        Self {
            storage,
            default_value,
        }
    }

    pub fn from_elements(
        elements: impl IntoIterator<Item = Element>,
        value: Value,
        default_value: Value,
    ) -> Self {
        Self::with_map(
            elements
                .into_iter()
                .map(|element| (element, value.clone()))
                .collect(),
            default_value,
        )
    }
}

impl<Element: Ord, Value: Clone> ParameterStorage<Element, Value>
    for MapParameterStorage<Element, Value>
{
    fn get_value(&self, element: Element) -> Value {
        self.storage
            .get(&element)
            .unwrap_or(&self.default_value)
            .clone()
    }
}

pub struct DecoratorParameterStorage<'a, Element, Value> {
    inner: &'a dyn ParameterStorage<Element, Value>,
}

impl<'a, Element, Value> DecoratorParameterStorage<'a, Element, Value> {
    pub fn new(inner: &'a dyn ParameterStorage<Element, Value>) -> Self {
        Self { inner }
    }

    pub fn get_inner_value(&self, element: Element) -> Value {
        self.inner.get_value(element)
    }
}
