// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

/// The owning histogram or the key of its owner in the same index.
/// Resolving a non-owning entry requires a borrow of the owning index.
#[derive(Clone, Debug)]
pub enum StrongWeakPtr<T, K> {
    Strong(Box<T>),
    Weak(K),
}

impl<T, K> StrongWeakPtr<T, K> {
    pub fn owning(&self) -> bool {
        matches!(self, Self::Strong(_))
    }

    pub fn as_owned(&self) -> Option<&T> {
        match self {
            Self::Strong(value) => Some(value),
            Self::Weak(_) => None,
        }
    }

    pub fn as_owned_mut(&mut self) -> Option<&mut T> {
        match self {
            Self::Strong(value) => Some(value),
            Self::Weak(_) => None,
        }
    }
}

pub fn make_sw<T, K>(value: T) -> StrongWeakPtr<T, K> {
    StrongWeakPtr::Strong(Box::new(value))
}
