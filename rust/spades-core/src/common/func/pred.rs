// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::Arc;

pub trait AbstractPredicate<T> {
    fn check(&self, value: T) -> bool;

    fn call(&self, value: T) -> bool {
        self.check(value)
    }
}

pub struct TypedPredicate<'a, T> {
    predicate: Arc<dyn Fn(T) -> bool + Send + Sync + 'a>,
}

impl<T> Clone for TypedPredicate<'_, T> {
    fn clone(&self) -> Self {
        Self {
            predicate: Arc::clone(&self.predicate),
        }
    }
}

impl<'a, T> TypedPredicate<'a, T> {
    pub fn new(predicate: impl Fn(T) -> bool + Send + Sync + 'a) -> Self {
        Self {
            predicate: Arc::new(predicate),
        }
    }

    pub fn call(&self, value: T) -> bool {
        (self.predicate)(value)
    }
}

pub struct AlwaysTrueOperator;

impl AlwaysTrueOperator {
    pub fn call<T>(&self, _: T) -> bool {
        true
    }
}

pub struct AlwaysFalseOperator;

impl AlwaysFalseOperator {
    pub fn call<T>(&self, _: T) -> bool {
        false
    }
}

pub struct AndOperator<'a, T> {
    lhs: TypedPredicate<'a, T>,
    rhs: TypedPredicate<'a, T>,
}

impl<'a, T: Clone> AndOperator<'a, T> {
    pub fn new(lhs: TypedPredicate<'a, T>, rhs: TypedPredicate<'a, T>) -> Self {
        Self { lhs, rhs }
    }

    pub fn call(&self, value: T) -> bool {
        self.lhs.call(value.clone()) && self.rhs.call(value)
    }
}

pub struct OrOperator<'a, T> {
    lhs: TypedPredicate<'a, T>,
    rhs: TypedPredicate<'a, T>,
}

impl<'a, T: Clone> OrOperator<'a, T> {
    pub fn new(lhs: TypedPredicate<'a, T>, rhs: TypedPredicate<'a, T>) -> Self {
        Self { lhs, rhs }
    }

    pub fn call(&self, value: T) -> bool {
        self.lhs.call(value.clone()) || self.rhs.call(value)
    }
}

pub struct NotOperator<'a, T> {
    predicate: TypedPredicate<'a, T>,
}

impl<'a, T> NotOperator<'a, T> {
    pub fn new(predicate: TypedPredicate<'a, T>) -> Self {
        Self { predicate }
    }

    pub fn call(&self, value: T) -> bool {
        !self.predicate.call(value)
    }
}

pub fn and<'a, T: Clone + 'a>(
    lhs: impl Fn(T) -> bool + Send + Sync + 'a,
    rhs: impl Fn(T) -> bool + Send + Sync + 'a,
) -> TypedPredicate<'a, T> {
    let operator = AndOperator::new(TypedPredicate::new(lhs), TypedPredicate::new(rhs));
    TypedPredicate::new(move |value| operator.call(value))
}

pub fn or<'a, T: Clone + 'a>(
    lhs: impl Fn(T) -> bool + Send + Sync + 'a,
    rhs: impl Fn(T) -> bool + Send + Sync + 'a,
) -> TypedPredicate<'a, T> {
    let operator = OrOperator::new(TypedPredicate::new(lhs), TypedPredicate::new(rhs));
    TypedPredicate::new(move |value| operator.call(value))
}

pub fn not<'a, T: 'a>(predicate: impl Fn(T) -> bool + Send + Sync + 'a) -> TypedPredicate<'a, T> {
    let operator = NotOperator::new(TypedPredicate::new(predicate));
    TypedPredicate::new(move |value| operator.call(value))
}

pub fn always_true<T>() -> TypedPredicate<'static, T> {
    TypedPredicate::new(move |value| AlwaysTrueOperator.call(value))
}

pub fn always_false<T>() -> TypedPredicate<'static, T> {
    TypedPredicate::new(move |value| AlwaysFalseOperator.call(value))
}

pub fn combine_callbacks<'a, T: Clone>(
    first: Option<&'a dyn Fn(T)>,
    second: Option<&'a dyn Fn(T)>,
) -> impl Fn(T) + 'a
where
    T: 'a,
{
    move |value| {
        if let Some(first) = first {
            first(value.clone());
        }
        if let Some(second) = second {
            second(value);
        }
    }
}
