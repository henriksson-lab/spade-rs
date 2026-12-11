// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::rc::Rc;

pub type NodeRef<T> = Rc<Node<T>>;

pub struct Node<T> {
    data: T,
    parent: Option<NodeRef<T>>,
}

impl<T> Node<T> {
    pub fn make_child(data: T, parent: Option<NodeRef<T>>) -> NodeRef<T> {
        Rc::new(Self { data, parent })
    }

    pub fn child(self: &Rc<Self>, data: T) -> NodeRef<T> {
        Self::make_child(data, Some(Rc::clone(self)))
    }

    pub fn parent(&self) -> Option<&NodeRef<T>> {
        self.parent.as_ref()
    }

    pub fn data(&self) -> &T {
        &self.data
    }

    pub fn data_mut(&mut self) -> &mut T {
        &mut self.data
    }

    pub fn is_root(&self) -> bool {
        self.parent.is_none()
    }
}

impl<T: Clone> Node<T> {
    pub fn collect(&self) -> Vec<T> {
        let mut result = Vec::new();
        let mut node = Some(self);
        while let Some(current) = node {
            result.push(current.data.clone());
            node = current.parent.as_deref();
        }
        result
    }
}

pub fn make_root<T>(data: T) -> NodeRef<T> {
    Node::make_child(data, None)
}
