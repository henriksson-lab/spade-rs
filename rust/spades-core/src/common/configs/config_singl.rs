// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

/// Per-run counterpart of the upstream config singleton. Library callers can
/// retain independent, mutable configuration state for each assembly.
pub struct Config<C> {
    inner: Option<C>,
}

impl<C> Default for Config<C> {
    fn default() -> Self {
        Self { inner: None }
    }
}

impl<C> Config<C> {
    pub fn create_instance<S>(
        &mut self,
        source: S,
        load: impl FnOnce(S) -> io::Result<C>,
    ) -> io::Result<()> {
        self.inner = Some(load(source)?);
        Ok(())
    }

    pub fn is_initialized(&self) -> bool {
        self.inner.is_some()
    }

    pub fn get(&self) -> io::Result<&C> {
        self.inner
            .as_ref()
            .ok_or_else(|| io::Error::other("configuration is not initialized"))
    }

    pub fn get_writable(&mut self) -> io::Result<&mut C> {
        self.inner
            .as_mut()
            .ok_or_else(|| io::Error::other("configuration is not initialized"))
    }
}
