// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs;
use std::io::{self, Write};
use std::path::{Component, Path, PathBuf};

use crate::common::utils::perf::serial_time_trace;

const BASE_NAME: &str = "graph_pack";
const CHECKPOINT_FILE: &str = "checkpoint.dat";

pub trait StageContext {
    fn prepare_for_stage(&mut self, stage: Option<&str>) -> io::Result<()>;
    fn load_checkpoint(&mut self, prefix: &Path) -> io::Result<()>;
    fn save_checkpoint(&self, prefix: &Path) -> io::Result<()>;
}

pub trait AssemblyStage<C: StageContext> {
    fn name(&self) -> &str;
    fn id(&self) -> &str;

    fn load(&mut self, context: &mut C, from: &Path, prefix: Option<&str>) -> io::Result<()> {
        let prefix = checkpoint_prefix(from, prefix.unwrap_or(self.id()))?;
        context.load_checkpoint(&prefix)
    }

    fn save(&self, context: &C, to: &Path, prefix: Option<&str>) -> io::Result<()> {
        save_stage_directory(to, prefix.unwrap_or(self.id()), |path| {
            context.save_checkpoint(path)
        })
    }

    fn prepare(&mut self, context: &mut C, stage: Option<&str>) -> io::Result<()> {
        context.prepare_for_stage(stage)
    }

    fn run(
        &mut self,
        context: &mut C,
        started_from: Option<&str>,
        policy: &SavesPolicy,
    ) -> io::Result<()>;

    fn distributed(&self) -> bool {
        false
    }
    fn constant(&self) -> bool {
        false
    }
    fn run_on_load(&self) -> bool {
        false
    }
}

pub(crate) fn checkpoint_name(name: &str) -> io::Result<&str> {
    let mut components = Path::new(name).components();
    if matches!(components.next(), Some(Component::Normal(component)) if component == name)
        && components.next().is_none()
    {
        return Ok(name);
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidInput,
        format!("invalid checkpoint name: {name}"),
    ))
}

pub(crate) fn checkpoint_prefix(directory: &Path, name: &str) -> io::Result<PathBuf> {
    Ok(directory.join(checkpoint_name(name)?).join(BASE_NAME))
}

pub(crate) fn save_stage_directory(
    directory: &Path,
    name: &str,
    save: impl FnOnce(&Path) -> io::Result<()>,
) -> io::Result<()> {
    let name = checkpoint_name(name)?;
    fs::create_dir_all(directory)?;
    let work = tempfile::Builder::new()
        .prefix(".spades-save-")
        .tempdir_in(directory)?;
    let pending = work.path().join("pending");
    let backup = work.path().join("previous");
    let destination = directory.join(name);
    fs::create_dir(&pending)?;
    save(&pending.join(BASE_NAME))?;
    let had_previous = match fs::rename(&destination, &backup) {
        Ok(()) => true,
        Err(error) if error.kind() == io::ErrorKind::NotFound => false,
        Err(error) => return Err(error),
    };
    if let Err(error) = fs::rename(&pending, &destination) {
        if had_previous && let Err(recovery) = fs::rename(&backup, &destination) {
            let preserved = work.keep().join("previous");
            return Err(io::Error::other(format!(
                "{error}; checkpoint recovery failed: {recovery}. Previous save at {}",
                preserved.display()
            )));
        }
        return Err(error);
    }
    Ok(())
}

pub trait StagePhase<C, S> {
    fn name(&self) -> &str;
    fn id(&self) -> &str;
    fn run(
        &mut self,
        context: &mut C,
        storage: &mut S,
        started_from: Option<&str>,
    ) -> io::Result<()>;

    /// Most native construction phases don't implement checkpoint loads.
    fn load(
        &mut self,
        _context: &mut C,
        _storage: &mut S,
        _from: &Path,
        name: &str,
    ) -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!("phase checkpoint cannot be loaded: {name}"),
        ))
    }

    fn save(&self, _context: &C, _storage: &S, _to: &Path, _name: &str) -> io::Result<()> {
        Ok(())
    }

    fn distributed(&self) -> bool {
        false
    }
}

type Initialize<C, S> = dyn FnMut(&mut C, Option<&str>) -> io::Result<S>;
type Finalize<C, S> = dyn FnMut(&mut C, S) -> io::Result<()>;

/// A stage with a shared store initialized for each run. A persistent store
/// can be supplied by the initializer, while a deferred store is created on demand.
pub struct CompositeStage<C, S> {
    name: String,
    id: String,
    init: Box<Initialize<C, S>>,
    fini: Box<Finalize<C, S>>,
    phases: Vec<Box<dyn StagePhase<C, S>>>,
}

impl<C, S> CompositeStage<C, S> {
    pub fn new(
        name: impl Into<String>,
        id: impl Into<String>,
        init: impl FnMut(&mut C, Option<&str>) -> io::Result<S> + 'static,
        fini: impl FnMut(&mut C, S) -> io::Result<()> + 'static,
    ) -> Self {
        Self {
            name: name.into(),
            id: id.into(),
            init: Box::new(init),
            fini: Box::new(fini),
            phases: Vec::new(),
        }
    }

    pub fn add(&mut self, phase: impl StagePhase<C, S> + 'static) -> &mut Self {
        self.phases.push(Box::new(phase));
        self
    }

    pub fn phases(&self) -> &[Box<dyn StagePhase<C, S>>] {
        &self.phases
    }
}

impl<C: StageContext, S> AssemblyStage<C> for CompositeStage<C, S> {
    fn name(&self) -> &str {
        &self.name
    }
    fn id(&self) -> &str {
        &self.id
    }

    fn run(
        &mut self,
        context: &mut C,
        started_from: Option<&str>,
        policy: &SavesPolicy,
    ) -> io::Result<()> {
        let mut storage = (self.init)(context, started_from)?;
        let mut start = 0;
        if let Some((stage_id, phase_id)) = started_from.and_then(|id| id.split_once(':'))
            && stage_id == self.id
        {
            start = self
                .phases
                .iter()
                .position(|phase| phase.id() == phase_id)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid start stage / phase: {stage_id}:{phase_id}"),
                    )
                })?;
            if start > 0 {
                let prev = &mut self.phases[start - 1];
                let id = format!("{}:{}", self.id, prev.id());
                let _scope = serial_time_trace::scope("load phase", &id);
                prev.load(context, &mut storage, policy.load_path(), &id)?;
            }
        }
        for phase in &mut self.phases[start..] {
            {
                let name = phase.name().to_owned();
                let _scope = serial_time_trace::scope(&name, "");
                phase.run(context, &mut storage, started_from)?;
            }
            if policy.enabled_checkpoints(&self.id) {
                let id = format!("{}:{}", self.id, phase.id());
                let _scope = serial_time_trace::scope("save phase", &id);
                phase.save(context, &storage, policy.saves_path(), &id)?;
            }
        }
        (self.fini)(context, storage)
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum Checkpoints {
    #[default]
    None,
    All,
    Last,
    Stage(String),
}

#[derive(Clone, Debug, Default)]
pub struct SavesPolicy {
    checkpoints: Checkpoints,
    saves_path: PathBuf,
    load_path: PathBuf,
}

impl SavesPolicy {
    pub fn new(checkpoints: Checkpoints, saves_path: PathBuf, load_path: Option<PathBuf>) -> Self {
        let load_path = load_path
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| saves_path.clone());
        Self {
            checkpoints,
            saves_path,
            load_path,
        }
    }

    pub fn enabled_any_checkpoint(&self) -> bool {
        self.checkpoints != Checkpoints::None
    }

    pub fn enabled_checkpoints(&self, stage_id: &str) -> bool {
        match &self.checkpoints {
            Checkpoints::None => false,
            Checkpoints::All | Checkpoints::Last => true,
            Checkpoints::Stage(id) => stage_id == id,
        }
    }

    pub fn remove_previous_checkpoint(&self) -> bool {
        self.checkpoints == Checkpoints::Last
    }
    pub fn saves_path(&self) -> &Path {
        &self.saves_path
    }
    pub fn load_path(&self) -> &Path {
        &self.load_path
    }

    pub fn get_last_checkpoint(&self) -> io::Result<Option<String>> {
        let data = match fs::read_to_string(self.saves_path.join(CHECKPOINT_FILE)) {
            Ok(data) => data,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(error),
        };
        Ok(data.split_whitespace().next().map(str::to_owned))
    }

    pub fn update_checkpoint(&self, name: &str) -> io::Result<()> {
        checkpoint_name(name)?;
        let mut marker = tempfile::NamedTempFile::new_in(&self.saves_path)?;
        marker.write_all(name.as_bytes())?;
        marker.as_file().sync_all()?;
        marker
            .persist(self.saves_path.join(CHECKPOINT_FILE))
            .map_err(|error| error.error)?;
        Ok(())
    }
}

pub struct StageManager<C> {
    stages: Vec<Box<dyn AssemblyStage<C>>>,
    saves_policy: SavesPolicy,
}

impl<C: StageContext> StageManager<C> {
    pub fn new(policy: SavesPolicy) -> Self {
        Self {
            stages: Vec::new(),
            saves_policy: policy,
        }
    }
    pub fn saves_policy(&self) -> &SavesPolicy {
        &self.saves_policy
    }
    pub fn stages(&self) -> &[Box<dyn AssemblyStage<C>>] {
        &self.stages
    }

    #[cfg(feature = "mpi")]
    pub(crate) fn stages_mut(&mut self) -> &mut [Box<dyn AssemblyStage<C>>] {
        &mut self.stages
    }

    pub fn add(&mut self, stage: impl AssemblyStage<C> + 'static) -> &mut Self {
        self.stages.push(Box::new(stage));
        self
    }

    fn stage_position(&self, requested: &str) -> Option<usize> {
        let name = requested
            .split_once(':')
            .map_or(requested, |(stage, _)| stage);
        self.stages.iter().position(|stage| stage.id() == name)
    }

    pub(crate) fn prepare_run(
        &mut self,
        context: &mut C,
        start_from: Option<&str>,
    ) -> io::Result<usize> {
        let Some(start_from) = start_from else {
            return Ok(0);
        };
        let mut start = if start_from == "last" {
            if let Some(last) = self.saves_policy.get_last_checkpoint()? {
                self.stage_position(&last).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("unknown checkpoint stage: {last}"),
                    )
                })? + 1
            } else {
                0
            }
        } else {
            self.stage_position(start_from).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid start stage: {start_from}"),
                )
            })?
        };
        let load_path = self.saves_policy.load_path().to_string_lossy();
        let _scope = serial_time_trace::scope("load", &load_path);
        while start > 0 {
            if self.stages[start - 1]
                .load(context, self.saves_policy.load_path(), None)
                .is_ok()
            {
                break;
            }
            start -= 1;
        }
        Ok(start)
    }

    pub fn run(&mut self, context: &mut C, start_from: Option<&str>) -> io::Result<()> {
        let start = self.prepare_run(context, start_from)?;
        let policy = &self.saves_policy;
        for stage in &mut self.stages[..start] {
            if stage.run_on_load() {
                run_stage(stage.as_mut(), context, start_from, None, policy)?;
            }
        }
        for stage in &mut self.stages[start..] {
            run_stage(stage.as_mut(), context, start_from, start_from, policy)?;
            save_stage_if_enabled(stage.as_ref(), context, policy)?;
        }
        Ok(())
    }
}

fn run_stage<C: StageContext>(
    stage: &mut dyn AssemblyStage<C>,
    context: &mut C,
    prepare_from: Option<&str>,
    started_from: Option<&str>,
    policy: &SavesPolicy,
) -> io::Result<()> {
    let name = stage.name().to_owned();
    {
        let _scope = serial_time_trace::scope("prepare", &name);
        stage.prepare(context, prepare_from)?;
    }
    let _scope = serial_time_trace::scope(&name, "");
    stage.run(context, started_from, policy)
}

pub(crate) fn save_stage_if_enabled<C: StageContext>(
    stage: &dyn AssemblyStage<C>,
    context: &C,
    policy: &SavesPolicy,
) -> io::Result<()> {
    if policy.enabled_checkpoints(stage.id()) {
        let saves_path = policy.saves_path().to_string_lossy();
        let _scope = serial_time_trace::scope("save", &saves_path);
        let previous = policy.get_last_checkpoint()?;
        stage.save(context, policy.saves_path(), None)?;
        policy.update_checkpoint(stage.id())?;
        if policy.remove_previous_checkpoint()
            && let Some(previous) = previous
                .as_deref()
                .filter(|previous| *previous != stage.id())
        {
            let path = policy.saves_path().join(checkpoint_name(previous)?);
            match fs::remove_dir_all(path) {
                Ok(()) => {}
                Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                Err(error) => return Err(error),
            }
        }
    }
    Ok(())
}
