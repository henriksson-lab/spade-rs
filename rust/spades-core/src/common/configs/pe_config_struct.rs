// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::BTreeMap, io, path::PathBuf};

use super::config_common::{InfoTree, InfoValue, load};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ScaffoldingMode {
    Old,
    V2015,
    Combined,
    OldPe2015,
    #[default]
    Undefined,
}

impl InfoValue for ScaffoldingMode {
    fn from_info(value: &str) -> Option<Self> {
        match value {
            "old" => Some(Self::Old),
            "2015" => Some(Self::V2015),
            "combined" => Some(Self::Combined),
            "old_pe_2015" => Some(Self::OldPe2015),
            _ => None,
        }
    }
}

pub fn is_scaffolder_2015_enabled(mode: ScaffoldingMode) -> bool {
    matches!(
        mode,
        ScaffoldingMode::OldPe2015 | ScaffoldingMode::V2015 | ScaffoldingMode::Combined
    )
}

pub fn is_old_pe_enabled(mode: ScaffoldingMode) -> bool {
    matches!(
        mode,
        ScaffoldingMode::OldPe2015 | ScaffoldingMode::Old | ScaffoldingMode::Combined
    )
}

pub fn string_to_vector(value: &str) -> Vec<String> {
    value
        .split(' ')
        .filter(|word| !word.is_empty())
        .map(str::to_owned)
        .collect()
}

macro_rules! options {
    ($name:ident { $($field:ident: $type:ty => $key:literal),* $(,)? }) => {
        #[derive(Clone, Copy, Debug, Default)]
        pub struct $name {
            $(pub $field: $type,)*
        }

        impl $name {
            pub fn load(&mut self, tree: &InfoTree, complete: bool) -> io::Result<()> {
                $(load(&mut self.$field, tree, $key, complete)?;)*
                Ok(())
            }
        }
    }
}

options!(OutputParamsT {
    write_overlapped_paths: bool => "write_overlaped_paths",
    write_paths: bool => "write_paths",
});

impl OutputParamsT {
    pub fn disable_all(&mut self) {
        self.write_overlapped_paths = false;
        self.write_paths = false;
    }
}

options!(VisualizeParamsT {
    print_overlapped_paths: bool => "print_overlaped_paths",
    print_paths: bool => "print_paths",
});

impl VisualizeParamsT {
    pub fn disable_all(&mut self) {
        self.print_overlapped_paths = false;
        self.print_paths = false;
    }
}

options!(OverlapRemovalOptionsT {
    enabled: bool => "enabled",
    end_start_only: bool => "end_start_only",
    cut_all: bool => "cut_all",
});

options!(SimpleCoverageResolver {
    enabled: bool => "enabled",
    coverage_margin: f64 => "coverage_margin",
    min_upper_coverage: f64 => "min_upper_coverage",
    max_coverage_variation: f64 => "max_coverage_variation",
});

options!(ExtensionOptionsT {
    priority_coeff: f64 => "priority_coeff",
    weight_threshold: f64 => "weight_threshold",
    single_threshold: f64 => "single_threshold",
    max_repeat_length: usize => "max_repeat_length",
});

#[derive(Clone, Copy, Debug, Default)]
pub struct ScaffolderOptionsT {
    pub enabled: bool,
    pub cutoff: i32,
    pub hard_cutoff: i32,
    pub rel_cov_cutoff: f64,
    pub sum_threshold: f64,
    pub cluster_info: bool,
    pub cl_threshold: f64,
    pub use_la_gap_joiner: bool,
    pub min_gap_score: f64,
    pub max_can_overlap: f64,
    pub short_overlap: i32,
    pub artificial_gap: usize,
    pub min_overlap_length: usize,
    pub flank_multiplication_coefficient: f64,
    pub flank_addition_coefficient: i32,
    pub var_coeff: f64,
    pub basic_overlap_coeff: f64,
    pub min_overlap_for_rna_scaffolding: Option<i32>,
}

impl ScaffolderOptionsT {
    pub fn load(&mut self, tree: &InfoTree, complete: bool) -> io::Result<()> {
        load(&mut self.enabled, tree, "enabled", complete)?;
        load(&mut self.cutoff, tree, "cutoff", complete)?;
        load(&mut self.hard_cutoff, tree, "hard_cutoff", complete)?;
        load(&mut self.rel_cov_cutoff, tree, "rel_cov_cutoff", complete)?;
        load(&mut self.sum_threshold, tree, "sum_threshold", complete)?;
        load(&mut self.cluster_info, tree, "cluster_info", complete)?;
        load(&mut self.cl_threshold, tree, "cl_threshold", complete)?;
        load(
            &mut self.use_la_gap_joiner,
            tree,
            "use_la_gap_joiner",
            complete,
        )?;
        load(&mut self.min_gap_score, tree, "min_gap_score", complete)?;
        load(&mut self.max_can_overlap, tree, "max_can_overlap", complete)?;
        load(&mut self.short_overlap, tree, "short_overlap", complete)?;
        load(&mut self.artificial_gap, tree, "artificial_gap", complete)?;
        load(
            &mut self.min_overlap_length,
            tree,
            "min_overlap_length",
            complete,
        )?;
        load(
            &mut self.flank_multiplication_coefficient,
            tree,
            "flank_multiplication_coefficient",
            complete,
        )?;
        load(
            &mut self.flank_addition_coefficient,
            tree,
            "flank_addition_coefficient",
            complete,
        )?;
        load(&mut self.var_coeff, tree, "var_coeff", complete)?;
        load(
            &mut self.basic_overlap_coeff,
            tree,
            "basic_overlap_coeff",
            complete,
        )?;

        if let Some(value) = tree.get_optional("min_overlap_for_rna_scaffolding")? {
            if self.min_overlap_for_rna_scaffolding.is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "min_overlap_for_rna_scaffolding can be loaded only once",
                ));
            }
            self.min_overlap_for_rna_scaffolding = Some(value);
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct PathFiltrationT {
    pub enabled: bool,
    pub min_length: usize,
    pub rel_cutoff: f64,
    pub isolated_min_length: usize,
    pub isolated_min_cov: f64,
    pub rel_isolated_cutoff: f64,
    pub min_length_for_low_covered: usize,
    pub rel_low_covered_cutoff: f64,
    pub min_coverage: f64,
}

impl PathFiltrationT {
    pub fn load(&mut self, tree: &InfoTree, complete: bool) -> io::Result<()> {
        load(&mut self.enabled, tree, "enabled", complete)?;
        if self.enabled {
            load(&mut self.min_length, tree, "min_length", complete)?;
            load(
                &mut self.isolated_min_length,
                tree,
                "isolated_min_length",
                complete,
            )?;
            load(
                &mut self.isolated_min_cov,
                tree,
                "isolated_min_cov",
                complete,
            )?;
            load(
                &mut self.min_length_for_low_covered,
                tree,
                "min_length_for_low_covered",
                complete,
            )?;
            load(&mut self.rel_cutoff, tree, "rel_cutoff", complete)?;
            load(
                &mut self.rel_isolated_cutoff,
                tree,
                "rel_isolated_cutoff",
                complete,
            )?;
            load(
                &mut self.rel_low_covered_cutoff,
                tree,
                "rel_low_covered_cutoff",
                complete,
            )?;
            load(&mut self.min_coverage, tree, "min_coverage", complete)?;
        }
        Ok(())
    }
}

options!(CoordinatedCoverageT {
    max_edge_length_in_repeat: usize => "max_edge_length_repeat",
    delta: f64 => "delta",
    min_path_len: usize => "min_path_len",
});

options!(Scaffolding2015 {
    unique_length_lower_bound: usize => "unique_length_lower_bound",
    unique_length_upper_bound: usize => "unique_length_upper_bound",
    unique_length_step: usize => "unique_length_step",
    graph_connectivity_max_edges: usize => "graph_connectivity_max_edges",
    relative_weight_cutoff: f64 => "relative_weight_cutoff",
});

options!(ScaffoldGraphParamsT {
    construct: bool => "construct",
    output: bool => "output",
    always_add: usize => "always_add",
    never_add: usize => "never_add",
    relative_threshold: f64 => "relative_threshold",
    use_graph_connectivity: bool => "use_graph_connectivity",
    max_path_length: usize => "max_path_length",
});

options!(GenomeConsistencyCheckerParamsT {
    max_gap: usize => "max_gap",
    relative_max_gap: f64 => "relative_max_gap",
    use_main_storage: bool => "use_main_storage",
    unresolvable_jump: usize => "unresolvable_jump",
    unique_length: usize => "unique_length",
});

options!(LoopTraversalParamsT {
    min_edge_length: usize => "min_edge_length",
    max_component_size: usize => "max_component_size",
    max_path_length: usize => "max_path_length",
});

options!(UniquenessAnalyserParamsT {
    enabled: bool => "enabled",
    nonuniform_coverage_variation: f64 => "nonuniform_coverage_variation",
    uniformity_fraction_threshold: f64 => "uniformity_fraction_threshold",
    unique_coverage_variation: f64 => "unique_coverage_variation",
});

#[derive(Clone, Debug, Default)]
pub struct ParamSetT {
    pub sm: ScaffoldingMode,
    pub normalize_weight: bool,
    pub split_edge_length: usize,
    pub multi_path_extend: bool,
    pub overlap_removal: OverlapRemovalOptionsT,
    pub simple_coverage_resolver: SimpleCoverageResolver,
    pub extension_options: ExtensionOptionsT,
    pub mate_pair_options: ExtensionOptionsT,
    pub scaffolder_options: ScaffolderOptionsT,
    pub path_filtration: BTreeMap<String, PathFiltrationT>,
    pub use_coordinated_coverage: bool,
    pub coordinated_coverage: CoordinatedCoverageT,
    pub scaffolding2015: Scaffolding2015,
    pub scaffold_graph_params: ScaffoldGraphParamsT,
    pub genome_consistency_checker: GenomeConsistencyCheckerParamsT,
    pub loop_traversal: LoopTraversalParamsT,
    pub uniqueness_analyser: UniquenessAnalyserParamsT,
}

impl ParamSetT {
    pub fn load(&mut self, tree: &InfoTree, complete: bool) -> io::Result<()> {
        load(&mut self.sm, tree, "scaffolding_mode", complete)?;
        load(
            &mut self.normalize_weight,
            tree,
            "normalize_weight",
            complete,
        )?;
        load_section(tree, "overlap_removal", complete, |section| {
            self.overlap_removal.load(section, complete)
        })?;
        load(
            &mut self.multi_path_extend,
            tree,
            "multi_path_extend",
            complete,
        )?;
        load_section(tree, "extension_options", complete, |section| {
            self.extension_options.load(section, complete)
        })?;
        load_section(tree, "mate_pair_options", complete, |section| {
            self.mate_pair_options.load(section, complete)
        })?;
        load_section(tree, "scaffolder", complete, |section| {
            self.scaffolder_options.load(section, complete)
        })?;
        load_section(tree, "coordinated_coverage", complete, |section| {
            self.coordinated_coverage.load(section, complete)
        })?;
        load(
            &mut self.use_coordinated_coverage,
            tree,
            "use_coordinated_coverage",
            complete,
        )?;
        load_section(tree, "scaffolding2015", complete, |section| {
            self.scaffolding2015.load(section, complete)
        })?;
        load_section(tree, "scaffold_graph", complete, |section| {
            self.scaffold_graph_params.load(section, true)
        })?;

        let mut presets = String::new();
        load(&mut presets, tree, "path_cleaning_presets", complete)?;
        for preset in string_to_vector(&presets) {
            let config_key = if preset == "default" {
                "path_cleaning".to_owned()
            } else {
                format!("{preset}_path_cleaning")
            };
            let mut options = PathFiltrationT::default();
            load_section(tree, &config_key, complete, |section| {
                options.load(section, complete)
            })?;
            self.path_filtration.insert(preset, options);
        }

        load_section(tree, "genome_consistency_checker", complete, |section| {
            self.genome_consistency_checker.load(section, complete)
        })?;
        load_section(tree, "uniqueness_analyser", complete, |section| {
            self.uniqueness_analyser.load(section, complete)
        })?;
        load_section(tree, "loop_traversal", complete, |section| {
            self.loop_traversal.load(section, complete)
        })?;
        load_section(tree, "simple_coverage_resolver", complete, |section| {
            self.simple_coverage_resolver.load(section, complete)
        })?;
        Ok(())
    }
}

options!(LongReads {
    filtering: f64 => "filtering",
    weight_priority: f64 => "weight_priority",
    unique_edge_priority: f64 => "unique_edge_priority",
    min_significant_overlap: usize => "min_significant_overlap",
});

#[derive(Clone, Copy, Debug, Default)]
pub struct AllLongReads {
    pub single_reads: LongReads,
    pub pacbio_reads: LongReads,
    pub contigs: LongReads,
    pub meta_contigs: LongReads,
    pub rna_long_reads: LongReads,
}

impl AllLongReads {
    pub fn load(&mut self, tree: &InfoTree, complete: bool) -> io::Result<()> {
        for (key, options) in [
            ("pacbio_reads", &mut self.pacbio_reads),
            ("single_reads", &mut self.single_reads),
            ("contigs", &mut self.contigs),
            ("meta_untrusted_contigs", &mut self.meta_contigs),
            ("rna_long_reads", &mut self.rna_long_reads),
        ] {
            load_section(tree, key, complete, |section| {
                options.load(section, complete)
            })?;
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Default)]
pub struct MainPeParamsT {
    pub debug_output: bool,
    pub etc_dir: PathBuf,
    pub output: OutputParamsT,
    pub viz: VisualizeParamsT,
    pub param_set: ParamSetT,
    pub long_reads: AllLongReads,
}

impl MainPeParamsT {
    pub fn from_info(tree: &InfoTree) -> io::Result<Self> {
        let mut params = Self::default();
        params.load(tree, true)?;
        Ok(params)
    }

    pub fn apply_overlay(&mut self, tree: &InfoTree) -> io::Result<()> {
        self.load(tree, false)
    }

    pub fn load(&mut self, tree: &InfoTree, complete: bool) -> io::Result<()> {
        load(&mut self.debug_output, tree, "debug_output", complete)?;
        load_section(tree, "output", complete, |section| {
            self.output.load(section, complete)
        })?;
        load_section(tree, "visualize", complete, |section| {
            self.viz.load(section, complete)
        })?;
        load_section(tree, "params", complete, |section| {
            self.param_set.load(section, complete)
        })?;
        load_section(tree, "long_reads", complete, |section| {
            self.long_reads.load(section, complete)
        })?;

        if !self.debug_output {
            self.output.disable_all();
            self.viz.disable_all();
        }
        self.etc_dir = "path_extend".into();
        Ok(())
    }
}

fn load_section(
    tree: &InfoTree,
    key: &str,
    complete: bool,
    parse: impl FnOnce(&InfoTree) -> io::Result<()>,
) -> io::Result<()> {
    match tree.child(key) {
        Some(section) => parse(section),
        None if complete => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("missing path-extend configuration section: {key}"),
        )),
        None => Ok(()),
    }
}
