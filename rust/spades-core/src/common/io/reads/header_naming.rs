// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

pub const DEFAULT_CONTIG_PREFIX: &str = "NODE";

pub fn make_contig_id(number: usize, prefix: &str) -> String {
    if prefix.is_empty() {
        number.to_string()
    } else {
        format!("{prefix}_{number}")
    }
}

pub fn make_contig_id_with_length(number: usize, length: usize, prefix: &str) -> String {
    format!("{}_length_{length}", make_contig_id(number, prefix))
}

pub fn make_contig_id_with_coverage(
    number: usize,
    length: usize,
    coverage: f64,
    prefix: &str,
) -> String {
    let id = make_contig_id_with_length(number, length, prefix);
    if coverage.is_nan() {
        let sign = if coverage.is_sign_negative() { "-" } else { "" };
        format!("{id}_cov_{sign}nan")
    } else {
        format!("{id}_cov_{coverage:.6}")
    }
}

pub fn make_contig_id_with_id(
    number: usize,
    length: usize,
    coverage: f64,
    id: usize,
    prefix: &str,
) -> String {
    format!(
        "{}_ID_{id}",
        make_contig_id_with_coverage(number, length, coverage, prefix)
    )
}

pub fn make_rna_contig_id(
    number: usize,
    length: usize,
    coverage: f64,
    gene_id: usize,
    isoform_id: usize,
    prefix: &str,
) -> String {
    let id = make_contig_id_with_coverage(number, length, coverage, prefix);
    format!("{id}_g{gene_id}_i{isoform_id}")
}

pub fn add_component_id(name: &str, component_id: usize) -> String {
    format!("{name}_component_{component_id}")
}

pub fn add_cluster_id(
    name: &str,
    cluster_id: usize,
    candidate_id: usize,
    num_domains: usize,
) -> String {
    format!("{name}_cluster_{cluster_id}_candidate_{candidate_id}_domains_{num_domains}")
}
