// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::{eprintln, inherit, println, stdout};

use std::fs::{File, remove_file};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::thread;

use crate::common::io::binary::NativeValue;
use crate::common::kmer_index::kmer_mph::kmer_index::INVALID_IDX;
use crate::common::utils::sort::libstdcxx_sort_by;

use super::config_struct_hammer::HammerConfig;
use super::globals::QualityProbabilities;
use super::kmer_data::KmerData;
use super::kmer_stat::{ExpandedKmer, ExpandedSeq, K, Kmer, KmerStat, format_expanded_seq};

type ErrMatrix = [[u64; 4]; 4];

#[derive(Clone, Default)]
struct Center {
    center: ExpandedSeq,
    count: usize,
}

#[derive(Default)]
struct Subcluster {
    members: Vec<usize>,
    new_center: Option<Kmer>,
}

#[derive(Default)]
struct ClusterStats {
    new_kmers: usize,
    good_singletons: usize,
    total_singletons: usize,
    total_cluster_singletons: usize,
    good_cluster_singletons: usize,
    total_clusters: usize,
    good_clusters: usize,
    total_kmers: usize,
    total_non_singleton_classes: usize,
    errors: ErrMatrix,
}

pub struct KmerClustering<'a> {
    data: &'a mut KmerData,
    config: &'a HammerConfig,
    probabilities: &'a QualityProbabilities,
    nthreads: usize,
}

fn consensus_with_mask(kmers: &[ExpandedKmer], mask: Option<(&[usize], usize)>) -> ExpandedSeq {
    if kmers.len() == 1 {
        return kmers[0].seq();
    }
    let mut scores = [[0_u64; 4]; K];
    for (index, kmer) in kmers.iter().enumerate() {
        if mask.is_some_and(|(mask, value)| mask[index] != value) {
            continue;
        }
        for (scores, base) in scores.iter_mut().zip(kmer.seq()) {
            scores[usize::from(base)] += u64::from(kmer.count());
        }
    }
    scores.map(|scores| {
        let mut best = 0;
        for base in 1..scores.len() {
            if scores[base] > scores[best] {
                best = base;
            }
        }
        best as u8
    })
}

fn consensus(kmers: &[ExpandedKmer]) -> ExpandedSeq {
    consensus_with_mask(kmers, None)
}

fn cluster_bic(
    config: &HammerConfig,
    centers: &[Center],
    indices: &[usize],
    kmers: &[ExpandedKmer],
) -> f64 {
    if indices.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mut log_likelihood = 0.0;
    let mut total = 0_u32;
    for (kmer, &index) in kmers.iter().zip(indices) {
        log_likelihood += f64::from(kmer.count()) * kmer.log_l(&centers[index].center);
        total = total.wrapping_add(kmer.count());
    }
    let clusters = centers.len();
    let parameters = (clusters - 1) + clusters * K + 2 * clusters * K;
    if config.bayes_debug_output > 1 {
        println!(
            "  logL: {log_likelihood}, clusters: {clusters}, nparams: {parameters}, N: {}",
            indices.len()
        );
    }
    log_likelihood - parameters as f64 * f64::from(total).ln() / 2.0
}

fn l_means_clustering(
    config: &HammerConfig,
    l: usize,
    kmers: &[ExpandedKmer],
    indices: &mut [usize],
    centers: &mut Vec<Center>,
) -> f64 {
    centers.resize(l, Center::default());
    if l == 1 {
        centers[0] = Center {
            center: consensus(kmers),
            count: kmers.len(),
        };
        indices.fill(0);
        return cluster_bic(config, centers, indices, kmers);
    }

    let mut total_likelihood = 0.0;
    if config.bayes_initial_refine {
        centers[l - 1].center = kmers[l - 1].seq();
        for (kmer, index) in kmers.iter().zip(indices.iter_mut()) {
            let distance = kmer.hamdist(&centers[*index].center, K as u32);
            if kmer.hamdist(&centers[l - 1].center, distance) < distance {
                *index = l - 1;
            }
            total_likelihood += kmer.log_l(&centers[*index].center);
        }
    } else {
        for (center, kmer) in centers.iter_mut().zip(kmers) {
            center.center = kmer.seq();
        }
        for (kmer, index) in kmers.iter().zip(indices.iter_mut()) {
            let mut min_distance = K as u32;
            *index = 0;
            for (candidate, center) in centers.iter().enumerate() {
                let distance = kmer.hamdist(&center.center, min_distance);
                if distance < min_distance {
                    min_distance = distance;
                    *index = candidate;
                }
            }
            total_likelihood += kmer.log_l(&centers[*index].center);
        }
    }

    if config.bayes_debug_output > 1 {
        print_centers("    centers:", centers);
    }
    let mut changed = true;
    let mut improved = true;
    let mut changed_center = vec![false; l];
    while changed && improved {
        changed = false;
        changed_center.fill(false);
        for center in centers.iter_mut() {
            center.count = 0;
        }

        let mut current_likelihood = 0.0;
        for (kmer, index) in kmers.iter().zip(indices.iter_mut()) {
            let mut new_index = 0;
            if config.bayes_use_hamming_dist {
                let mut min_distance = kmer.hamdist(&centers[0].center, K as u32);
                for (candidate, center) in centers.iter().enumerate().skip(1) {
                    let distance = kmer.hamdist(&center.center, min_distance);
                    if distance < min_distance {
                        min_distance = distance;
                        new_index = candidate;
                    }
                }
            } else {
                let mut max_likelihood = kmer.log_l(&centers[0].center);
                for (candidate, center) in centers.iter().enumerate().skip(1) {
                    let likelihood = kmer.log_l(&center.center);
                    if likelihood > max_likelihood {
                        max_likelihood = likelihood;
                        new_index = candidate;
                    }
                }
                current_likelihood += max_likelihood;
            }
            if *index != new_index {
                changed = true;
                changed_center[*index] = true;
                changed_center[new_index] = true;
                *index = new_index;
            }
            centers[*index].count += 1;
        }

        if config.bayes_debug_output > 1 {
            println!(
                "      total likelihood={current_likelihood} as compared to previous {total_likelihood}"
            );
        }
        improved = current_likelihood > total_likelihood;
        if improved {
            total_likelihood = current_likelihood;
        }
        for (index, center) in centers.iter_mut().enumerate() {
            if changed_center[index] {
                center.center = consensus_with_mask(kmers, Some((indices, index)));
            }
        }
    }

    for (index, center) in centers.iter_mut().enumerate() {
        center.center = consensus_with_mask(kmers, Some((indices, index)));
    }
    if config.bayes_debug_output > 1 {
        print_centers("    final centers:", centers);
    }
    cluster_bic(config, centers, indices, kmers)
}

fn print_centers(label: &str, centers: &[Center]) {
    let mut output = stdout();
    let _ = writeln!(output, "{label}");
    for center in centers {
        let _ = writeln!(output, "    {}", format_expanded_seq(&center.center));
    }
}

fn subcluster_single(
    data: &KmerData,
    config: &HammerConfig,
    probabilities: &QualityProbabilities,
    block: &[usize],
) -> Vec<Subcluster> {
    if block.is_empty() {
        return Vec::new();
    }
    let debug = config.bayes_debug_output != 0;
    if debug {
        let mut output = stdout();
        let _ = writeln!(output, "  kmers:");
        for &index in block {
            let _ = writeln!(output, "{}", data.kmer(index));
        }
    }

    let count_threshold = (data[block[0]].count() / 10).max(10);
    let max_classes = block
        .iter()
        .filter(|&&index| data[index].count() > count_threshold)
        .count();
    let max_good = block
        .iter()
        .filter(|&&index| {
            let quality = f64::from(1.0 - data[index].total_qual);
            quality > config.bayes_singleton_threshold
                || (config.correct_use_threshold && quality > config.correct_threshold)
        })
        .count();
    let max_classes = max_classes.min(max_good) + 1;
    if debug {
        println!(
            "\nClustering an interesting block. Maximum # of clusters estimated: {max_classes}"
        );
    }

    let kmers: Vec<_> = block
        .iter()
        .map(|&index| ExpandedKmer::new(data.kmer(index), &data[index], probabilities))
        .collect();
    let mut best_likelihood = f64::NEG_INFINITY;
    let mut best_centers = Vec::new();
    let mut indices = vec![0; block.len()];
    let mut best_indices = vec![0; block.len()];
    let max_l = if config.bayes_hammer_mode {
        1
    } else {
        block.len()
    };
    let mut centers = Vec::new();
    for l in 1..=max_l {
        let likelihood = l_means_clustering(config, l, &kmers, &mut indices, &mut centers);
        if debug {
            let mut output = stdout();
            let _ = write!(output, "    indices: ");
            for index in &indices {
                let _ = write!(output, "{index} ");
            }
            let _ = writeln!(output, "\n  likelihood with {l} clusters is {likelihood}");
        }
        if likelihood > best_likelihood {
            best_likelihood = likelihood;
            best_centers.clone_from(&centers);
            best_indices.copy_from_slice(&indices);
        } else if l >= max_classes {
            break;
        }
    }

    let mut centers_in_cluster = vec![None; best_centers.len()];
    for (position, (kmer, &index)) in kmers.iter().zip(&best_indices).enumerate() {
        if kmer.hamdist(&best_centers[index].center, 0) == 0 {
            centers_in_cluster[index] = Some(position);
        }
    }

    if debug {
        let mut output = stdout();
        let _ = writeln!(output, "Centers: ");
        for (center, position) in best_centers.iter().zip(&centers_in_cluster) {
            let _ = write!(output, "  {:4}: ", center.count);
            if let Some(position) = position {
                let index = block[*position];
                let _ = writeln!(output, "{} {index:8}  ", data[index]);
            } else {
                let _ = writeln!(output, "{}", format_expanded_seq(&center.center));
            }
        }
        let _ = writeln!(output, "The entire block:");
        for &index in block {
            let stat = &data[index];
            let _ = write!(output, "  {stat} {index:8}  ");
            for position in 0..K {
                let _ = write!(output, "{:3} ", stat.get_qual(position));
            }
            let _ = writeln!(output);
        }
    }

    for index in 0..best_centers.len() {
        if best_centers[index].count == 0 || centers_in_cluster[index].is_some() {
            continue;
        }
        if let Some(other) = centers_in_cluster
            .iter()
            .enumerate()
            .find_map(|(other, position)| {
                (other != index
                    && position.is_some()
                    && best_centers[index].center == best_centers[other].center)
                    .then_some(other)
            })
        {
            // The upstream merge updates the final fit assignments, while
            // membership of non-singleton clusters still uses the best fit.
            for assignment in &mut indices {
                if *assignment == index {
                    *assignment = other;
                    best_centers[other].count += 1;
                }
            }
            best_centers[index].count = 0;
        }
    }

    if debug && block.len() > 2 {
        let mut output = stdout();
        let _ = writeln!(output, "\nAfter the check we got centers: ");
        for (center, position) in best_centers.iter().zip(&centers_in_cluster) {
            let _ = write!(
                output,
                "  {} ({})",
                format_expanded_seq(&center.center),
                center.count
            );
            if let Some(position) = position {
                let _ = write!(output, "{}", block[*position]);
            }
            let _ = writeln!(output);
        }
    }

    let mut subclusters = Vec::new();
    for (index, center) in best_centers.into_iter().enumerate() {
        let mut cluster = Subcluster::default();
        match center.count {
            0 => continue,
            1 => {
                if let Some(position) = indices.iter().position(|&assignment| assignment == index) {
                    cluster.members.push(block[position]);
                }
            }
            _ => {
                for (position, &assignment) in best_indices.iter().enumerate() {
                    if assignment == index {
                        if centers_in_cluster[index] == Some(position) {
                            cluster.members.insert(0, block[position]);
                        } else {
                            cluster.members.push(block[position]);
                        }
                    }
                }
                if centers_in_cluster[index].is_none() {
                    cluster.new_center = Some(Kmer::from_sequence(&center.center[..], 0, K, false));
                }
            }
        }
        subclusters.push(cluster);
    }
    subclusters
}

fn update_errors(matrix: &mut ErrMatrix, member: Kmer, center: Kmer) {
    for position in 0..K {
        matrix[usize::from(center.get(position))][usize::from(member.get(position))] += 1;
    }
}

impl<'a> KmerClustering<'a> {
    pub fn new(
        data: &'a mut KmerData,
        config: &'a HammerConfig,
        probabilities: &'a QualityProbabilities,
    ) -> Self {
        Self {
            data,
            config,
            probabilities,
            nthreads: config
                .general_max_nthreads
                .min(config.bayes_nthreads)
                .max(1) as usize,
        }
    }

    fn get_good_kmers_fname(&self) -> PathBuf {
        self.config.input_working_dir.join("kmers.solid")
    }

    fn get_bad_kmers_fname(&self) -> PathBuf {
        self.config.input_working_dir.join("kmers.bad")
    }

    fn process_cluster(
        &mut self,
        class: &[usize],
        subclusters: Vec<Subcluster>,
        stats: &mut ClusterStats,
        good: &mut Option<BufWriter<File>>,
        bad: &mut Option<BufWriter<File>>,
    ) -> io::Result<()> {
        if let [index] = *class {
            let stat = &mut self.data[index];
            let quality = f64::from(1.0 - stat.total_qual);
            if quality > self.config.bayes_singleton_threshold {
                stat.mark_good();
                stats.good_singletons += 1;
                if let Some(output) = good {
                    writeln!(output, " good singleton: {index}\n  {stat}")?;
                }
            } else {
                if self.config.correct_use_threshold && quality > self.config.correct_threshold {
                    stat.mark_good();
                } else {
                    stat.mark_bad();
                }
                if let Some(output) = bad {
                    writeln!(output, " bad singleton: {index}\n  {stat}")?;
                }
            }
            stats.total_singletons += 1;
            return Ok(());
        }

        stats.total_non_singleton_classes += 1;
        for mut cluster in subclusters {
            if let Some(kmer) = cluster.new_center {
                let mut index = self.data.checking_seq_idx(kmer);
                if index == INVALID_IDX {
                    let mut stat = KmerStat::new(0, 1.0, None);
                    stat.mark_good();
                    index = self.data.push_back(kmer, stat);
                    stats.new_kmers += 1;
                }
                cluster.members.insert(0, index);
            }
            let Some((&center_index, members)) = cluster.members.split_first() else {
                continue;
            };
            let center_kmer = self.data.kmer(center_index);
            let center_quality = f64::from(1.0 - self.data[center_index].total_qual);
            let cluster_quality = if members.is_empty() {
                stats.total_cluster_singletons += 1;
                1.0
            } else {
                stats.total_clusters += 1;
                1.0 - members
                    .iter()
                    .map(|&index| f64::from(self.data[index].total_qual))
                    .product::<f64>()
            };
            let center = &mut self.data[center_index];
            let size = cluster.members.len();
            if (center_quality > self.config.bayes_singleton_threshold
                && cluster_quality > self.config.bayes_nonsingleton_threshold)
                || self.config.bayes_hammer_mode
            {
                center.mark_good();
                if members.is_empty() {
                    stats.good_cluster_singletons += 1;
                } else {
                    stats.good_clusters += 1;
                }
                if let Some(output) = good {
                    writeln!(
                        output,
                        " center of good cluster ({size}, {cluster_quality})\n  {center}"
                    )?;
                }
            } else {
                if self.config.correct_use_threshold
                    && center_quality > self.config.correct_threshold
                {
                    center.mark_good();
                } else {
                    center.mark_bad();
                }
                if let Some(output) = bad {
                    writeln!(
                        output,
                        " center of bad cluster ({size}, {cluster_quality})\n  {center}"
                    )?;
                }
            }
            stats.total_kmers += size;
            for &index in members {
                update_errors(&mut stats.errors, self.data.kmer(index), center_kmer);
                if let Some(output) = bad {
                    writeln!(
                        output,
                        " part of cluster ({size}, {cluster_quality})\n  {}",
                        self.data[index]
                    )?;
                }
            }
        }
        Ok(())
    }

    pub fn process(&mut self, prefix: &Path) -> io::Result<()> {
        let mut good = self
            .config
            .bayes_write_solid_kmers
            .then(|| File::create(self.get_good_kmers_fname()).map(BufWriter::new))
            .transpose()?;
        let mut bad = self
            .config
            .bayes_write_bad_kmers
            .then(|| File::create(self.get_bad_kmers_fname()).map(BufWriter::new))
            .transpose()?;

        let mut index_path = prefix.as_os_str().to_os_string();
        index_path.push(".idx");
        let index_file = File::open(&index_path)?;
        let word_bytes = size_of::<usize>() as u64;
        let index_bytes = index_file.metadata()?.len();
        let members_file = File::open(prefix)?;
        let members_bytes = members_file.metadata()?.len();
        if index_bytes % word_bytes != 0 || members_bytes % word_bytes != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "misaligned Hammer clusters",
            ));
        }
        if !self.config.general_debug {
            remove_file(&index_path)?;
        }

        let mut lengths = BufReader::new(index_file);
        let mut members = BufReader::new(members_file);
        let mut classes_remaining = index_bytes / word_bytes;
        let mut members_remaining = members_bytes / word_bytes;
        let mut stats = ClusterStats::default();
        while classes_remaining != 0 {
            let mut classes = Vec::new();
            let mut batch_members = 0;
            while classes_remaining != 0 && batch_members < 8192 {
                let size = usize::read_raw(&mut lengths)?;
                if size == 0 || size as u64 > members_remaining {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid Hammer cluster size",
                    ));
                }
                let mut class = Vec::new();
                class.try_reserve_exact(size).map_err(io::Error::other)?;
                for _ in 0..size {
                    let index = usize::read_raw(&mut members)?;
                    if index >= self.data.size() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "invalid Hammer cluster member",
                        ));
                    }
                    class.push(index);
                }
                // Equal-count order determines the initial center candidates.
                libstdcxx_sort_by(&mut class, |&a, &b| {
                    self.data[a].count() > self.data[b].count()
                });
                classes.push(class);
                classes_remaining -= 1;
                members_remaining -= size as u64;
                batch_members += size;
            }

            // Fit independent classes in parallel. Publish changes in file order
            // so synthetic centers have consistent indices and diagnostics.
            let active: Vec<_> = classes
                .iter()
                .enumerate()
                .filter(|(_, class)| class.len() > 1)
                .collect();
            let mut subclusters: Vec<_> = (0..classes.len()).map(|_| Vec::new()).collect();
            let work_per_thread = active.len().div_ceil(self.nthreads).max(1);
            let data = &*self.data;
            let config = self.config;
            let probabilities = self.probabilities;
            thread::scope(|scope| {
                let workers: Vec<_> = active
                    .chunks(work_per_thread)
                    .map(|chunk| {
                        scope.spawn(inherit(move || {
                            chunk
                                .iter()
                                .map(|&(index, class)| {
                                    if config.bayes_debug_output != 0 {
                                        println!("process_SIN with size={}", class.len());
                                    }
                                    (index, subcluster_single(data, config, probabilities, class))
                                })
                                .collect::<Vec<_>>()
                        }))
                    })
                    .collect();
                for worker in workers {
                    for (index, clusters) in worker.join().expect("Hammer subclustering worker") {
                        subclusters[index] = clusters;
                    }
                }
            });
            for (class, clusters) in classes.iter().zip(subclusters) {
                self.process_cluster(class, clusters, &mut stats, &mut good, &mut bad)?;
            }
        }
        if members_remaining != 0 || members.read(&mut [0])? != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "extra Hammer cluster members",
            ));
        }
        drop(members);
        if !self.config.general_debug {
            remove_file(prefix)?;
        }
        if let Some(output) = &mut good {
            output.flush()?;
        }
        if let Some(output) = &mut bad {
            output.flush()?;
        }

        let probability =
            |numerator: usize, denominator: usize| 100.0 * numerator as f64 / denominator as f64;
        let substitutions = stats.errors.map(|row| {
            let sum = row.iter().sum::<u64>() as f64;
            row.map(|count| count as f64 / sum)
        });
        eprintln!(
            "Subclustering done. Total {} non-read kmers were generated.",
            stats.new_kmers
        );
        eprintln!("Subclustering statistics:");
        eprintln!(
            "  Total singleton hamming clusters: {}. Among them {} ({}%) are good",
            stats.total_singletons,
            stats.good_singletons,
            probability(stats.good_singletons, stats.total_singletons)
        );
        eprintln!(
            "  Total singleton subclusters: {}. Among them {} ({}%) are good",
            stats.total_cluster_singletons,
            stats.good_cluster_singletons,
            probability(
                stats.good_cluster_singletons,
                stats.total_cluster_singletons
            )
        );
        eprintln!(
            "  Total non-singleton subcluster centers: {}. Among them {} ({}%) are good",
            stats.total_clusters,
            stats.good_clusters,
            probability(stats.good_clusters, stats.total_clusters)
        );
        eprintln!(
            "  Average size of non-trivial subcluster: {} kmers",
            stats.total_kmers as f64 / stats.total_clusters as f64
        );
        eprintln!(
            "  Average number of sub-clusters per non-singleton cluster: {}",
            (stats.total_cluster_singletons + stats.total_clusters) as f64
                / stats.total_non_singleton_classes as f64
        );
        eprintln!(
            "  Total solid k-mers: {}",
            stats.good_singletons + stats.good_cluster_singletons + stats.good_clusters
        );
        eprintln!("  Substitution probabilities: {substitutions:?}");
        Ok(())
    }
}
