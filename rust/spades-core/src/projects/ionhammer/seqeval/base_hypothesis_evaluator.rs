// Copyright (c) 2023-2024 SPAdes team
// Copyright (C) 2013 Ion Torrent Systems, Inc.
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::{eprintln, println};

use std::{borrow::Cow, fmt::Write as _};

use noodles_sam::alignment::{
    RecordBuf,
    record::data::field::Tag,
    record_buf::data::field::{Value, value::Array},
};

use super::base_caller_utils::FlowOrder;
use super::treephaser_lite::{BasecallerRead, TreephaserLite};

/// Returns the change in squared residual and the better of the two residuals.
pub fn base_hypothesis_evaluator(
    alignment: &RecordBuf,
    flow_order_str: &[u8],
    alt_base_hyp: &[u8],
    heavy_verbose: i32,
) -> (f32, f32) {
    let Some(BamTags {
        measurements,
        phase_params,
        start_flow,
    }) = get_bam_tags(alignment, flow_order_str.len())
    else {
        return (1e5, 1e5);
    };
    if measurements.is_empty() {
        return (1e5, 1e5);
    }

    let num_flows = measurements.len();
    let flow_order = FlowOrder::new(flow_order_str, num_flows);
    let mut master_read = BasecallerRead::default();
    master_read.set_data(&measurements, num_flows);
    let mut treephaser = TreephaserLite::new(&flow_order, TreephaserLite::WINDOW_SIZE_DEFAULT);
    treephaser.set_model_parameters(f64::from(phase_params[0]), f64::from(phase_params[1]), 0.0);

    let mut hypotheses = [
        alignment.sequence().as_ref().to_vec(),
        alt_base_hyp.to_vec(),
    ];
    let flags = alignment.flags();
    if !flags.is_unmapped() && flags.is_reverse_complemented() {
        for sequence in &mut hypotheses {
            rev_complement_in_place(sequence);
        }
    }

    let prefix_flow = get_master_read_prefix(
        &mut treephaser,
        &flow_order,
        start_flow,
        &hypotheses[0],
        &mut master_read,
    );
    let prefix_size = master_read.sequence.len();

    let mut hypotheses_reads = [master_read.clone(), master_read];
    let mut squared_distances = [0.0; 2];
    let mut max_last_flow = 0;
    for (hypothesis, read) in hypotheses.iter().zip(&mut hypotheses_reads) {
        let mut flow = prefix_flow;
        for &base in hypothesis.iter().take(2 * num_flows - prefix_size) {
            while flow < num_flows && flow_order.nuc_at(flow) != base {
                flow += 1;
            }
            if flow >= num_flows {
                break;
            }
            max_last_flow = max_last_flow.max(flow);
            read.sequence.push(base);
        }
        treephaser.solve(read, num_flows, flow.min(num_flows - 1));
    }

    for (read, distance) in hypotheses_reads.iter().zip(&mut squared_distances) {
        for (flow, &measurement) in measurements.iter().enumerate().take(max_last_flow + 1) {
            let residual = measurement - read.prediction[flow];
            *distance += residual * residual;
        }
    }
    let delta_score = squared_distances[1] - squared_distances[0];
    let fit_score = if squared_distances[0] < squared_distances[1] {
        squared_distances[0]
    } else {
        squared_distances[1]
    };

    if heavy_verbose > 1 || (delta_score < 0.0 && heavy_verbose > 0) {
        println!("Processed read {}", read_name(alignment));
        println!("Delta Fit: {delta_score} Overall Fit: {fit_score}");
        prediction_generation_verbose(
            &hypotheses,
            &hypotheses_reads,
            &phase_params,
            &flow_order,
            start_flow,
            prefix_size,
        );
    }

    (delta_score, fit_score)
}

pub struct BamTags {
    pub measurements: Vec<f32>,
    pub phase_params: [f32; 3],
    pub start_flow: usize,
}

pub fn get_bam_tags(alignment: &RecordBuf, num_flows: usize) -> Option<BamTags> {
    let name = read_name(alignment);
    let tags = alignment.data();
    let Some(Value::Array(Array::Int16(quantized_measurements))) = tags.get(&Tag::new(b'Z', b'M'))
    else {
        eprintln!("ERROR: Normalized measurements ZM:tag is not present in read {name}");
        return None;
    };
    if quantized_measurements.len() > num_flows {
        eprintln!(
            "ERROR: Normalized measurements ZM:tag length exceeds flow order length in read {name}"
        );
        return None;
    }
    let measurements = quantized_measurements
        .iter()
        .map(|&measurement| f32::from(measurement) / 256.0)
        .collect();

    let Some(Value::Array(Array::Float(phase_params))) = tags.get(&Tag::new(b'Z', b'P')) else {
        eprintln!("ERROR: Phasing Parameters ZP:tag is not present in read {name}");
        return None;
    };
    if phase_params.len() != 3 {
        eprintln!(
            "ERROR: Phasing Parameters ZP:tag does not have 3 phase parameters in read {name}"
        );
        return None;
    }
    if phase_params.iter().any(|&value| value < 0.0 || value > 1.0) {
        eprintln!("ERROR: Phasing Parameters ZP:tag outside of [0,1] range in read {name}");
        return None;
    }
    // The correction model forces zero droop.
    let phase_params = [phase_params[0], phase_params[1], 0.0];

    // BamTools' signed 32-bit accessor accepts ASCII and signed integer tags.
    // It zero-fills the upper bytes when loading a narrower signed value.
    let start_flow = match tags.get(&Tag::new(b'Z', b'F')) {
        Some(Value::Character(value)) => i64::from(*value),
        Some(Value::Int8(value)) => i64::from(*value as u8),
        Some(Value::Int16(value)) => i64::from(*value as u16),
        Some(Value::Int32(value)) => i64::from(*value),
        _ => {
            eprintln!("ERROR: Start Flow ZF:tag not found in read {name}");
            return None;
        }
    };
    let Ok(start_flow_index) = usize::try_from(start_flow) else {
        eprintln!("ERROR: Start flow outside [0,{num_flows}) in read {name}: {start_flow}");
        return None;
    };
    if start_flow_index >= num_flows {
        eprintln!("ERROR: Start flow outside [0,{num_flows}) in read {name}: {start_flow}");
        return None;
    }
    if start_flow_index == 0 {
        eprintln!("WARNING: Start Flow ZF:tag has zero value in read {name}");
        return None;
    }
    Some(BamTags {
        measurements,
        phase_params,
        start_flow: start_flow_index,
    })
}

pub fn get_master_read_prefix(
    treephaser: &mut TreephaserLite,
    flow_order: &FlowOrder,
    start_flow: usize,
    called_bases: &[u8],
    master_read: &mut BasecallerRead,
) -> usize {
    let max_flow = flow_order.num_flows();
    treephaser.solve(master_read, (start_flow + 20).min(max_flow), 0);

    let mut base = 0;
    let mut flow = 0;
    let mut hp_length = 0;
    while base < master_read.sequence.len() {
        while flow < max_flow && flow_order.nuc_at(flow) != master_read.sequence[base] {
            flow += 1;
        }
        if flow > start_flow || flow == max_flow {
            break;
        }
        if flow == start_flow {
            hp_length += 1;
        }
        base += 1;
    }

    let mut count = 1;
    while count < called_bases.len() && called_bases[count] == called_bases[0] {
        count += 1;
    }
    base -= hp_length.min(count);
    master_read.sequence.truncate(base);

    let mut prefix_flow = 0;
    for &base in &master_read.sequence {
        while prefix_flow < max_flow && flow_order.nuc_at(prefix_flow) != base {
            prefix_flow += 1;
        }
    }
    prefix_flow
}

pub fn prediction_generation_verbose(
    hypotheses: &[Vec<u8>],
    hypotheses_reads: &[BasecallerRead],
    phase_params: &[f32; 3],
    flow_order: &FlowOrder,
    start_flow: usize,
    prefix_size: usize,
) {
    let mut output = String::new();
    writeln!(
        output,
        "Calculating predictions for {} hypotheses starting at flow {start_flow}:",
        hypotheses.len()
    )
    .unwrap();
    for hypothesis in hypotheses {
        writeln!(output, "{}", String::from_utf8_lossy(hypothesis)).unwrap();
    }
    let first = &hypotheses_reads[0];
    writeln!(
        output,
        "Solved read prefix: {}",
        String::from_utf8_lossy(&first.sequence[..prefix_size.min(first.sequence.len())])
    )
    .unwrap();
    writeln!(output, "Extended Hypotheses reads to:").unwrap();
    for read in hypotheses_reads {
        writeln!(output, "{}", String::from_utf8_lossy(&read.sequence)).unwrap();
    }
    writeln!(
        output,
        "Phasing Parameters, cf: {:.6} ie: {:.6} dr: {:.6} \n Predictions: ",
        phase_params[0], phase_params[1], phase_params[2]
    )
    .unwrap();

    write!(output, "Flow Order  : ").unwrap();
    for flow in 0..flow_order.num_flows() {
        write!(output, "{}    ", char::from(flow_order.nuc_at(flow))).unwrap();
        if first.normalized_measurements[flow] < 0.0 {
            output.push(' ');
        }
    }
    write!(output, "\nFlow Index  : ").unwrap();
    for flow in 0..flow_order.num_flows() {
        write!(output, "{flow:<5}").unwrap();
        if first.normalized_measurements[flow] < 0.0 {
            output.push(' ');
        }
    }
    write!(output, "\nMeasured    : ").unwrap();
    for &measurement in &first.normalized_measurements {
        write!(output, "{measurement:.2}").unwrap();
        if measurement < 10.0 {
            output.push(' ');
        }
    }
    output.push('\n');
    for (index, read) in hypotheses_reads.iter().enumerate() {
        write!(output, "Prediction {index}: ").unwrap();
        for (flow, &prediction) in read.prediction.iter().enumerate() {
            write!(output, "{prediction:.2}").unwrap();
            if prediction < 10.0 {
                output.push(' ');
            }
            if first.normalized_measurements[flow] < 0.0 {
                output.push(' ');
            }
        }
        output.push('\n');
    }
    println!("{output} ------------------- ");
}

pub fn nuc_complement(nuc: u8) -> u8 {
    match nuc {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        _ => nuc,
    }
}

pub fn rev_complement_in_place(sequence: &mut [u8]) {
    sequence.reverse();
    for base in sequence {
        *base = nuc_complement(*base);
    }
}

fn read_name(alignment: &RecordBuf) -> Cow<'_, str> {
    alignment.name().map_or(Cow::Borrowed(""), |name| {
        String::from_utf8_lossy(name.as_ref())
    })
}
