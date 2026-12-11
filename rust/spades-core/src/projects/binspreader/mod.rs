pub mod alpha_assigner;
pub mod alpha_propagation;
pub mod binning;
pub mod binning_assignment_strategy;
pub mod binning_refiner;
pub mod id_map;
pub mod labels_propagation;
pub mod link_index;
pub mod majority_length_strategy;
pub mod max_likelihood_strategy;
pub mod paired_end;
pub mod read_splitting;

fn format_number(value: f64, precision: usize) -> String {
    if !value.is_finite() {
        let sign = if value.is_sign_negative() { "-" } else { "" };
        let magnitude = if value.is_nan() { "nan" } else { "inf" };
        return format!("{sign}{magnitude}");
    }

    let fractional = precision - 1;
    let scientific = format!("{value:.fractional$e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("scientific notation");
    let exponent: i32 = exponent.parse().expect("scientific exponent");
    if (-4..precision as i32).contains(&exponent) {
        let decimals = (fractional as i32 - exponent) as usize;
        let fixed = format!("{value:.decimals$}");
        trim_fractional_zeros(&fixed).to_owned()
    } else {
        format!("{}e{exponent:+03}", trim_fractional_zeros(mantissa))
    }
}

fn trim_fractional_zeros(string: &str) -> &str {
    if string.contains('.') {
        string.trim_end_matches('0').trim_end_matches('.')
    } else {
        string
    }
}
