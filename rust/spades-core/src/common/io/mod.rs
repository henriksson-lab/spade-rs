use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};

use flate2::bufread::MultiGzDecoder;

pub mod binary;
pub mod dataset_support;
pub mod graph;
pub mod kmers;
pub mod reads;
pub mod sam;
#[cfg(all(unix, feature = "sra"))]
pub mod sra;
pub mod utils;

pub(crate) fn append_suffix(basename: &Path, suffix: &str) -> PathBuf {
    let mut filename = basename.as_os_str().to_os_string();
    filename.push(suffix);
    filename.into()
}

/// Matches the default C++ stream precision (six significant digits).
pub(crate) fn format_general_float(value: f64) -> String {
    if !value.is_finite() {
        let sign = if value.is_sign_negative() { "-" } else { "" };
        let magnitude = if value.is_nan() { "nan" } else { "inf" };
        return format!("{sign}{magnitude}");
    }

    let scientific = format!("{value:.5e}");
    let (mantissa, decimal_exponent) = scientific.split_once('e').expect("scientific notation");
    let exponent: i32 = decimal_exponent.parse().expect("scientific exponent");
    if (-4..6).contains(&exponent) {
        let decimals = (5 - exponent) as usize;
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

/// LLVM's YAML scalar writer uses `%g` with six significant digits.
pub(crate) fn serialize_yaml_float<S: serde::Serializer>(
    value: &f64,
    serializer: S,
) -> Result<S::Ok, S::Error> {
    let value = if value.is_finite() {
        format!("{value:.5e}")
            .parse::<f64>()
            .map_err(serde::ser::Error::custom)?
    } else {
        *value
    };
    serializer.serialize_f64(value)
}

fn open_gzip_transparent(path: &Path, capacity: usize) -> io::Result<Box<dyn BufRead + Send>> {
    let mut source = BufReader::with_capacity(capacity, File::open(path)?);
    if source.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(BufReader::with_capacity(
            capacity,
            MultiGzDecoder::new(source),
        )))
    } else {
        Ok(Box::new(source))
    }
}
