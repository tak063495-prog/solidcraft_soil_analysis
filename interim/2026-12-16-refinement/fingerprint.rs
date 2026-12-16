//! Read an unmodified staged solver result and its diagnosis.
//! Keep the original SHA-256 and add a comparison independent of wall time.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::io::{self, BufRead, BufReader, ErrorKind};
use std::{env, fs};

fn invalid(reason: &str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, reason)
}

// Accept the solver's LF, pretty-printed format only. Mask the number,
// preserving the key, indentation, punctuation, and every other byte.
fn calculate(mut input: impl BufRead) -> io::Result<Value> {
    let mut raw = Sha256::new();
    let mut numeric = Sha256::new();
    let mut count = 0u64;
    let mut row = Vec::new();
    const KEY: &[u8] = b"\"elapsed_seconds\"";
    while input.read_until(b'\n', &mut row)? > 0 {
        raw.update(&row);
        let start = row.iter().position(|&b| b != b' ').unwrap_or(row.len());
        if start > 0 && row[start..].starts_with(KEY) {
            let first = start + KEY.len() + 2;
            let token = row[start + KEY.len()..]
                .strip_prefix(b": ")
                .and_then(|v| v.strip_suffix(b"\n"))
                .ok_or_else(|| invalid("unexpected timing field"))?;
            let token = token.strip_suffix(b",").unwrap_or(token);
            if token.iter().any(u8::is_ascii_whitespace)
                || !token.first().is_some_and(u8::is_ascii_digit)
                || !serde_json::from_slice::<f64>(token).is_ok_and(f64::is_finite)
            {
                return Err(invalid("invalid timing"));
            }
            numeric.update(&row[..first]);
            numeric.update(b"0");
            numeric.update(&row[first + token.len()..]);
            count += 1;
        } else {
            numeric.update(&row);
        }
        row.clear();
    }
    if count == 0 {
        return Err(invalid("no solver timings"));
    }
    Ok(json!({"artifact_sha256": format!("{:x}",raw.finalize()),
        "numerical_sha256":format!("{:x}",numeric.finalize()),"timings":count}))
}

fn main() -> io::Result<()> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if !(1..=2).contains(&args.len()) {
        return Err(invalid("usage: fingerprint result.json [diagnosis.json]"));
    }
    let mut report = calculate(BufReader::with_capacity(1 << 20, fs::File::open(&args[0])?))?;
    if let Some(path) = args.get(1) {
        let d: Value = serde_json::from_slice(&fs::read(path)?)?;
        if d["schema"] != "soil-fem-stages-diagnosis/1"
            || d["state"] != "succeeded"
            || d["artifact_sha256"] != report["artifact_sha256"]
        {
            return Err(invalid("diagnosis is not for this completed result"));
        }
        report["schema"] = json!("solidcraft-cell-comparison/1");
        report["diagnosis"] = d;
    }
    println!("{report}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_elapsed_values_may_change() {
        let make = |time: &str, x: &str| {
            calculate(format!("{{\n  \"elapsed_seconds\": {time},\n  \"x\": {x}\n}}").as_bytes())
                .unwrap()
        };
        let first = make("0.35", "1.1");
        let other = make("2e-6", "1.1");
        assert_eq!(first["timings"], 1);
        assert_ne!(first["artifact_sha256"], other["artifact_sha256"]);
        assert_eq!(first["numerical_sha256"], other["numerical_sha256"]);
        assert_ne!(
            first["numerical_sha256"],
            make("0.35", "1.2")["numerical_sha256"]
        );
    }

    #[test]
    fn missing_or_invalid_times_are_errors() {
        for time in ["-1", "null", "NaN", "0.2, 1", "", "\"0\"", "0.1 "] {
            assert!(calculate(format!("  \"elapsed_seconds\": {time}\n").as_bytes()).is_err());
        }
        assert!(calculate(b"  \"duration\": 5\n".as_slice()).is_err());
    }
}
