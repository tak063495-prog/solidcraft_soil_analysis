//! Compare terminal rows against the uninstrumented library before applying the patch.
use serde_json::{Value, json};
use soil_fem_3d::mcc::Parameters;
use std::io::{self, BufRead};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    for (index, line) in io::stdin().lock().lines().enumerate() {
        let mut r: Value = serde_json::from_str(&line?)?;
        let law: Parameters = serde_json::from_value(r["law"].take())?;
        let result = law.implicit_stress_tangent_partition(
            &serde_json::from_value(r["state"].take())?,
            serde_json::from_value(r["strain"].take())?,
            serde_json::from_value(r["count"].take())?,
        );
        let row = match result {
            Ok((update, tangent)) => json!({"event":"end","index":index,"update":update,
                "tangent_column_major":tangent.as_slice(),"error":null}),
            Err(e) => json!({"event":"end","index":index,"error":e.to_string()}),
        };
        println!("{row}");
    }
    Ok(())
}
