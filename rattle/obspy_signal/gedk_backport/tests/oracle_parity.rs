use obspy_signal_gedk::dsp::{aic_simple, recstalta, stalta, x_corr_into};
use std::fs;
use std::path::PathBuf;

fn oracle_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../oracle")
}

fn read_f64_le(rel: &str) -> Vec<f64> {
    let bytes = fs::read(oracle_dir().join(rel)).expect("read f64 fixture");
    assert_eq!(bytes.len() % 8, 0, "fixture byte length not multiple of 8");
    bytes
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn read_f32_le(rel: &str) -> Vec<f32> {
    let bytes = fs::read(oracle_dir().join(rel)).expect("read f32 fixture");
    assert_eq!(bytes.len() % 4, 0, "fixture byte length not multiple of 4");
    bytes
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn read_i32_le(rel: &str) -> i32 {
    let bytes = fs::read(oracle_dir().join(rel)).expect("read i32 fixture");
    assert_eq!(bytes.len(), 4, "i32 fixture must be 4 bytes");
    i32::from_le_bytes(bytes.try_into().unwrap())
}

fn ulp_diff_f64(a: f64, b: f64) -> u64 {
    if a == b {
        return 0; // Treats +0.0 and -0.0 as 0 ULP.
    }
    let ua = a.to_bits() as i64;
    let ub = b.to_bits() as i64;
    let oa = if ua < 0 { i64::MIN - ua } else { ua };
    let ob = if ub < 0 { i64::MIN - ub } else { ub };
    (oa.wrapping_sub(ob)).unsigned_abs()
}

fn assert_parity_f64(name: &str, got: &[f64], expected: &[f64], max_allowed_ulp: u64) {
    assert_eq!(got.len(), expected.len(), "{name}: length mismatch");
    let mut max_abs = 0.0_f64;
    let mut max_ulp = 0_u64;
    let mut max_ulp_idx = 0_usize;
    let mut nan_inf = 0_usize;

    for (i, (&g, &e)) in got.iter().zip(expected.iter()).enumerate() {
        if !g.is_finite() || !e.is_finite() {
            nan_inf += 1;
            continue;
        }
        let abs_err = (g - e).abs();
        if abs_err > max_abs {
            max_abs = abs_err;
        }
        let ulp = ulp_diff_f64(g, e);
        if ulp > max_ulp {
            max_ulp = ulp;
            max_ulp_idx = i;
        }
    }

    println!(
        "PARITY {name:24} n={:6} max_abs={max_abs:.3e} max_ulp={max_ulp:3} (idx={max_ulp_idx:5}) nan_inf={nan_inf}",
        got.len()
    );
    assert_eq!(nan_inf, 0, "{name}: found {nan_inf} NaN/Inf values");
    assert!(
        max_ulp <= max_allowed_ulp,
        "{name}: max_ulp={max_ulp} exceeds {max_allowed_ulp} at idx={max_ulp_idx} (got={:.17e}, exp={:.17e})",
        got[max_ulp_idx],
        expected[max_ulp_idx],
    );
}

#[test]
fn parity_stalta_16k() {
    let input = read_f64_le("inputs/seismic_16k.f64.bin");
    let expected = read_f64_le("golden/stalta_16k.f64.bin");
    let mut got = vec![0.0_f64; input.len()];
    stalta(&input, &mut got, 32, 256).unwrap();
    assert_parity_f64("stalta_16k", &got, &expected, 0);
}

#[test]
fn parity_recstalta_16k() {
    let input = read_f64_le("inputs/seismic_16k.f64.bin");
    let expected = read_f64_le("golden/recstalta_16k.f64.bin");
    let mut got = vec![0.0_f64; input.len()];
    recstalta(&input, &mut got, 32, 256).unwrap();
    assert_parity_f64("recstalta_16k", &got, &expected, 0);
}

#[test]
fn parity_stalta_burst_65k() {
    let input = read_f64_le("inputs/burst_65k.f64.bin");
    let expected = read_f64_le("golden/stalta_burst_65k.f64.bin");
    let mut got = vec![0.0_f64; input.len()];
    stalta(&input, &mut got, 32, 256).unwrap();
    assert_parity_f64("stalta_burst_65k", &got, &expected, 0);
}

#[test]
fn parity_recstalta_burst_65k() {
    let input = read_f64_le("inputs/burst_65k.f64.bin");
    let expected = read_f64_le("golden/recstalta_burst_65k.f64.bin");
    let mut got = vec![0.0_f64; input.len()];
    recstalta(&input, &mut got, 32, 256).unwrap();
    assert_parity_f64("recstalta_burst_65k", &got, &expected, 0);
}

#[test]
fn parity_aic_2048() {
    let input = read_f64_le("inputs/aic_2048.f64.bin");
    let expected = read_f64_le("golden/aic_2048.f64.bin");
    let mut got = vec![0.0_f64; input.len()];
    aic_simple(&input, &mut got).unwrap();
    assert_parity_f64("aic_2048", &got, &expected, 0);
}

#[test]
fn parity_xcorr_1024() {
    let tr1 = read_f32_le("inputs/xcorr_tr1_1024.f32.bin");
    let tr2 = read_f32_le("inputs/xcorr_tr2_1024.f32.bin");
    let expected_corp = read_f64_le("golden/xcorr_corp_129.f64.bin");
    let expected_shift = read_i32_le("golden/xcorr_shift.i32.bin");
    let expected_coe = read_f64_le("golden/xcorr_coe.f64.bin");

    let max_lag = 64_usize;
    let mut corp = vec![0.0_f64; 2 * max_lag + 1];
    let mut tra1 = vec![0.0_f32; tr1.len()];
    let mut tra2 = vec![0.0_f32; tr2.len()];
    let res = x_corr_into(&tr1, &tr2, &mut corp, &mut tra1, &mut tra2, max_lag).unwrap();

    assert_parity_f64("xcorr_corp_129", &corp, &expected_corp, 0);
    assert_parity_f64("xcorr_coe", &[res.coe], &expected_coe, 0);
    println!(
        "PARITY {:24} got={} exp={}",
        "xcorr_shift", res.shift, expected_shift
    );
    assert_eq!(res.shift, expected_shift, "xcorr shift mismatch");
}
