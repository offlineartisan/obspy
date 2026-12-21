use obspy_signal_gedk::dsp::{aic_simple, recstalta, stalta, x_corr_into};
use std::fs;
use std::hint::black_box;
use std::path::PathBuf;
use std::time::Instant;

const WARMUP_ROUNDS: usize = 5;
const ROUNDS: usize = 40;

fn oracle_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../oracle")
}

fn read_f64_le(rel: &str) -> Vec<f64> {
    let bytes = fs::read(oracle_dir().join(rel)).expect("read f64 fixture");
    bytes
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn read_f32_le(rel: &str) -> Vec<f32> {
    let bytes = fs::read(oracle_dir().join(rel)).expect("read f32 fixture");
    bytes
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn bench_kernel<F: FnMut()>(name: &str, samples: usize, mut f: F) -> f64 {
    for _ in 0..WARMUP_ROUNDS {
        f();
    }
    let mut times_ns = Vec::with_capacity(ROUNDS);
    for _ in 0..ROUNDS {
        let t0 = Instant::now();
        f();
        times_ns.push(t0.elapsed().as_nanos() as f64);
    }
    times_ns.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median_ns = times_ns[ROUNDS / 2];
    let p99_idx = ((ROUNDS as f64 * 0.99).ceil() as usize).saturating_sub(1);
    let p99_ns = times_ns[p99_idx.min(ROUNDS - 1)];
    let msamp_s = (samples as f64) / (median_ns * 1e-3);
    let ns_per_sample = median_ns / (samples as f64);
    println!(
        "{name:24} median={:9.2} us  p99={:9.2} us  ns/sample={:6.2}  throughput={:7.2} MSamp/s",
        median_ns / 1e3,
        p99_ns / 1e3,
        ns_per_sample,
        msamp_s,
    );
    median_ns
}

fn main() {
    let seismic_16k = read_f64_le("inputs/seismic_16k.f64.bin");
    let burst_65k = read_f64_le("inputs/burst_65k.f64.bin");
    let aic_2048 = read_f64_le("inputs/aic_2048.f64.bin");
    let tr1 = read_f32_le("inputs/xcorr_tr1_1024.f32.bin");
    let tr2 = read_f32_le("inputs/xcorr_tr2_1024.f32.bin");

    // Preallocate all output and scratch buffers outside the timed loops.
    let mut out_16k = vec![0.0_f64; seismic_16k.len()];
    let mut out_65k = vec![0.0_f64; burst_65k.len()];
    let mut out_aic = vec![0.0_f64; aic_2048.len()];
    let max_lag = 64_usize;
    let mut corp = vec![0.0_f64; 2 * max_lag + 1];
    let mut tra1 = vec![0.0_f32; tr1.len()];
    let mut tra2 = vec![0.0_f32; tr2.len()];

    println!("obspy_signal_gedk pinned baseline (warmup={WARMUP_ROUNDS}, rounds={ROUNDS})");

    let mut total_ns = 0.0_f64;
    total_ns += bench_kernel("stalta_16k", seismic_16k.len(), || {
        stalta(black_box(&seismic_16k), black_box(&mut out_16k), 32, 256).unwrap();
    });
    total_ns += bench_kernel("recstalta_16k", seismic_16k.len(), || {
        recstalta(black_box(&seismic_16k), black_box(&mut out_16k), 32, 256).unwrap();
    });
    total_ns += bench_kernel("stalta_burst_65k", burst_65k.len(), || {
        stalta(black_box(&burst_65k), black_box(&mut out_65k), 32, 256).unwrap();
    });
    total_ns += bench_kernel("recstalta_burst_65k", burst_65k.len(), || {
        recstalta(black_box(&burst_65k), black_box(&mut out_65k), 32, 256).unwrap();
    });
    total_ns += bench_kernel("aic_2048", aic_2048.len(), || {
        aic_simple(black_box(&aic_2048), black_box(&mut out_aic)).unwrap();
    });
    total_ns += bench_kernel("x_corr_1024_lag64", tr1.len(), || {
        let res = x_corr_into(
            black_box(&tr1),
            black_box(&tr2),
            black_box(&mut corp),
            black_box(&mut tra1),
            black_box(&mut tra2),
            max_lag,
        )
        .unwrap();
        black_box(res);
    });

    // End-to-end combined suite pass.
    let e2e_ns = bench_kernel("e2e_all_6", 16384 * 2 + 65536 * 2 + 2048 + 1024, || {
        stalta(black_box(&seismic_16k), black_box(&mut out_16k), 32, 256).unwrap();
        recstalta(black_box(&seismic_16k), black_box(&mut out_16k), 32, 256).unwrap();
        stalta(black_box(&burst_65k), black_box(&mut out_65k), 32, 256).unwrap();
        recstalta(black_box(&burst_65k), black_box(&mut out_65k), 32, 256).unwrap();
        aic_simple(black_box(&aic_2048), black_box(&mut out_aic)).unwrap();
        let res = x_corr_into(
            black_box(&tr1),
            black_box(&tr2),
            black_box(&mut corp),
            black_box(&mut tra1),
            black_box(&mut tra2),
            max_lag,
        )
        .unwrap();
        black_box(res);
    });

    println!(
        "sum_of_medians={:.2} us  e2e_median={:.2} us",
        total_ns / 1e3,
        e2e_ns / 1e3
    );
}
