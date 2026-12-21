# Rattle DSP Flow Ledger — `obspy_signal`

- **Upstream:** `obspy/obspy` (`obspy/signal/src/`, commit `9079f60`), LGPL-3.0
- **Target hardware:** `x86_64-linux`
- **Locked numerical contract:** **Regime B** (`0 ULP` Rattle vs pure-Rust; frozen `f64`/`f32` baselines for classic `stalta`, recursive `recstalta`, Maeda `aic_simple`, and time-domain `X_corr`).

## Stage 1 — Oracle Freeze
- **Status:** `done` (lead coordinator)
- **Build:** `gcc -O2 -fno-fast-math gen_oracle.c stalta.c recstalta.c aic_simple.c xcorr.c -lm`
- **Fixtures:** 5 inputs + 8 goldens under `dsp_flow/obspy_signal/oracle/` (`manifest.json`, `sha256sums.txt`), verified deterministic across 2 runs, `0` NaN/Inf across all outputs (`X_corr` exact lag `-17`, `coe = 0.9981`).

## Stage 2 — GEDK Pure-Rust Port
- **Status:** `done` (delegated to [stage2-gedk: obspy\_signal](t3-thread://v2/1b5c15e2-c8bc-4fd4-a262-ad855a7ed409/thread:delegated-task:command%3Amcp%3A96770c81-b5c7-41b6-8bb0-f05d99b43fa3%3Adelegate-task%3A04079653-968b-4dc1-a2ca-9331d776936c))
- **Parity:** `6/6` tests passed; **`0 ULP` (`0.000e0`)** across all 8/8 golden files (`0` NaN/Inf, `xcorr_shift = -17`); documented glibc `pow(x, 2.0)` vs `x*x` 1-ULP nuance.
- **Snapshot:** `gedk_app/orig_snapshot/dsp.rs` (`cmp -s` verified).
- **Pinned baseline (`taskset -c 0`, 40 rounds):** `stalta_16k = 749.61 us`, `recstalta_16k = 261.37 us`, `stalta_burst_65k = 2785.05 us`, `recstalta_burst_65k = 976.23 us`, `aic_2048 = 34.04 us`, `x_corr_1024_lag64 = 114.06 us`, `e2e_all_6 = 4937.41 us`.

## Stage 3 — Proved Rattle Baseline
- **Status:** `done` (Lead)
- **Proved crates (3 crates, `#![total]`, `proved = True`, 0 axioms):**
  - `prototypes/obspy_signal/base` (`obspy_base`): proved scalar `stalta_sq_base`, `recstalta_sq_base`, `xcorr_lags_base` + 6 `ℚ` algebraic theorems in `proofs/ObsPyTheorems.antt` (`recstalta_fixed_point_q`, `recstalta_linear_q`, `stalta_telescoping_const_q`, `stalta_telescoping_2step_q`, `xcorr_comm_q`, `xcorr_linear_q`).
  - `prototypes/obspy_signal/opt` (`obspy_opt`): proved 4-lag-parallel `f32x4`→`f64x4` AVX2 SIMD `xcorr_lags_opt` (with lane-by-lane IEEE-754 proofs `xcorr_prod_f32x4` & `xcorr_acc_f64x4`) + proof-discharged `stalta_sq_opt` and `recstalta_sq_opt`.
  - `prototypes/obspy_signal` (`obspy_bridge` + `libobspy_signal_rattle.so`): `rattle_join(o3 = True, whole_program = True)` + `cc_binary(..., linkopts = ["-fuse-ld=bfd"])`.
- **Integration & Parity:** `gedk_app/build.rs` builds both bridge proof & `.so` under `--features rattle` (no-op on default build); `OBSPY_RATTLE=rust|base|opt|all` all pass `6/6` parity tests at strict **`0 ULP`** across all 8/8 golden files (`0` NaN/Inf, exact lag `-17`).

## Stage 4 — Proved Rattle Optimization
- **Status:** `done` (Lead)
- **Planted-bug rejections (2/2 rejected, cleanly restored & re-tested with `--nocache_test_results`):**
  - `obspy_base`: `while i2 <= n` -> rejected (`rc=1`).
  - `obspy_opt`: `acc - p` in `xcorr_acc_f64x4` -> rejected (`rc=1`).
- **Assembly audit (`objdump -d libobspy_signal_rattle.so`):** `70` `ymm` + `716` `xmm`, `0` panic calls, `0` `ud2` in hot kernels (only 2 in unused `_overflow`/`_panic` stubs).

## Stage 5 — Backport & 3-Way Benchmark
- **Status:** `done` (Lead)
- **Bucket A backport (default pure-Rust `dsp.rs`):** single-pass `sq[i] = pow(data[i], 2.0)` scratch buffer in `stalta` (eliminating 2/3 of `pow()` calls at exact `0 ULP`) + 4-lag-parallel AVX2 `xcorr_lags_rust_avx2` preserving exact left-to-right summation order per lag (with portable scalar fallback).
- **Bucket B (Rattle-only):** 6 `ℚ` seismic trigger/correlation theorems, lane-by-lane `f32x4`/`f64x4` SIMD specs, `0`-`ud2` bounds-check-free sliding STA/LTA and cross-correlation loops.
- **3-Way Pinned Benchmark (`taskset -c 0`, 15 rounds, seed `20261221`, `dsp_flow/obspy_signal/bench/{timings.csv,run.json}`):**

| Case | `gedk-rust-orig` (µs) | `gedk-rattle-opt` (µs \| ×) | `gedk-rust-backport` (µs \| ×) | Capture |
|---|---:|---:|---:|---:|
| `stalta_16k` | `430.00` | `141.38` (`3.04×`) | `142.26` (`3.02×`) | 99.7% |
| `stalta_burst_65k` | `1527.39` | `529.50` (`2.88×`) | `529.64` (`2.88×`) | 100.0% |
| `x_corr_1024_lag64` | `81.36` | `54.09` (`1.50×`) | `23.27` (`3.50×`) | 213.0% |
| `e2e_all_6` | `2765.89` | `1463.57` (`1.89×`) | `1412.15` (`1.96×`) | 103.9% |

- **Gap attribution:** `stalta_16k` (`141.38` vs `142.26 us`) and `stalta_burst_65k` (`529.50` vs `529.64 us`) are neck-and-neck (`Rattle opt` slightly ahead via `0`-`ud2` bounds elimination); on `x_corr_1024_lag64`, pure-Rust AVX2 (`23.27 us`, `3.50×`) leads Rattle (`54.09 us`, `1.50×`) because Rattle's generic `Simd::cast::<f64>()` lowers via scalar lane extract/insert whereas Rust AVX2 emits `vcvtps2pd`.

## Stage 6 — Final Check
- **Status:** `done` — `./dsp_flow/obspy_signal/check` exits `0` (zero axioms, Bazel `2/2` tests, zero-Rattle offline Cargo `6/6`, Rattle `6/6` across all 4 `OBSPY_RATTLE` modes, `orig_snapshot` intact, external `gedk` untouched).
