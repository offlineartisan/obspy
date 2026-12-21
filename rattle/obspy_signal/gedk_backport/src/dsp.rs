//! Pure-Rust ports of frozen `obspy_signal` (`obspy/obspy` commit `9079f60`) kernels.
//!
//! Numerical contract: **Regime B** (`0 ULP` IEEE-754 parity with the C oracle).
//! Operation order, intermediate rounding widths (`f32` vs `f64`), and loop
//! boundaries match the upstream C implementations in `obspy/signal/src/`.
//!
//! Bucket A optimizations (default zero-Rattle pure Rust):
//! - Single-pass `sq[i] = pow(data[i], 2.0)` in `stalta` (reusable thread-local scratch,
//!   eliminating 2/3 of `pow()` calls at exact 0 ULP).
//! - 4-lag-parallel AVX2 `x_corr_into` cross-correlation preserving exact left-to-right
//!   summation order per lag (0 ULP, scalar fallback).

use std::cell::RefCell;

unsafe extern "C" {
    fn pow(x: f64, y: f64) -> f64;
}

/// Calls glibc `pow(x, 2.0)` to match `gcc -O2 -fno-fast-math` oracle bit-for-bit.
#[inline]
fn pow2_c(x: f64) -> f64 {
    unsafe { pow(x, 2.0) }
}

thread_local! {
    static SQ_SCRATCH: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
}

/// Welford online mean/variance state matching `OnlineMean` in `aic_simple.c`.
#[derive(Clone, Copy, Debug)]
struct OnlineMean {
    mean: f64,
    varsum: f64,
    count: u32,
}

impl OnlineMean {
    #[inline]
    fn init(first_val: f64) -> Self {
        Self {
            mean: first_val,
            varsum: 0.0,
            count: 1,
        }
    }

    #[inline]
    fn update(&mut self, new_val: f64) {
        self.count += 1;
        let delta = new_val - self.mean;
        self.mean += delta / (self.count as f64);
        self.varsum += delta * (new_val - self.mean);
    }
}

/// Output metadata produced by [`x_corr_into`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct XCorrResult {
    pub shift: i32,
    pub coe: f64,
    pub eff_lag: usize,
}

/// Classic STA/LTA trigger matching `stalta.c` (`OPTIMIZED_VERSION`).
///
/// Writes `data.len()` samples into `charfct`.
pub fn stalta(
    data: &[f64],
    charfct: &mut [f64],
    nsta: usize,
    nlta: usize,
) -> Result<(), &'static str> {
    let n = data.len();
    if nsta == 0 || nlta == 0 || nlta < nsta {
        return Err("invalid nsta/nlta window sizes");
    }
    if n < nlta {
        return Err("input shorter than nlta");
    }
    if charfct.len() < n {
        return Err("charfct buffer too short");
    }

    SQ_SCRATCH.with(|cell| {
        let mut sq = cell.borrow_mut();
        if sq.len() < n {
            sq.resize(n, 0.0);
        }
        let sq_slice = &mut sq[..n];
        for i in 0..n {
            sq_slice[i] = pow2_c(data[i]);
        }

        #[cfg(feature = "rattle")]
        {
            let mode = crate::rattle_bridge::current_mode();
            if mode != crate::rattle_bridge::RattleMode::Rust {
                crate::rattle_bridge::stalta_sq(mode, sq_slice, charfct, n, nsta, nlta);
                return;
            }
        }

        let frac = (nlta as f64) / (nsta as f64);
        let mut sta = 0.0_f64;

        for i in 0..nsta {
            sta += sq_slice[i];
            charfct[i] = 0.0;
        }
        let mut lta = sta;
        for i in nsta..nlta {
            let buf = sq_slice[i];
            lta += buf;
            sta += buf - sq_slice[i - nsta];
            charfct[i] = 0.0;
        }
        charfct[nlta - 1] = sta / lta * frac;
        for i in nlta..n {
            let buf = sq_slice[i];
            sta += buf - sq_slice[i - nsta];
            lta += buf - sq_slice[i - nlta];
            charfct[i] = sta / lta * frac;
        }
    });

    Ok(())
}

/// Recursive STA/LTA trigger matching `recstalta.c`.
///
/// Writes `data.len()` samples into `charfct`.
pub fn recstalta(
    data: &[f64],
    charfct: &mut [f64],
    nsta: usize,
    nlta: usize,
) -> Result<(), &'static str> {
    let n = data.len();
    if nsta == 0 || nlta == 0 {
        return Err("invalid nsta/nlta window sizes");
    }
    if charfct.len() < n {
        return Err("charfct buffer too short");
    }
    if n == 0 {
        return Ok(());
    }

    #[cfg(feature = "rattle")]
    {
        let mode = crate::rattle_bridge::current_mode();
        if mode != crate::rattle_bridge::RattleMode::Rust {
            SQ_SCRATCH.with(|cell| {
                let mut sq = cell.borrow_mut();
                if sq.len() < n {
                    sq.resize(n, 0.0);
                }
                let sq_slice = &mut sq[..n];
                sq_slice[0] = 0.0;
                for i in 1..n {
                    sq_slice[i] = pow2_c(data[i]);
                }
                crate::rattle_bridge::recstalta_sq(mode, sq_slice, charfct, n, nsta, nlta);
            });
            return Ok(());
        }
    }

    let csta = 1.0_f64 / (nsta as f64);
    let clta = 1.0_f64 / (nlta as f64);
    let one_minus_csta = 1.0_f64 - csta;
    let one_minus_clta = 1.0_f64 - clta;
    let mut sta = 0.0_f64;
    let mut lta = 0.0_f64;

    charfct[0] = 0.0;
    for i in 1..n {
        let x2 = pow2_c(data[i]);
        sta = csta * x2 + one_minus_csta * sta;
        lta = clta * x2 + one_minus_clta * lta;
        charfct[i] = sta / lta;
    }

    if nlta < n {
        charfct[..nlta].fill(0.0);
    }

    Ok(())
}

/// Simple AIC picker (Maeda 1985) matching `aic_simple.c`.
///
/// Writes `arr.len()` samples into `aic`.
pub fn aic_simple(arr: &[f64], aic: &mut [f64]) -> Result<(), &'static str> {
    let size = arr.len();
    if aic.len() < size {
        return Err("aic buffer too short");
    }
    if size <= 2 {
        aic[..size].fill(0.0);
        return Ok(());
    }

    aic[0] = 0.0;

    let mut o_mean = OnlineMean::init(arr[0]);
    for i in 1..(size - 1) {
        o_mean.update(arr[i]);
        let count_f = o_mean.count as f64;
        aic[i] = count_f * (o_mean.varsum / count_f).ln();
    }

    let mut o_mean = OnlineMean::init(arr[size - 1]);
    for i in (1..=(size - 2)).rev() {
        o_mean.update(arr[i]);
        let count_f = o_mean.count as f64;
        aic[i - 1] += ((o_mean.count - 1) as f64) * (o_mean.varsum / count_f).ln();
    }

    aic[size - 1] = aic[size - 2];

    Ok(())
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn xcorr_lags_rust_avx2(tra1: &[f32], tra2: &[f32], corp: &mut [f64], n: usize, eff_lag: usize) {
    let corp_len = 2 * eff_lag + 1;
    let mut a = 0usize;
    while a + 4 <= eff_lag {
        let l0 = eff_lag - a;
        let l3 = l0 - 3;
        let common_len = n - l0;
        let mut acc = [0.0_f64; 4];
        for b in 0..common_len {
            let t1 = tra1[b];
            let t2 = &tra2[b + l3..b + l3 + 4];
            for lane in 0..4 {
                acc[lane] += (t2[lane] * t1) as f64;
            }
        }
        let c0 = acc[3];
        let mut c1 = acc[2];
        let mut c2 = acc[1];
        let mut c3 = acc[0];
        if common_len < n - (l0 - 1) {
            c1 += (tra2[common_len + (l0 - 1)] * tra1[common_len]) as f64;
        }
        for step in 0..2 {
            let b = common_len + step;
            if b < n - (l0 - 2) {
                c2 += (tra2[b + (l0 - 2)] * tra1[b]) as f64;
            }
        }
        for step in 0..3 {
            let b = common_len + step;
            if b < n - l3 {
                c3 += (tra2[b + l3] * tra1[b]) as f64;
            }
        }
        corp[a] = c0;
        corp[a + 1] = c1;
        corp[a + 2] = c2;
        corp[a + 3] = c3;
        a += 4;
    }
    while a < eff_lag {
        let lag = eff_lag - a;
        let mut acc = 0.0_f64;
        for b in 0..(n - lag) {
            acc += (tra2[b + lag] * tra1[b]) as f64;
        }
        corp[a] = acc;
        a += 1;
    }

    let mut acc_z = 0.0_f64;
    for b in 0..n {
        acc_z += (tra2[b] * tra1[b]) as f64;
    }
    corp[eff_lag] = acc_z;

    let mut a = eff_lag + 1;
    while a + 4 <= corp_len {
        let l0 = a - eff_lag;
        let l3 = l0 + 3;
        let common_p = n - l3;
        let mut acc = [0.0_f64; 4];
        for b in 0..common_p {
            let t2 = tra2[b];
            let t1 = &tra1[b + l0..b + l0 + 4];
            for lane in 0..4 {
                acc[lane] += (t1[lane] * t2) as f64;
            }
        }
        let mut c0 = acc[0];
        let mut c1 = acc[1];
        let mut c2 = acc[2];
        let c3 = acc[3];
        for step in 0..3 {
            let b = common_p + step;
            if b < n - l0 {
                c0 += (tra1[b + l0] * tra2[b]) as f64;
            }
        }
        for step in 0..2 {
            let b = common_p + step;
            if b < n - (l0 + 1) {
                c1 += (tra1[b + (l0 + 1)] * tra2[b]) as f64;
            }
        }
        if common_p < n - (l0 + 2) {
            c2 += (tra1[common_p + (l0 + 2)] * tra2[common_p]) as f64;
        }
        corp[a] = c0;
        corp[a + 1] = c1;
        corp[a + 2] = c2;
        corp[a + 3] = c3;
        a += 4;
    }
    while a < corp_len {
        let lag = a - eff_lag;
        let mut acc = 0.0_f64;
        for b in 0..(n - lag) {
            acc += (tra1[b + lag] * tra2[b]) as f64;
        }
        corp[a] = acc;
        a += 1;
    }
}

fn xcorr_lags_rust_scalar(tra1: &[f32], tra2: &[f32], corp: &mut [f64], n: usize, eff_lag: usize) {
    let corp_len = 2 * eff_lag + 1;
    for a in 0..corp_len {
        let mut acc = 0.0_f64;
        if eff_lag >= a {
            let lag = eff_lag - a;
            for b in 0..(n - lag) {
                acc += (tra2[b + lag] * tra1[b]) as f64;
            }
        } else {
            let lag = a - eff_lag;
            for b in 0..(n - lag) {
                acc += (tra1[b + lag] * tra2[b]) as f64;
            }
        }
        corp[a] = acc;
    }
}

/// Time-domain normalized cross-correlation matching `X_corr` in `xcorr.c`.
///
/// Uses caller-provided scratch buffers `tra1` and `tra2` (zero heap allocation).
/// Requires `tr1.len() == tr2.len()`.
pub fn x_corr_into(
    tr1: &[f32],
    tr2: &[f32],
    corp: &mut [f64],
    tra1: &mut [f32],
    tra2: &mut [f32],
    param: usize,
) -> Result<XCorrResult, &'static str> {
    let n = tr1.len();
    if tr2.len() != n {
        return Err("tr1 and tr2 lengths must match");
    }
    if tra1.len() < n || tra2.len() < n {
        return Err("scratch buffer too short");
    }
    let ndat = i32::try_from(n).map_err(|_| "trace length exceeds i32")?;
    let param_i = i32::try_from(param).map_err(|_| "lag exceeds i32")?;

    let mut len = ndat - 2 * param_i;
    let mut eff_lag_i = param_i;
    if len <= 0 {
        eff_lag_i /= 2;
        len = ndat - 2 * eff_lag_i;
    }
    let eff_lag = usize::try_from(eff_lag_i).map_err(|_| "negative effective lag")?;
    let corp_len = 2 * eff_lag + 1;
    if corp.len() < corp_len {
        return Err("corp buffer too short");
    }

    if len <= eff_lag_i / 2 {
        return Ok(XCorrResult {
            shift: 0,
            coe: 0.0,
            eff_lag,
        });
    }

    // Normalize tr1 (zero mean, max abs amplitude = 1).
    let mut sum = 0.0_f64;
    for &x in tr1 {
        sum += x as f64;
    }
    sum /= n as f64;
    let mean1 = sum as f32;
    for a in 0..n {
        tra1[a] = tr1[a] - mean1;
    }
    let mut flag = if sum.abs() < f64::EPSILON { 1 } else { 0 };
    let mut cmax = 0.0_f64;
    for &x in &tra1[..n] {
        let ax = x.abs() as f64;
        if ax > cmax {
            cmax = ax;
        }
    }
    let inv_cmax1 = cmax as f32;
    for x in &mut tra1[..n] {
        *x /= inv_cmax1;
    }

    // Normalize tr2 (zero mean, max abs amplitude = 1).
    sum = 0.0_f64;
    for &x in tr2 {
        sum += x as f64;
    }
    sum /= n as f64;
    let mean2 = sum as f32;
    for a in 0..n {
        tra2[a] = tr2[a] - mean2;
    }
    cmax = 0.0_f64;
    for &x in &tra2[..n] {
        let ax = x.abs() as f64;
        if ax > cmax {
            cmax = ax;
        }
    }
    let inv_cmax2 = cmax as f32;
    for x in &mut tra2[..n] {
        *x /= inv_cmax2;
    }
    if sum.abs() < f64::EPSILON {
        flag += 1;
    }

    if flag != 0 {
        return Ok(XCorrResult {
            shift: 0,
            coe: 0.0,
            eff_lag,
        });
    }

    #[cfg(feature = "rattle")]
    {
        let mode = crate::rattle_bridge::current_mode();
        if mode != crate::rattle_bridge::RattleMode::Rust {
            crate::rattle_bridge::xcorr_lags(
                mode,
                &tra1[..n],
                &tra2[..n],
                &mut corp[..corp_len],
                n,
                eff_lag,
                corp_len,
            );
        } else {
            #[cfg(target_arch = "x86_64")]
            if std::arch::is_x86_feature_detected!("avx2") {
                unsafe { xcorr_lags_rust_avx2(&tra1[..n], &tra2[..n], corp, n, eff_lag) };
            } else {
                xcorr_lags_rust_scalar(&tra1[..n], &tra2[..n], corp, n, eff_lag);
            }
            #[cfg(not(target_arch = "x86_64"))]
            xcorr_lags_rust_scalar(&tra1[..n], &tra2[..n], corp, n, eff_lag);
        }
    }
    #[cfg(not(feature = "rattle"))]
    {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            unsafe { xcorr_lags_rust_avx2(&tra1[..n], &tra2[..n], corp, n, eff_lag) };
        } else {
            xcorr_lags_rust_scalar(&tra1[..n], &tra2[..n], corp, n, eff_lag);
        }
        #[cfg(not(target_arch = "x86_64"))]
        xcorr_lags_rust_scalar(&tra1[..n], &tra2[..n], corp, n, eff_lag);
    }

    // Argmax over unnormalized correlation matching C loop order.
    cmax = 0.0_f64;
    let mut imax = 0_i32;
    let mut lmax = 0_i32;
    let mut max_idx = 0_usize;
    for a in 0..corp_len {
        let abs_acc = corp[a].abs();
        if abs_acc > cmax {
            cmax = abs_acc;
            imax = (a as i32) - eff_lag_i;
            max_idx = a;
        }
        lmax = imax;
    }

    // Normalize cross-correlation function.
    let mut sum1 = 0.0_f64;
    let mut sum2 = 0.0_f64;
    for a in 0..n {
        sum1 += (tra1[a] * tra1[a]) as f64;
        sum2 += (tra2[a] * tra2[a]) as f64;
    }
    let norm = 1.0_f64 / (sum1.sqrt() * sum2.sqrt());
    for v in &mut corp[..corp_len] {
        *v *= norm;
    }

    Ok(XCorrResult {
        shift: lmax,
        coe: corp[max_idx],
        eff_lag,
    })
}
