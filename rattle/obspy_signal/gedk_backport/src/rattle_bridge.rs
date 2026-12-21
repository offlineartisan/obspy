//! Optional FFI bridge to the proved Rattle `obspy_signal` kernels.
//!
//! Runtime selection via `OBSPY_RATTLE`:
//! - `rust` (default): pure-Rust Bucket A backport
//! - `base`: proved scalar Rattle kernels (`obspy_base`)
//! - `opt` | `all`: proved AVX2/SIMD Rattle kernels (`obspy_opt`)

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RattleMode {
    Rust,
    Base,
    Opt,
}

#[inline]
pub fn current_mode() -> RattleMode {
    match std::env::var("OBSPY_RATTLE").ok().as_deref().map(str::trim) {
        Some("base") => RattleMode::Base,
        Some("opt") | Some("all") => RattleMode::Opt,
        _ => RattleMode::Rust,
    }
}

unsafe extern "C" {
    fn obspy_rattle_stalta_sq_base(
        sq_ptr: *const f64,
        sq_len: usize,
        charfct_ptr: *mut f64,
        charfct_len: usize,
        n: usize,
        nsta: usize,
        nlta: usize,
    );
    fn obspy_rattle_recstalta_sq_base(
        sq_ptr: *const f64,
        sq_len: usize,
        charfct_ptr: *mut f64,
        charfct_len: usize,
        n: usize,
        nsta: usize,
        nlta: usize,
    );
    fn obspy_rattle_xcorr_lags_base(
        tra1_ptr: *const f32,
        tra1_len: usize,
        tra2_ptr: *const f32,
        tra2_len: usize,
        corp_ptr: *mut f64,
        corp_len_cap: usize,
        n: usize,
        eff_lag: usize,
        corp_len: usize,
    );

    fn obspy_rattle_stalta_sq_opt(
        sq_ptr: *const f64,
        sq_len: usize,
        charfct_ptr: *mut f64,
        charfct_len: usize,
        n: usize,
        nsta: usize,
        nlta: usize,
    );
    fn obspy_rattle_recstalta_sq_opt(
        sq_ptr: *const f64,
        sq_len: usize,
        charfct_ptr: *mut f64,
        charfct_len: usize,
        n: usize,
        nsta: usize,
        nlta: usize,
    );
    fn obspy_rattle_xcorr_lags_opt(
        tra1_ptr: *const f32,
        tra1_len: usize,
        tra2_ptr: *const f32,
        tra2_len: usize,
        corp_ptr: *mut f64,
        corp_len_cap: usize,
        n: usize,
        eff_lag: usize,
        corp_len: usize,
    );
}

#[inline]
pub fn stalta_sq(mode: RattleMode, sq: &[f64], charfct: &mut [f64], n: usize, nsta: usize, nlta: usize) {
    unsafe {
        match mode {
            RattleMode::Base => obspy_rattle_stalta_sq_base(
                sq.as_ptr(),
                sq.len(),
                charfct.as_mut_ptr(),
                charfct.len(),
                n,
                nsta,
                nlta,
            ),
            RattleMode::Opt => obspy_rattle_stalta_sq_opt(
                sq.as_ptr(),
                sq.len(),
                charfct.as_mut_ptr(),
                charfct.len(),
                n,
                nsta,
                nlta,
            ),
            RattleMode::Rust => unreachable!(),
        }
    }
}

#[inline]
pub fn recstalta_sq(mode: RattleMode, sq: &[f64], charfct: &mut [f64], n: usize, nsta: usize, nlta: usize) {
    unsafe {
        match mode {
            RattleMode::Base => obspy_rattle_recstalta_sq_base(
                sq.as_ptr(),
                sq.len(),
                charfct.as_mut_ptr(),
                charfct.len(),
                n,
                nsta,
                nlta,
            ),
            RattleMode::Opt => obspy_rattle_recstalta_sq_opt(
                sq.as_ptr(),
                sq.len(),
                charfct.as_mut_ptr(),
                charfct.len(),
                n,
                nsta,
                nlta,
            ),
            RattleMode::Rust => unreachable!(),
        }
    }
}

#[inline]
pub fn xcorr_lags(
    mode: RattleMode,
    tra1: &[f32],
    tra2: &[f32],
    corp: &mut [f64],
    n: usize,
    eff_lag: usize,
    corp_len: usize,
) {
    unsafe {
        match mode {
            RattleMode::Base => obspy_rattle_xcorr_lags_base(
                tra1.as_ptr(),
                tra1.len(),
                tra2.as_ptr(),
                tra2.len(),
                corp.as_mut_ptr(),
                corp.len(),
                n,
                eff_lag,
                corp_len,
            ),
            RattleMode::Opt => obspy_rattle_xcorr_lags_opt(
                tra1.as_ptr(),
                tra1.len(),
                tra2.as_ptr(),
                tra2.len(),
                corp.as_mut_ptr(),
                corp.len(),
                n,
                eff_lag,
                corp_len,
            ),
            RattleMode::Rust => unreachable!(),
        }
    }
}
