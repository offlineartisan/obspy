use gedk::prelude::*;

/// Minimal headless-safe GEDK view reporting active `obspy_signal` configuration.
pub struct ObspySignalView {
    pub backend: &'static str,
    pub active_kernel: &'static str,
    pub n: usize,
    pub nsta: usize,
    pub nlta: usize,
    pub max_lag: usize,
    pub last_shift: i32,
    pub last_coe: f64,
}

impl Default for ObspySignalView {
    fn default() -> Self {
        Self {
            backend: "rust",
            active_kernel: "stalta",
            n: 16384,
            nsta: 32,
            nlta: 256,
            max_lag: 64,
            last_shift: 0,
            last_coe: 0.0,
        }
    }
}

impl Render for ObspySignalView {
    fn render(&mut self, _window: &mut Window, _cx: &mut Context<Self>) -> impl IntoElement {
        div().flex().flex_col().child(format!(
            "obspy_signal [{}] kernel={} N={} nsta={} nlta={} lag={} shift={} coe={:.4}",
            self.backend,
            self.active_kernel,
            self.n,
            self.nsta,
            self.nlta,
            self.max_lag,
            self.last_shift,
            self.last_coe,
        ))
    }
}
