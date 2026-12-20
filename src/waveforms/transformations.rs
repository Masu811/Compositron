use std::sync::Arc;

use crate::{trace_match, waveforms::waveform::{Average, Trace, Waveform}};


pub trait TransformWaveform {
    fn transform(&self, waveform: &Waveform) -> Waveform;
}


pub struct InvertY;


impl TransformWaveform for InvertY {
    fn transform(&self, waveform: &Waveform) -> Waveform {
        let mut out = waveform.clone();

        match &waveform.trace {
            Trace::I8(arr) => {
                out.trace = Trace::I8(Arc::from(
                    arr.iter().map(|x| x.saturating_neg()).collect::<Vec<_>>()
                ));
            },
            Trace::I16(arr) => {
                out.trace = Trace::I16(Arc::from(
                    arr.iter().map(|x| x.saturating_neg()).collect::<Vec<_>>()
                ));
            },
            Trace::I32(arr) => {
                out.trace = Trace::I32(Arc::from(
                    arr.iter().map(|x| x.saturating_neg()).collect::<Vec<_>>()
                ));
            },
            Trace::I64(arr) => {
                out.trace = Trace::I64(Arc::from(
                    arr.iter().map(|x| x.saturating_neg()).collect::<Vec<_>>()
                ));
            },
            Trace::F32(arr) => {
                out.trace = Trace::F32(Arc::from(
                    arr.iter().map(|x| -x).collect::<Vec<_>>()
                ));
            },
            Trace::F64(arr) => {
                out.trace = Trace::F64(Arc::from(
                    arr.iter().map(|x| -x).collect::<Vec<_>>()
                ));
            },
        }

        out
    }
}


pub struct ZeroBaseline;


impl TransformWaveform for ZeroBaseline {
    fn transform(&self, waveform: &Waveform) -> Waveform {
        let mut out = waveform.clone();

        let baseline_mean = waveform.params.baseline.unwrap_or(Average { mean: 0., stddev: 0. }).mean;

        match &waveform.trace {
            Trace::I8(arr) => {
                out.trace = Trace::I8(Arc::from(
                    arr.iter().map(|x| x.saturating_sub(baseline_mean as i8)).collect::<Vec<_>>()
                ));
            },
            Trace::I16(arr) => {
                out.trace = Trace::I16(Arc::from(
                    arr.iter().map(|x| x.saturating_sub(baseline_mean as i16)).collect::<Vec<_>>()
                ));
            },
            Trace::I32(arr) => {
                out.trace = Trace::I32(Arc::from(
                    arr.iter().map(|x| x.saturating_sub(baseline_mean as i32)).collect::<Vec<_>>()
                ));
            },
            Trace::I64(arr) => {
                out.trace = Trace::I64(Arc::from(
                    arr.iter().map(|x| x.saturating_sub(baseline_mean as i64)).collect::<Vec<_>>()
                ));
            },
            Trace::F32(arr) => {
                out.trace = Trace::F32(Arc::from(
                    arr.iter().map(|x| x - baseline_mean as f32).collect::<Vec<_>>()
                ));
            },
            Trace::F64(arr) => {
                out.trace = Trace::F64(Arc::from(
                    arr.iter().map(|x| x - baseline_mean).collect::<Vec<_>>()
                ));
            },
        }

        out
    }
}


pub struct SlidingWindowAverage {
    pub window_size: usize,
}


impl TransformWaveform for SlidingWindowAverage {
    fn transform(&self, waveform: &Waveform) -> Waveform {
        let mut out = waveform.clone();

        let a = self.window_size / 2;
        let b = self.window_size - a;

        let n = self.window_size as f64;

        let arr = trace_match!(
            &waveform.trace,
            arr => {
                let promoted = arr.iter().map(|&x| x as f64).collect::<Vec<_>>();

                (a..arr.len()-b)
                    .map(|i| promoted[(i - a)..(i + b)].iter().sum::<f64>() / n)
                    .collect::<Vec<f64>>()
            }
        );

        out.trace = Trace::F64(Arc::from(arr));

        out
    }
}


pub struct DownsampleStride(pub usize);


impl TransformWaveform for DownsampleStride {
    fn transform(&self, waveform: &Waveform) -> Waveform {
        let mut out = waveform.clone();

        match &waveform.trace {
            Trace::I8(arr) => {
                out.trace = Trace::I8(Arc::from(
                    arr.iter().copied().step_by(self.0).collect::<Vec<_>>()
                ));
            },
            Trace::I16(arr) => {
                out.trace = Trace::I16(Arc::from(
                    arr.iter().copied().step_by(self.0).collect::<Vec<_>>()
                ));
            },
            Trace::I32(arr) => {
                out.trace = Trace::I32(Arc::from(
                    arr.iter().copied().step_by(self.0).collect::<Vec<_>>()
                ));
            },
            Trace::I64(arr) => {
                out.trace = Trace::I64(Arc::from(
                    arr.iter().copied().step_by(self.0).collect::<Vec<_>>()
                ));
            },
            Trace::F32(arr) => {
                out.trace = Trace::F32(Arc::from(
                    arr.iter().copied().step_by(self.0).collect::<Vec<_>>()
                ));
            },
            Trace::F64(arr) => {
                out.trace = Trace::F64(Arc::from(
                    arr.iter().copied().step_by(self.0).collect::<Vec<_>>()
                ));
            },
        }

        out
    }
}


pub struct DownsampleAverage(pub usize);


impl TransformWaveform for DownsampleAverage {
    fn transform(&self, waveform: &Waveform) -> Waveform {
        let mut out = waveform.clone();

        out.trace = Trace::F64(Arc::from(
            trace_match!(
                &waveform.trace,
                arr => arr.chunks(self.0).map(
                    |chunk| chunk.iter().map(|&x| x as f64).sum::<f64>() / chunk.len() as f64
                ).collect::<Vec<_>>()
            )
        ));

        out
    }
}


pub struct TrapezoidTransform {
    pub trapezoid_rise_time: f64,
    pub trapezoid_flat_top_time: f64,
    pub input_decay_time: f64,
}


impl TransformWaveform for TrapezoidTransform {
    fn transform(&self, waveform: &Waveform) -> Waveform {
        // See Jordanov, 1994
        let k = self.trapezoid_rise_time / waveform.time_channel_disp;
        let l = k + self.trapezoid_flat_top_time / waveform.time_channel_disp;

        let m = self.input_decay_time / waveform.time_channel_disp;

        let k = k as usize;
        let l = l as usize;

        let n_idcs = waveform.trace.len().saturating_sub(k + l);

        let mut s = vec![0.; n_idcs];

        let mut p = 0.;

        trace_match!(
            &waveform.trace,
            v => {
                for i in (0..n_idcs).skip(1) {
                    let d = v[i + k + l] as f64
                        - v[i + l] as f64
                        - v[i + k] as f64
                        + v[i] as f64;

                    p += d;

                    s[i] = s[i - 1] + p + m * d;
                }
            }
        );

        let mut out = waveform.clone();
        out.trace = Trace::F64(Arc::from(s));
        out
    }
}
