use levenberg_marquardt::{LeastSquaresProblem, LevenbergMarquardt};
use nalgebra::{DMatrix, DVector, Dyn, Owned};

use crate::core::fitting::{BoundedLeastSquaresProblem, FitParam, FitStatistics, FitStatus, LMFitError, SimpleFitParam};


struct DetectorResponseProblem {
    x: DVector<f64>,
    y: DVector<f64>,
    p: DVector<f64>,
    params: Vec<FitParam>,
    transformed_params: DVector<f64>,
    transforms: Vec<fn (f64, &FitParam) -> f64>,
    diffs: Vec<fn (f64, &FitParam) -> f64>,
}


impl LeastSquaresProblem<f64, Dyn, Dyn> for DetectorResponseProblem {
    type ParameterStorage = Owned<f64, Dyn>;
    type ResidualStorage = Owned<f64, Dyn>;
    type JacobianStorage = Owned<f64, Dyn, Dyn>;

    fn set_params(&mut self, params: &DVector<f64>) {
        self.p.copy_from(params);
        for i in 0..params.len() {
            self.transformed_params[i] = self.transforms[i](
                params[i], &self.params[i]
            );
        }
    }

    fn params(&self) -> DVector<f64> {
        self.p.clone()
    }

    fn residuals(&self) -> Option<DVector<f64>> {
        // see Jordanov, 1994
        // f(t) = a * (exp(-(t-t0) / t_decay) - exp(-(t-t0) / t_rise)) + c if t > t0 else 0
        // (actually, a = l / (t_decay - t_rise), but the form above is more stable)
        let amp = self.transformed_params[0];
        let t0 = self.transformed_params[1];
        let t_rise = self.transformed_params[2];
        let t_decay = self.transformed_params[3];
        let c = self.transformed_params[4];

        let one_over_t_rise = 1. / t_rise;
        let one_over_t_decay = 1. / t_decay;

        let f = self.x.map(|x| {
            let u = x - t0;
            if u > 0. {
                amp * ((-u * one_over_t_decay).exp() - (-u * one_over_t_rise).exp()) + c
            } else {
                c
            }
        });

        let r = &self.y - f;

        Some(r)
    }

    fn jacobian(&self) -> Option<DMatrix<f64>> {
        let mut j = DMatrix::zeros(self.y.len(), 5);

        let amp = self.transformed_params[0];
        let t0 = self.transformed_params[1];
        let t_rise = self.transformed_params[2];
        let t_decay = self.transformed_params[3];

        let diff_amp = self.diffs[0](self.p[0], &self.params[0]);
        let diff_t0 = self.diffs[1](self.p[1], &self.params[1]);
        let diff_t_rise = self.diffs[2](self.p[2], &self.params[2]);
        let diff_t_decay = self.diffs[3](self.p[3], &self.params[3]);
        let diff_c = self.diffs[4](self.p[4], &self.params[4]);

        let one_over_t_rise = 1. / t_rise;
        let one_over_t_decay = 1. / t_decay;

        for (i, x) in self.x.iter().enumerate() {
            let u = x - t0;

            j[(i, 4)] = -diff_c;

            if u <= 0. {
                continue;
            }

            let a = (-u * one_over_t_decay).exp();
            let b = (-u * one_over_t_rise).exp();

            j[(i, 0)] = -(a - b) * diff_amp;
            j[(i, 1)] = -amp * (a * one_over_t_decay - b * one_over_t_rise) * diff_t0;
            j[(i, 2)] = amp * b * u * one_over_t_rise * one_over_t_rise * diff_t_rise;
            j[(i, 3)] = -amp * a * u * one_over_t_decay * one_over_t_decay * diff_t_decay;
        }

        Some(j)
    }
}


impl BoundedLeastSquaresProblem for DetectorResponseProblem {
    fn diffs(&self) -> &Vec<fn (f64, &FitParam) -> f64> {
        &self.diffs
    }

    fn param_data(&self, i: usize) -> &FitParam {
        &self.params[i]
    }
}


pub struct DetectorResponseParams {
    pub pulse_amplitude: SimpleFitParam,
    pub pulse_start_time: SimpleFitParam,
    pub pulse_rise_time: SimpleFitParam,
    pub pulse_decay_time: SimpleFitParam,
    pub baseline: SimpleFitParam,
    pub pulse_area: SimpleFitParam,
}


pub struct DetectorResponseFitResult {
    pub params: DetectorResponseParams,
    pub stats: FitStatistics,
}


pub fn fit_detector_response(
    x: &[f64], y: &[f64], init: &[f64]
) -> Result<DetectorResponseFitResult, LMFitError> {
    let mut params = Vec::new();

    params.push(FitParam::new(init[0]).min(0.));  // amp
    params.push(FitParam::new(init[1]));  // t0
    params.push(FitParam::new(init[2]).min(0.1).fixed());  // t_rise
    params.push(FitParam::new(init[3]).min(0.1).fixed());  // t_decay
    params.push(FitParam::new(init[4]));  // c

    let transforms = params.iter().map(|param| param.transform).collect();
    let backtransforms = params.iter().map(|param| param.backtransform).collect::<Vec<_>>();
    let diffs = params.iter().map(|param| param.diff).collect();

    let mut p = Vec::new();

    for i in 0..init.len() {
        p.push(backtransforms[i](init[i], &params[i]));
    }

    let problem = DetectorResponseProblem {
        x: DVector::from_column_slice(x),
        y: DVector::from_column_slice(y),
        p: DVector::from_column_slice(&p),
        params,
        transformed_params: DVector::from_column_slice(init),
        transforms,
        diffs,
    };

    let (result, report) = LevenbergMarquardt::new().minimize(problem);

    if !report.termination.was_successful() {
        let fit_status = FitStatus { termination: report.termination };
        return Err(LMFitError::Failure { info: fit_status.repr().into() });
    }

    let stats = result.stats(report).unwrap();

    let errs = stats.err.clone().unwrap_or(DVector::from_element(p.len(), f64::NAN));
    let vals = result.transformed_params;

    let pulse_area = vals[0] / (vals[3] - vals[2]);
    let dpulse_area = pulse_area * (
        (errs[0] / vals[0]).powi(2)
        + (errs[2].powi(2) + errs[3].powi(2)) / (vals[3] - vals[2]).powi(4)
    ).sqrt();

    let params = DetectorResponseParams {
        pulse_amplitude: SimpleFitParam { val: vals[0], err: errs[0] },
        pulse_start_time: SimpleFitParam { val: vals[1], err: errs[1] },
        pulse_rise_time: SimpleFitParam { val: vals[2], err: errs[2] },
        pulse_decay_time: SimpleFitParam { val: vals[3], err: errs[3] },
        baseline: SimpleFitParam { val: vals[4], err: errs[4] },
        pulse_area: SimpleFitParam { val: pulse_area, err: dpulse_area },
    };

    Ok(DetectorResponseFitResult { params, stats })
}
