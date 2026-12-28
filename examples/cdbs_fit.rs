use std::io::Write;
use std::path::Path;

use compositron::core::utils::{Unit, EcalCorrectionOrder};
use compositron::cdbs::cdbspectrum::{
    Area, Axis, LineshapeParamDefinition, ProjectionBins
};
use compositron::importers::slope_n42_importer::import_slope_n42;


fn main() -> anyhow::Result<()> {
    // Import

    let mut m = import_slope_n42(
        Path::new("../testdata/depth-profile_Copper_0000.n42")
    )?;

    let c = m.cdbs.spectra.get_mut("OAA x OAB").unwrap();

    c.correct_ecal(EcalCorrectionOrder::First)?;

    // S parameter calculation

    let ls_param = LineshapeParamDefinition {
        name: "S",
        num: &[
            Area::CoincAligned {
                width_cel: Unit::KeV(2.),
                width_cml: Unit::KeV(1.),
            },
        ],
        denom: &[
            Area::CoincAligned {
                width_cel: Unit::KeV(10.),
                width_cml: Unit::KeV(1.),
            },
        ],
        in_corrected_peak: false,
    };

    let s = c.calc_lineshape_param(&ls_param)?;

    println!("Calculated S parameter: {} +/- {}", s.val, s.err);

    // Projection onto diagonal

    let p = c.project(
        Axis::CEL,
        ProjectionBins::Linear(Unit::KeV(0.1)),
        Unit::KeV(2.),
        Unit::KeV(10.),
        false
    )?;

    // Write projection to file for inspection

    let mut f = std::fs::File::create("projection.csv").unwrap();

    for elem in p.spectrum.iter() {
        write!(f, "{elem}\n").unwrap();
    }

    Ok(())
}
