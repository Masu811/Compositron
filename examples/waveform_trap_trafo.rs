use std::io::Write;
use std::path::Path;

use compositron::waveforms::transformations::{TransformWaveform, TrapezoidTransform};
use compositron::trace_match;
use compositron::importers::waveforms::lecroy_trc_importer;
use compositron::waveforms::waveform::PulsePolarity;


fn main() -> anyhow::Result<()> {
    let warr = lecroy_trc_importer::import_lecroy_trc(
        Path::new("/var/opt/Waveforms/AMOC_10/C1--AMOC-Test-10--07000.trc"),
        "C1".into(),
        PulsePolarity::Positive,
    )?;

    let trafo = TrapezoidTransform {
        trapezoid_rise_time: 1_500_000.,
        trapezoid_flat_top_time: 1_000_000.,
        input_decay_time: 5_000_000.,
    };

    let wf = warr.get(0);

    let trap = trafo.transform(&wf);

    let mut f = std::fs::File::create("trace_input.csv")?;

    trace_match!(
        &wf.trace,
        wf => {
            for x in wf.iter() {
                writeln!(f, "{}", x)?;
            }
        }
    );

    let mut f = std::fs::File::create("trace_trapezoid.csv")?;

    trace_match!(
        &trap.trace,
        wf => {
            for x in wf.iter() {
                writeln!(f, "{}", x)?;
            }
        }
    );

    Ok(())
}
