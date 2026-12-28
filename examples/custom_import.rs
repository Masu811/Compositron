use std::path::Path;

use compositron::core::{Measurement, MeasurementList};
use compositron::importers::ImportError;
use thiserror::Error;

#[derive(Debug, Error)]
enum MyCustomImportError {
    #[error("Something in my custom importer went wrong")]
    MyExampleError
}

fn import_csv(
    _: &Path
) -> Result<Measurement, Box<dyn std::error::Error + Send + Sync>> {
    let m = Measurement::new();

    if true {
        return Err(Box::new(MyCustomImportError::MyExampleError));
    }

    Ok(m)
}

fn main() -> anyhow::Result<(), ImportError> {
    let filename = "";

    let _ = MeasurementList::from_files(
        &[Path::new(filename)],
        |path| Ok(import_csv(path)?)
    )?;

    Ok(())
}
