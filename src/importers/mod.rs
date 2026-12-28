pub mod meps_dat_importer;
pub mod nepomuc_png_importer;
pub mod slope_n42_importer;
pub mod eventlist;
pub mod waveforms;

use thiserror::Error;


#[derive(Debug, Error)]
pub enum ImportError {
    #[error("Error during data import")]
    IOError {
        #[from]
        source: std::io::Error,
    },

    #[error("Error during data import")]
    SlopeN42ImportError {
        #[from]
        source: slope_n42_importer::ImportError,
    },

    #[error("Error during data import")]
    MePSDatImportError {
        #[from]
        source: meps_dat_importer::ImportError,
    },

    #[error("Error during data import")]
    CustomImporterError {
        #[from]
        #[source]
        source: Box<dyn std::error::Error + Send + Sync>,
    },
}
