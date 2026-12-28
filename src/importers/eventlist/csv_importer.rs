use std::{collections::HashMap, path::Path};
use std::io::BufRead;
use std::sync::Arc;

use thiserror::Error;

use crate::{core::utils::Detector, eventlist::eventlist::{AnalysisError, EventList, EventListColumn, EventListColumnType, OwnedEventListColumn}};


#[derive(Debug, Error)]
pub enum CSVImportError {
    #[error("I/O Error")]
    IOError {
        #[from]
        inner: std::io::Error,
    },

    #[error("CSV file has different format than specified")]
    ParseIntError {
        #[from]
        inner: std::num::ParseIntError,
    },


    #[error("CSV file has different format than specified")]
    ParseFloatError {
        #[from]
        inner: std::num::ParseFloatError,
    },

    #[error("Could not assemble EventList")]
    ConstructionError {
        #[from]
        inner: AnalysisError,
    },
}

pub fn import_csv(
    filepath: &Path,
    columns: Vec<(String, EventListColumnType)>,
    sep: &str,
    detector: Detector,
    skip_rows: usize,
    skip_columns: usize,
) -> Result<EventList, CSVImportError> {
    let file = std::fs::File::open(filepath)?;
    let reader = std::io::BufReader::new(file);

    let mut elist_cols: Vec<OwnedEventListColumn> = Vec::new();

    for (_, col_type) in &columns {
        elist_cols.push(match col_type {
            EventListColumnType::U8 => OwnedEventListColumn::U8(Vec::new()),
            EventListColumnType::U16 => OwnedEventListColumn::U16(Vec::new()),
            EventListColumnType::U32 => OwnedEventListColumn::U32(Vec::new()),
            EventListColumnType::U64 => OwnedEventListColumn::U64(Vec::new()),
            EventListColumnType::I8 => OwnedEventListColumn::I8(Vec::new()),
            EventListColumnType::I16 => OwnedEventListColumn::I16(Vec::new()),
            EventListColumnType::I32 => OwnedEventListColumn::I32(Vec::new()),
            EventListColumnType::I64 => OwnedEventListColumn::I64(Vec::new()),
            EventListColumnType::F32 => OwnedEventListColumn::F32(Vec::new()),
            EventListColumnType::F64 => OwnedEventListColumn::F64(Vec::new()),
        });
    }

    for line in reader.lines().skip(skip_rows) {
        let line = line?;

        for (field, column) in line.split(sep).skip(skip_columns).zip(&mut elist_cols) {
            match column {
                OwnedEventListColumn::U8(arr) => {
                    let x: u8 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::U16(arr) => {
                    let x: u16 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::U32(arr) => {
                    let x: u32 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::U64(arr) => {
                    let x: u64 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::I8(arr) => {
                    let x: i8 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::I16(arr) => {
                    let x: i16 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::I32(arr) => {
                    let x: i32 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::I64(arr) => {
                    let x: i64 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::F32(arr) => {
                    let x: f32 = field.parse()?;
                    arr.push(x);
                },
                OwnedEventListColumn::F64(arr) => {
                    let x: f64 = field.parse()?;
                    arr.push(x);
                },
            }
        }
    }

    let mut elist = HashMap::new();

    macro_rules! column_match {
        ($column:expr, $col_name:expr, $elist:expr;
         $( $ctype:ident ),* $(,)?) => {
            match $column {
                $(
                    OwnedEventListColumn::$ctype(arr) => {
                        $elist.insert(
                            $col_name.clone(),
                            EventListColumn::$ctype(Arc::from(arr)),
                        );
                    }
                )*
            }
        };
    }

    for ((col_name, _), col) in columns.iter().zip(elist_cols) {
        column_match!(
            col, col_name, elist;
            U8, U16, U32, U64, I8, I16, I32, I64, F32, F64
        )
    }

    Ok(EventList::try_new(None, detector, elist)?)
}
