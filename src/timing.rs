//! Timing lines: developer output on where the time goes (per batch, per stage, per sequence).
//!
//! With the `fasta` feature they are debug lines of the program's mm-io run log, when it has
//! started one (`mmio::log::init`; the `mmsat` command does): shown with `-vv` and always in
//! `--log FILE`. Otherwise, as before, they go to stderr when `MMSAT_TIMING` is set.

/// Whether a timing line would go anywhere: check before costly work for one.
pub(crate) fn on() -> bool {
    #[cfg(feature = "fasta")]
    if mmio::log::enabled(mmio::log::Level::Debug) {
        return true;
    }
    std::env::var_os("MMSAT_TIMING").is_some()
}

/// Writes one timing line (see the module docs).
pub(crate) fn line(args: std::fmt::Arguments<'_>) {
    #[cfg(feature = "fasta")]
    if mmio::log::enabled(mmio::log::Level::Debug) {
        mmio::log::debug!("{args}");
        return;
    }
    if std::env::var_os("MMSAT_TIMING").is_some() {
        eprintln!("{args}");
    }
}

/// A timing line, formatted only when it goes somewhere: `timing!("scan {:.1}s", t)`.
macro_rules! timing {
    ($($arg:tt)+) => {
        if $crate::timing::on() {
            $crate::timing::line(::core::format_args!($($arg)+));
        }
    };
}
pub(crate) use timing;
