// The git commit in the provenance line of the mmsat command's tables (mm-io's MMIO_GIT, read by
// mmio::provenance!()). It runs whenever mm-io is in the build (the `fasta` feature, which `cli`
// implies); library builds without it skip it.
fn main() {
    #[cfg(feature = "fasta")]
    mmio::build::emit_git();
}
