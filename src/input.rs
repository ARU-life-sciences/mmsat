//! Reading sequence files into the engine (feature `fasta`, on by default).
//!
//! [`find_file`] is the one-call entry point: it reads FASTA, FASTQ or
//! GenBank/EMBL (plain, gzip or BGZF, detected from the content; `-` for
//! stdin) and runs the engine on it in batches, holding about
//! [`ReadOptions::batch_bp`] of sequence at a time. [`read_into`] does the
//! reading for an [`Engine`] you drive yourself.

use crate::engine::{Engine, MAX_SEQ, Params, Report};
use crate::seq::Sequence;
use std::io;
use std::path::Path;

/// How [`find_file_with`] and [`read_into`] read their input. Results do
/// not depend on these settings, only memory and speed do.
#[derive(Clone, Debug)]
pub struct ReadOptions {
    /// Sequence handed to the engine at once (bp). A sequence longer than
    /// this is taken whole. Default 100 Mb: about 1 GB in all for a human
    /// genome on 2 threads.
    pub batch_bp: usize,
    /// Threads decompressing and encoding the input; 0 (the default) uses
    /// rayon's current pool size, at most 8.
    pub threads: usize,
}

impl Default for ReadOptions {
    fn default() -> Self {
        Self { batch_bp: 100_000_000, threads: 0 }
    }
}

/// Finds the tandem arrays in every sequence of a file, with the default
/// [`ReadOptions`]; runs on rayon's current pool (build a
/// [`rayon::ThreadPool`] and call this inside `install` to limit threads).
///
/// ```no_run
/// let report = mmsat::find_file("genome.fa.gz", &mmsat::Params::default())?;
/// for a in &report.arrays {
///     println!("{}\t{}\t{}\t{}", report.seq_name(a), a.start, a.end, a.period());
/// }
/// # Ok::<(), std::io::Error>(())
/// ```
///
/// # Errors
/// When the file cannot be opened or parsed, or holds a sequence longer
/// than [`MAX_SEQ`] (the message says which).
pub fn find_file(path: impl AsRef<Path>, p: &Params) -> io::Result<Report> {
    find_file_with(path, p, &ReadOptions::default())
}

/// [`find_file`] with your own [`ReadOptions`].
///
/// # Errors
/// As [`find_file`].
pub fn find_file_with(path: impl AsRef<Path>, p: &Params, o: &ReadOptions) -> io::Result<Report> {
    let mut e = Engine::new(p.clone());
    read_into(path, &mut e, o)?;
    Ok(e.finish())
}

/// Reads every sequence of a file into `engine`, in batches of about
/// [`ReadOptions::batch_bp`] handed over with [`Engine::push_owned`] (so
/// reading goes on while a batch is worked on); call [`Engine::finish`]
/// afterwards. Returns the number of sequences and their total length.
///
/// # Errors
/// As [`find_file`]. Batches handed over before the error stay pushed; the
/// sequences read since are dropped.
pub fn read_into(path: impl AsRef<Path>, engine: &mut Engine, o: &ReadOptions) -> io::Result<(usize, usize)> {
    let path = path.as_ref();
    let nt = if o.threads == 0 { rayon::current_num_threads().clamp(1, 8) } else { o.threads };
    let mut rd = mmft::open_with_threads(path, nt).map_err(|e| {
        // mmft's message usually names the file already
        let msg = format!("{e:#}");
        other(if msg.contains(&*path.to_string_lossy()) { msg } else { format!("opening {}: {msg}", path.display()) })
    })?;
    let mut b = Batches { e: engine, seqs: Vec::new(), bp: 0, n: 0, total: 0, limit: o.batch_bp.max(1) };
    let format = rd.peek_format().map_err(|e| other(format!("reading {}: {e:#}", path.display())))?;
    let read = if format == Some(mmft::Format::Fastq) {
        (|| -> anyhow::Result<()> {
            while let Some(rec) = rd.next()? {
                b.add(Sequence::from_lines(String::from_utf8_lossy(rec.id()), rec.raw, rec.seq_len()))?;
            }
            Ok(())
        })()
    } else {
        // FASTA (GenBank/EMBL read as FASTA) in pieces, encoded on all
        // threads: a chromosome is never held as text as well as codes
        type Pieces = Vec<(Option<String>, Vec<u8>, bool)>;
        let mut cur: Option<Sequence> = None;
        mmft::fasta_pieces(
            &mut rd,
            nt,
            || (),
            Pieces::new,
            |_, out: &mut Pieces, pc| {
                let name = pc.id().map(|id| String::from_utf8_lossy(id).into_owned());
                out.push((name, Sequence::from_lines("", pc.raw, pc.seq_len()).codes, pc.last));
            },
            |out| {
                for (name, codes, last) in out {
                    match (name, cur.as_mut()) {
                        (Some(name), _) => cur = Some(Sequence { name, codes }),
                        (None, Some(s)) => s.codes.extend_from_slice(&codes),
                        (None, None) => anyhow::bail!("a FASTA piece without its record's header"),
                    }
                    if last {
                        let mut s = cur.take().expect("record in progress");
                        s.codes.shrink_to_fit();
                        b.add(s)?;
                    }
                }
                Ok(true)
            },
        )
    };
    drop(rd);
    match read {
        Ok(()) => {
            if !b.seqs.is_empty() {
                b.e.push_owned(std::mem::take(&mut b.seqs));
            }
            Ok((b.n, b.total))
        }
        Err(e) => match e.downcast::<io::Error>() {
            Ok(e) if e.kind() == io::ErrorKind::InvalidData => Err(e),
            Ok(e) => Err(other(format!("reading {}: {e}", path.display()))),
            Err(e) => Err(other(format!("reading {}: {e:#}", path.display()))),
        },
    }
}

/// Reads known repeat consensuses for [`crate::TemplateParams`]: every
/// record of a FASTA (or FASTQ, GenBank) file, named by its ID.
///
/// # Errors
/// When the file cannot be read, or holds no sequence that is not empty.
pub fn read_templates(path: impl AsRef<Path>) -> io::Result<Vec<crate::Template>> {
    let path = path.as_ref();
    let mut rd = mmft::open(path).map_err(|e| other(format!("opening {}: {e:#}", path.display())))?;
    let mut out = Vec::new();
    while let Some(rec) = rd.next().map_err(|e| other(format!("reading {}: {e:#}", path.display())))? {
        let name = String::from_utf8_lossy(rec.id()).into_owned();
        let bases: Vec<u8> = rec.raw.iter().copied().filter(|c| !c.is_ascii_whitespace()).collect();
        if !bases.is_empty() {
            out.push(crate::Template::from_ascii(name, &bases));
        }
    }
    if out.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, format!("{}: no template sequences", path.display())));
    }
    Ok(out)
}

fn other(msg: String) -> io::Error {
    io::Error::other(msg)
}

/// Sequences gathered into batches of about `limit` bp for the engine.
struct Batches<'a> {
    e: &'a mut Engine,
    seqs: Vec<Sequence>,
    bp: usize,
    n: usize,
    total: usize,
    limit: usize,
}

impl Batches<'_> {
    fn add(&mut self, s: Sequence) -> io::Result<()> {
        if s.len() > MAX_SEQ {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{} is {} bp: mmsat reads sequences of up to {MAX_SEQ} bp (32-bit coordinates)", s.name, s.len()),
            ));
        }
        self.bp += s.len();
        self.n += 1;
        self.total += s.len();
        self.seqs.push(s);
        if self.bp >= self.limit {
            self.e.push_owned(std::mem::take(&mut self.seqs));
            self.bp = 0;
        }
        Ok(())
    }
}
