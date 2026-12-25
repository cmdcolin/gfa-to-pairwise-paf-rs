mod align;
mod cli;
mod names;
mod nodes;
mod overlaps;
mod reference;

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::process;
use std::time::Instant;

use flate2::read::MultiGzDecoder;

use align::{Converter, QueryWalk, Settings};
use cli::Args;
use nodes::Nodes;
use overlaps::Overlaps;
use reference::Reference;

const PAF_MAPQ: u32 = 255;
const NAMES_SHOWN: usize = 8;

struct Held {
    name: Vec<u8>,
    contig: Vec<u8>,
    start: i64,
    end: i64,
    steps: Vec<i32>,
}

struct PathName {
    name: Vec<u8>,
    contig: Vec<u8>,
    start: i64,
}

pub fn parse_int(text: &[u8]) -> Result<i64, String> {
    std::str::from_utf8(text)
        .ok()
        .and_then(|text| text.parse().ok())
        .ok_or_else(|| format!("not an integer: {:?}", String::from_utf8_lossy(text)))
}

fn open_input(path: Option<&str>) -> Result<BufReader<Box<dyn Read>>, String> {
    let mut raw: Box<dyn Read> = match path {
        None | Some("-") => Box::new(io::stdin()),
        Some(path) => Box::new(File::open(path).map_err(|e| format!("{path}: {e}"))?),
    };
    let mut magic = Vec::with_capacity(2);
    (&mut raw)
        .take(2)
        .read_to_end(&mut magic)
        .map_err(|e| e.to_string())?;
    let gzipped = magic == [0x1f, 0x8b];
    let stream = io::Cursor::new(magic).chain(raw);
    let stream: Box<dyn Read> = if gzipped {
        Box::new(MultiGzDecoder::new(stream))
    } else {
        Box::new(stream)
    };
    Ok(BufReader::with_capacity(1 << 20, stream))
}

fn next_field<'a>(
    fields: &mut impl Iterator<Item = &'a [u8]>,
    line: &[u8],
) -> Result<&'a [u8], String> {
    fields.next().ok_or_else(|| {
        format!(
            "too few fields: {}",
            String::from_utf8_lossy(&line[..line.len().min(80)])
        )
    })
}

fn bound(text: &[u8]) -> Result<i64, String> {
    if text == b"*" { Ok(0) } else { parse_int(text) }
}

fn segment_length<'a>(
    name: &[u8],
    sequence: &[u8],
    mut tags: impl Iterator<Item = &'a [u8]>,
) -> Result<usize, String> {
    if sequence == b"*" {
        let length = tags
            .find_map(|tag| tag.strip_prefix(b"LN:i:"))
            .map_or(Ok(0), parse_int)?;
        usize::try_from(length).map_err(|_| {
            format!(
                "segment {} has length {length}",
                String::from_utf8_lossy(name)
            )
        })
    } else {
        Ok(sequence.len())
    }
}

fn digits(text: &[u8]) -> bool {
    !text.is_empty() && text.iter().all(u8::is_ascii_digit)
}

// A piece of a longer path carries where it starts: vg writes `chr1[100-200]`
// or `chr1[100]`, odgi and pggb `chr1:100-200`, both counting from 0.
fn subrange(name: &[u8]) -> Option<(&[u8], i64)> {
    let split = |at: usize| (&name[..at], &name[at + 1..]);
    let bracketed = name
        .strip_suffix(b"]")
        .and_then(|inner| inner.iter().rposition(|&b| b == b'['))
        .map(split)
        .map(|(contig, range)| (contig, &range[..range.len() - 1]));
    let coloned = name
        .iter()
        .rposition(|&b| b == b':')
        .map(split)
        .filter(|(_, range)| range.contains(&b'-'));
    let (contig, range) = bracketed.or(coloned)?;
    let mut bounds = range.splitn(2, |&b| b == b'-');
    let start = bounds.next().filter(|start| digits(start))?;
    (!contig.is_empty() && bounds.next().is_none_or(digits))
        .then(|| parse_int(start).ok().map(|start| (contig, start)))?
}

// PanSN `sample#hap#contig`; `sample#contig` is haplotype 0, and any other
// name is both sample and contig.
fn path_name(text: &[u8]) -> PathName {
    let (whole, start) = subrange(text).unwrap_or((text, 0));
    let fields: Vec<_> = whole.splitn(3, |&b| b == b'#').collect();
    let (name, contig) = match fields[..] {
        [sample, hap, contig] => ([sample, b"#", hap].concat(), contig),
        [sample, contig] => ([sample, b"#0"].concat(), contig),
        _ => ([whole, b"#0"].concat(), whole),
    };
    PathName {
        name,
        contig: contig.to_vec(),
        start,
    }
}

fn read_contig_lengths(path: Option<&str>) -> Result<HashMap<Vec<u8>, i64>, String> {
    let mut lengths = HashMap::new();
    if let Some(path) = path {
        let text = fs::read(path).map_err(|e| format!("{path}: {e}"))?;
        for line in text.split(|&b| b == b'\n') {
            let mut fields = line
                .split(u8::is_ascii_whitespace)
                .filter(|f| !f.is_empty());
            if let (Some(name), Some(length)) = (fields.next(), fields.next()) {
                lengths.insert(name.to_vec(), parse_int(length)?);
            }
        }
    }
    Ok(lengths)
}

fn contig_length(
    lengths: &HashMap<Vec<u8>, i64>,
    full: &[u8],
    contig: &[u8],
    fallback: i64,
) -> i64 {
    lengths
        .get(full)
        .or_else(|| lengths.get(contig))
        .copied()
        .unwrap_or(fallback)
}

struct Run {
    args: Args,
    started: Instant,
    nodes: Nodes,
    overlaps: Overlaps,
    reference: Reference,
    converter: Converter,
    wanted: Option<HashSet<Vec<u8>>>,
    seen: Vec<Vec<u8>>,
    held: Vec<Held>,
    steps: Vec<i32>,
}

impl Run {
    fn walk(&mut self, name: Vec<u8>, contig: &[u8], start: i64, end: i64) -> Result<(), String> {
        if name == self.args.reference {
            let late = self
                .reference
                .index_walk(contig, start, &self.steps, &self.nodes)?;
            let walk = self.reference.walks.last().unwrap();
            eprintln!(
                "{}#{}: {} steps, {} bp; {:.0}s",
                String::from_utf8_lossy(&self.args.reference),
                String::from_utf8_lossy(contig),
                walk.hi - walk.lo,
                self.reference.lengths[walk.contig],
                self.started.elapsed().as_secs_f64()
            );
            if late > 0 {
                return Err(format!(
                    "{} {}:{start} arrived after a query walk that visits {late} of its nodes had \
                     already been aligned; re-run with --hold-queries",
                    String::from_utf8_lossy(&self.args.reference),
                    String::from_utf8_lossy(contig),
                ));
            }
        } else if self.args.hold_queries || self.reference.walks.is_empty() {
            self.held.push(Held {
                name,
                contig: contig.to_vec(),
                start,
                end,
                steps: self.steps.clone(),
            });
        } else {
            let walk = QueryWalk {
                name: &name,
                contig,
                start,
                end,
                steps: &self.steps,
            };
            self.converter
                .align(&mut self.reference, &self.nodes, walk)?;
        }
        Ok(())
    }

    fn wants(&mut self, name: &[u8]) -> bool {
        if self.seen.len() < NAMES_SHOWN && !self.seen.iter().any(|seen| seen == name) {
            self.seen.push(name.to_vec());
        }
        name == self.args.reference.as_slice()
            || self.wanted.as_ref().is_none_or(|w| w.contains(name))
    }

    fn line(&mut self, line: &[u8], number: u64) -> Result<(), String> {
        let mut fields = line.split(|&b| b == b'\t');
        match fields.next() {
            Some(b"S") => {
                let name = next_field(&mut fields, line)?;
                let sequence = next_field(&mut fields, line)?;
                self.nodes
                    .add(name, segment_length(name, sequence, fields)?)?;
            }
            Some(b"W") => {
                let sample = next_field(&mut fields, line)?;
                let hap = next_field(&mut fields, line)?;
                let name = [sample, b"#", hap].concat();
                if self.wants(&name) {
                    let contig = next_field(&mut fields, line)?;
                    let start = bound(next_field(&mut fields, line)?)?;
                    let end = bound(next_field(&mut fields, line)?)?;
                    self.nodes
                        .walk_steps(next_field(&mut fields, line)?, &mut self.steps)?;
                    self.overlaps.walk(&self.steps, &self.nodes, &name, number);
                    self.walk(name, contig, start, end)?;
                }
            }
            Some(b"P") => {
                let path = path_name(next_field(&mut fields, line)?);
                if self.wants(&path.name) {
                    let segments = next_field(&mut fields, line)?;
                    self.nodes.path_steps(segments, &mut self.steps)?;
                    self.overlaps
                        .walk(&self.steps, &self.nodes, &path.name, number);
                    if let Some(cigars) = fields.next() {
                        self.overlaps.path(cigars, segments, &self.steps, number);
                    }
                    self.walk(path.name, &path.contig, path.start, 0)?;
                }
            }
            Some(b"L") if !self.overlaps.blunt_link(line) => {
                let aligned = !self.converter.queries.is_empty();
                self.overlaps.link(line, number, aligned, &self.nodes);
            }
            _ => {}
        }
        Ok(())
    }

    fn write_paf(
        &self,
        out: &mut impl Write,
        contig_lengths: &HashMap<Vec<u8>, i64>,
    ) -> io::Result<()> {
        let reference = &self.args.reference;
        for query in &self.converter.queries {
            for contig in &query.contigs {
                let qname = [&query.name[..], b"#", &contig.name].concat();
                let qlen = contig_length(contig_lengths, &qname, &contig.name, contig.length);
                for row in &contig.rows {
                    let ref_contig = &self.reference.contigs[row.contig];
                    let tname = [&reference[..], b"#", ref_contig].concat();
                    let tlen = contig_length(
                        contig_lengths,
                        &tname,
                        ref_contig,
                        self.reference.lengths[row.contig],
                    );
                    out.write_all(&qname)?;
                    write!(
                        out,
                        "\t{qlen}\t{}\t{}\t{}\t",
                        row.qstart,
                        row.qend,
                        if row.flipped { '-' } else { '+' }
                    )?;
                    out.write_all(&tname)?;
                    write!(
                        out,
                        "\t{tlen}\t{}\t{}\t{}\t{}\t{PAF_MAPQ}\tcg:Z:",
                        row.tstart, row.tend, row.matches, row.columns
                    )?;
                    out.write_all(&row.cigar)?;
                    out.write_all(b"\n")?;
                }
            }
        }
        out.flush()
    }

    fn write_summary(&self, out: &mut impl Write, consumed: u64, elapsed: f64) -> io::Result<()> {
        for query in &self.converter.queries {
            out.write_all(&query.name)?;
            writeln!(
                out,
                ": {} walks, {} anchors -> {} chains, {} bp =, {} columns",
                query.walks, query.anchors, query.chains, query.matches, query.columns
            )?;
        }
        let unseen: Vec<_> = self
            .args
            .queries
            .iter()
            .flatten()
            .filter(|q| !self.converter.has_query(q))
            .map(|q| String::from_utf8_lossy(q).into_owned())
            .collect();
        let megabytes = consumed as f64 / 1e6;
        writeln!(
            out,
            "{} nodes, {} {} steps on {} walks; {megabytes:.0} MB in {elapsed:.1}s ({:.0} MB/s){}",
            self.nodes.count,
            self.reference.offsets.len(),
            String::from_utf8_lossy(&self.args.reference),
            self.reference.walks.len(),
            megabytes / elapsed.max(1e-9),
            if unseen.is_empty() {
                String::new()
            } else {
                format!("; no walks for {}", unseen.join(","))
            }
        )?;
        out.flush()
    }

    fn write_chrom_sizes(
        &self,
        directory: &str,
        contig_lengths: &HashMap<Vec<u8>, i64>,
    ) -> io::Result<()> {
        fs::create_dir_all(directory)?;
        for query in &self.converter.queries {
            let split = query.name.iter().position(|&b| b == b'#').unwrap();
            let (sample, hap) = (&query.name[..split], &query.name[split + 1..]);
            let mut sizes: Vec<(&[u8], i64)> = query
                .contigs
                .iter()
                .map(|contig| {
                    let full = [&query.name[..], b"#", &contig.name].concat();
                    (
                        contig.name.as_slice(),
                        contig_length(contig_lengths, &full, &contig.name, contig.length),
                    )
                })
                .collect();
            sizes.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
            let file = [sample, b".", hap, b".chrom.sizes"].concat();
            let mut out = BufWriter::new(File::create(
                Path::new(directory).join(String::from_utf8_lossy(&file).as_ref()),
            )?);
            for (contig, size) in sizes {
                out.write_all(contig)?;
                writeln!(out, "\t{size}")?;
            }
            out.flush()?;
        }
        Ok(())
    }
}

fn run(args: Args) -> Result<(), String> {
    let started = Instant::now();
    let mut input = open_input(args.gfa.as_deref())?;
    let contig_lengths = read_contig_lengths(args.contig_lengths.as_deref())?;
    let settings = Settings {
        max_gap: args.max_gap,
        min_block: args.min_block,
        pair_x: args.pair_x,
    };
    let wanted = args.queries.as_ref().map(|q| q.iter().cloned().collect());
    let mut run = Run {
        args,
        started,
        nodes: Nodes::new(),
        overlaps: Overlaps::default(),
        reference: Reference::default(),
        converter: Converter::new(settings),
        wanted,
        seen: Vec::new(),
        held: Vec::new(),
        steps: Vec::new(),
    };
    let mut consumed: u64 = 0;
    let mut number: u64 = 0;
    let mut line = Vec::with_capacity(1 << 20);
    loop {
        line.clear();
        let n = input
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("reading the GFA: {e}"))?;
        if n == 0 {
            break;
        }
        consumed += n as u64;
        let end = line
            .iter()
            .rposition(|b| !matches!(b, b'\n' | b'\r'))
            .map_or(0, |last| last + 1);
        number += 1;
        run.line(&line[..end], number)?;
    }
    let reference_name = String::from_utf8_lossy(&run.args.reference).into_owned();
    if run.reference.walks.is_empty() {
        let seen: Vec<_> = run
            .seen
            .iter()
            .map(|name| String::from_utf8_lossy(name))
            .collect();
        return Err(format!(
            "no {reference_name} walk in the input; is --reference right? (a bare sample means \
             haplotype 0){}",
            if seen.is_empty() {
                String::new()
            } else {
                format!(
                    "\nthe input's paths {}: {}",
                    if seen.len() < NAMES_SHOWN {
                        "are"
                    } else {
                        "start with"
                    },
                    seen.join(", ")
                )
            }
        ));
    }
    run.overlaps.finish(
        &run.nodes,
        &run.reference,
        run.held
            .iter()
            .map(|held| (held.name.as_slice(), held.steps.as_slice())),
    )?;
    for held in std::mem::take(&mut run.held) {
        let walk = QueryWalk {
            name: &held.name,
            contig: &held.contig,
            start: held.start,
            end: held.end,
            steps: &held.steps,
        };
        run.converter.align(&mut run.reference, &run.nodes, walk)?;
    }
    let stdout = io::stdout();
    run.write_paf(
        &mut BufWriter::with_capacity(1 << 20, stdout.lock()),
        &contig_lengths,
    )
    .map_err(|e| format!("writing PAF: {e}"))?;
    if let Some(directory) = run.args.chrom_sizes_dir.as_deref() {
        run.write_chrom_sizes(directory, &contig_lengths)
            .map_err(|e| format!("{directory}: {e}"))?;
    }
    let elapsed = started.elapsed().as_secs_f64();
    run.write_summary(&mut BufWriter::new(io::stderr().lock()), consumed, elapsed)
        .map_err(|e| format!("writing the summary: {e}"))
}

fn main() {
    if let Err(message) = run(cli::parse()) {
        eprintln!("{message}");
        process::exit(1);
    }
}
