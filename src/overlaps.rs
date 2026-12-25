// The converter joins whole segments, so a walk over a join whose segments
// overlap would count the shared bases twice. L lines state overlaps and may
// come before or after the paths that use them. A walk is checked against the
// overlapping links read so far, and at the end of the file the reference and
// the held queries are checked against all of them. A P line's own overlaps
// count only in a file whose L lines state none, because older vg and odgi
// write segment lengths there. In a file that also has 0M links a used overlap
// only warns: the same join may have a 0M line of its own.

use std::collections::HashMap;

use crate::nodes::Nodes;
use crate::reference::Reference;

const ADVICE: &str = "gfa-to-pairwise-paf joins whole segments, so it needs a graph whose \
links are all 0M or *, as minigraph-cactus, pggb and vg write. Tools that remove overlaps, such \
as GetBlunted, do not carry the paths over. If only some queries use overlapping links, name the \
others with --queries.";

// A segment end is the segment's slot times 2, plus 1 for its end.
fn link_key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn leaves(step: i32) -> usize {
    step.unsigned_abs() as usize * 2 + usize::from(step > 0)
}

fn enters(step: i32) -> usize {
    step.unsigned_abs() as usize * 2 + usize::from(step < 0)
}

// Whether a CIGAR overlaps the two segments, or None when the field is not a
// CIGAR (`*`, empty).
fn overlapping(cigar: &[u8]) -> Option<bool> {
    let mut rest = cigar;
    let mut overlaps = false;
    loop {
        let digits = rest.iter().take_while(|b| b.is_ascii_digit()).count();
        let op = *rest.get(digits)?;
        if digits == 0 || !b"MIDNSHP=X".contains(&op) {
            return None;
        }
        overlaps |= !b"HP".contains(&op) && rest[..digits].iter().any(|&d| d != b'0');
        rest = &rest[digits + 1..];
        if rest.is_empty() {
            return Some(overlaps);
        }
    }
}

// An L line that overlaps its segments.
struct Link {
    line: u64,
    text: Vec<u8>,
    // read after a query had been aligned, whose steps are gone
    late: bool,
}

impl Link {
    fn describe(&self) -> String {
        let fields: Vec<_> = self
            .text
            .split(|&b| b == b'\t')
            .map(String::from_utf8_lossy)
            .collect();
        format!(
            "line {}: the L line from segment {}{} to segment {}{} overlaps them by {}",
            self.line, fields[1], fields[2], fields[3], fields[4], fields[5]
        )
    }
}

#[derive(Default)]
pub struct Overlaps {
    links: HashMap<(usize, usize), Link>,
    // links naming a segment whose S line has not been read
    pending: Vec<Link>,
    // the segment count when `pending` was last tried
    tried: usize,
    // the links some parsed walk steps over, and which walk
    used: HashMap<(usize, usize), String>,
    zero_links: bool,
    links_overlap: bool,
    path_claim: Option<String>,
}

impl Overlaps {
    // Takes the common L lines, `0M` with no tags or `*`, without splitting.
    pub fn blunt_link(&mut self, line: &[u8]) -> bool {
        let zero = line.ends_with(b"\t0M");
        self.zero_links |= zero;
        zero || line.ends_with(b"\t*")
    }

    // Any other L line. `aligned` says whether a query has been aligned.
    pub fn link(&mut self, line: &[u8], number: u64, aligned: bool, nodes: &Nodes) {
        match line.split(|&b| b == b'\t').nth(5).and_then(overlapping) {
            None => {}
            Some(false) => self.zero_links = true,
            Some(true) => {
                self.links_overlap = true;
                let link = Link {
                    line: number,
                    text: line.to_vec(),
                    late: aligned,
                };
                self.add(link, nodes);
            }
        }
    }

    fn add(&mut self, link: Link, nodes: &Nodes) {
        let fields: Vec<_> = link.text.split(|&b| b == b'\t').collect();
        let (Some(from), Some(to)) = (nodes.slot(fields[1]), nodes.slot(fields[3])) else {
            self.pending.push(link);
            return;
        };
        let from = from * 2 + usize::from(fields[2] != b"-");
        let to = to * 2 + usize::from(fields[4] == b"-");
        self.links.entry(link_key(from, to)).or_insert(link);
    }

    fn resolve(&mut self, nodes: &Nodes) {
        self.tried = nodes.count;
        for link in std::mem::take(&mut self.pending) {
            self.add(link, nodes);
        }
    }

    fn mark(&mut self, steps: &[i32], walk: impl Fn() -> String) {
        for pair in steps.windows(2) {
            let key = link_key(leaves(pair[0]), enters(pair[1]));
            if self.links.contains_key(&key) {
                self.used.entry(key).or_insert_with(&walk);
            }
        }
    }

    pub fn walk(&mut self, steps: &[i32], nodes: &Nodes, name: &[u8], line: u64) {
        if !self.pending.is_empty() && nodes.count > self.tried {
            self.resolve(nodes);
        }
        if !self.links.is_empty() {
            self.mark(steps, || {
                format!(
                    "{} on line {line} steps from one to the other",
                    String::from_utf8_lossy(name)
                )
            });
        }
    }

    // A P line's fourth column, one CIGAR per join.
    pub fn path(&mut self, field: &[u8], path: &[u8], steps: &[i32], line: u64) {
        if self.zero_links || self.links_overlap || self.path_claim.is_some() || field == b"*" {
            return;
        }
        let cigars: Vec<_> = field.split(|&b| b == b',').collect();
        // any other count is not one per join: older vg and odgi write one
        // `<length>M` per segment
        if cigars.len() + 1 != steps.len() {
            return;
        }
        let Some(join) = cigars
            .iter()
            .position(|cigar| overlapping(cigar) == Some(true))
        else {
            return;
        };
        let names: Vec<_> = path.split(|&b| b == b',').collect();
        self.path_claim = Some(format!(
            "line {line}: the P line overlaps segment {} and segment {} by {}. {ADVICE}",
            String::from_utf8_lossy(names[join]),
            String::from_utf8_lossy(names[join + 1]),
            String::from_utf8_lossy(cigars[join]),
        ));
    }

    // Once the whole file is read.
    pub fn finish<'a>(
        &mut self,
        nodes: &Nodes,
        reference: &Reference,
        held: impl Iterator<Item = (&'a [u8], &'a [i32])>,
    ) -> Result<(), String> {
        self.resolve(nodes);
        if !self.links.is_empty() {
            for (name, steps) in held {
                self.mark(steps, || {
                    format!(
                        "{} steps from one to the other",
                        String::from_utf8_lossy(name)
                    )
                });
            }
        }
        for &(a, b) in self.links.keys() {
            if !self.used.contains_key(&(a, b)) && reference.joins(a, b) {
                let by = "the reference steps from one to the other".to_string();
                self.used.insert((a, b), by);
            }
        }
        let first = self.used.iter().min_by_key(|(key, _)| self.links[key].line);
        if let Some((key, by)) = first {
            let found = format!("{}, and {by}. {ADVICE}", self.links[key].describe());
            if !self.zero_links {
                return Err(found);
            }
            eprintln!(
                "warning: {found} The run goes on because the file also has 0M links; the output \
                 is wrong unless one of them is for this join"
            );
        }
        let late = self.links.values().filter(|link| link.late).count();
        if late > 0 {
            eprintln!(
                "warning: {late} overlapping L lines come after query paths that were already \
                 aligned, which were not checked against them; re-run with --hold-queries to check"
            );
        }
        match self.path_claim.take() {
            Some(claim) if !self.zero_links && !self.links_overlap => Err(claim),
            _ => Ok(()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigars() {
        for blunt in [&b"0M"[..], b"0M0I", b"00M", b"5H", b"3P"] {
            assert_eq!(overlapping(blunt), Some(false), "{blunt:?}");
        }
        for overlap in [&b"55M"[..], b"10M", b"5M1I4M", b"0M3D", b"4="] {
            assert_eq!(overlapping(overlap), Some(true), "{overlap:?}");
        }
        for none in [&b"*"[..], b"", b".", b"55", b"M", b"5M1", b"10J"] {
            assert_eq!(overlapping(none), None, "{none:?}");
        }
    }
}
