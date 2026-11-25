use crate::names::Names;
use crate::nodes::{Nodes, Visit};
use crate::reference::{NODE_EXTRA, Reference};

const MATCH: u8 = b'=';
const MISMATCH: u8 = b'X';
const INSERTION: u8 = b'I';
const DELETION: u8 = b'D';

pub struct QueryWalk<'a> {
    pub name: &'a [u8],
    pub contig: &'a [u8],
    pub start: i64,
    pub end: i64,
    pub steps: &'a [i32],
}

pub struct Settings {
    pub max_gap: i64,
    pub min_block: i64,
    pub pair_x: bool,
}

pub struct Row {
    pub qstart: i64,
    pub qend: i64,
    pub flipped: bool,
    pub contig: usize,
    pub tstart: i64,
    pub tend: i64,
    pub matches: i64,
    pub columns: i64,
    pub cigar: Vec<u8>,
}

pub struct QueryContig {
    pub name: Vec<u8>,
    pub rows: Vec<Row>,
    pub length: i64,
}

pub struct Query {
    pub name: Vec<u8>,
    pub walks: u64,
    pub anchors: u64,
    pub chains: u64,
    pub matches: i64,
    pub columns: i64,
    pub contigs: Vec<QueryContig>,
    contig_ids: Names,
}

struct Chain {
    lo: usize,
    hi: usize,
    contig: usize,
    flipped: bool,
    qstart: i64,
    tfixed: i64,
    runs: Vec<(i64, u8)>,
}

fn add_run(runs: &mut Vec<(i64, u8)>, length: i64, op: u8) {
    if length != 0 {
        match runs.last_mut() {
            Some(last) if last.1 == op => last.0 += length,
            _ => runs.push((length, op)),
        }
    }
}

fn add_gap(runs: &mut Vec<(i64, u8)>, qgap: i64, rgap: i64, pair_x: bool) {
    let paired = if pair_x { qgap.min(rgap) } else { 0 };
    add_run(runs, paired, MISMATCH);
    add_run(runs, qgap - paired, INSERTION);
    add_run(runs, rgap - paired, DELETION);
}

fn packed_after(last: i64, edge: i64, step4: i64) -> i64 {
    if last == edge {
        -1
    } else {
        ((last + 1) << 2) + step4
    }
}

impl Query {
    fn new(name: Vec<u8>) -> Self {
        Query {
            name,
            walks: 0,
            anchors: 0,
            chains: 0,
            matches: 0,
            columns: 0,
            contigs: Vec::new(),
            contig_ids: Names::default(),
        }
    }

    fn contig(&mut self, name: &[u8]) -> usize {
        let id = self.contig_ids.id(name);
        if id.new {
            self.contigs.push(QueryContig {
                name: name.to_vec(),
                rows: Vec::new(),
                length: 0,
            });
        }
        id.id
    }

    fn emit(&mut self, contig: usize, chain: Chain, qend: i64, tmoving: i64, min_block: i64) {
        let (tstart, tend) = if chain.flipped {
            (tmoving, chain.tfixed)
        } else {
            (chain.tfixed, tmoving)
        };
        if tend - tstart < min_block.max(1) {
            return;
        }
        let mut runs = chain.runs;
        if chain.flipped {
            runs.reverse();
        }
        let matches = runs.iter().filter(|r| r.1 == MATCH).map(|r| r.0).sum();
        let columns = runs.iter().map(|r| r.0).sum();
        let mut cigar = Vec::with_capacity(runs.len() * 4);
        for (length, op) in runs {
            cigar.extend_from_slice(length.to_string().as_bytes());
            cigar.push(op);
        }
        self.contigs[contig].rows.push(Row {
            qstart: chain.qstart,
            qend,
            flipped: chain.flipped,
            contig: chain.contig,
            tstart,
            tend,
            matches,
            columns,
            cigar,
        });
        self.chains += 1;
        self.matches += matches;
        self.columns += columns;
    }
}

pub struct Converter {
    pub settings: Settings,
    pub queries: Vec<Query>,
    query_ids: Names,
}

impl Converter {
    pub fn new(settings: Settings) -> Self {
        Converter {
            settings,
            queries: Vec::new(),
            query_ids: Names::default(),
        }
    }

    pub fn has_query(&self, name: &[u8]) -> bool {
        self.query_ids.contains(name)
    }

    pub fn align(
        &mut self,
        reference: &mut Reference,
        nodes: &Nodes,
        walk: QueryWalk,
    ) -> Result<(), String> {
        let id = self.query_ids.id(walk.name);
        if id.new {
            self.queries.push(Query::new(walk.name.to_vec()));
        }
        let query = &mut self.queries[id.id];
        let contig = query.contig(walk.contig);
        let walked = align_walk(
            &self.settings,
            reference,
            nodes,
            query,
            contig,
            walk.start,
            walk.steps,
        )?;
        let length = &mut query.contigs[contig].length;
        *length = (*length).max(walked).max(walk.end);
        Ok(())
    }
}

// Follows one walk. The chain's hot state lives in locals, and the common
// step, the next reference node with no private bp before it, only lengthens
// the open `=` run.
fn align_walk(
    settings: &Settings,
    reference: &mut Reference,
    nodes: &Nodes,
    query: &mut Query,
    contig: usize,
    start: i64,
    steps: &[i32],
) -> Result<i64, String> {
    reference.grow(nodes.len());
    let Settings {
        max_gap,
        min_block,
        pair_x,
    } = *settings;
    let mut anchors = 0;
    let mut q = start;
    let mut chain: Option<Chain> = None;
    let mut flipped = false;
    let mut last: i64 = 0;
    let mut qend: i64 = 0;
    let mut tmoving: i64 = 0;
    let mut expect: i64 = 0;
    let mut step4: i64 = 4;
    let mut edge: i64 = 0;
    for &step in steps {
        let Visit { node, length } = nodes.visit(step)?;
        let reversed = step < 0;
        let p = reference.pos[node];
        if p == 0 {
            reference.visited[node] = 1;
            q += length;
            continue;
        }
        anchors += 1;
        let orientation = i64::from(reversed ^ flipped);
        if q == qend && i64::from(p) == expect | orientation {
            if let Some(chain) = chain.as_mut() {
                chain.runs.last_mut().unwrap().0 += length;
            }
            qend = q + length;
            last += step4.signum();
            expect = if last == edge { -1 } else { expect + step4 };
            tmoving += if flipped { -length } else { length };
            q += length;
            continue;
        }
        let mut chosen = None;
        if let Some(open) = chain.as_mut() {
            for c in reference.occurrences(node, p) {
                let rank = i64::from(c >> 2) - 1;
                let ahead = if flipped { rank < last } else { rank > last };
                let nearer =
                    chosen.is_none_or(|best| if flipped { rank > best } else { rank < best });
                if ((c & 1 != 0) ^ reversed) == flipped
                    && (open.lo as i64) <= rank
                    && rank < open.hi as i64
                    && ahead
                    && nearer
                {
                    chosen = Some(rank);
                }
            }
            if let Some(rank) = chosen {
                let t = i64::from(reference.offsets[rank as usize]);
                let qgap = q - qend;
                let rgap = if flipped {
                    tmoving - (t + length)
                } else {
                    t - tmoving
                };
                if qgap <= max_gap && rgap <= max_gap {
                    add_gap(&mut open.runs, qgap, rgap, pair_x);
                    add_run(&mut open.runs, length, MATCH);
                    last = rank;
                    qend = q + length;
                    tmoving = if flipped { t } else { t + length };
                    expect = packed_after(last, edge, step4);
                } else {
                    chosen = None;
                }
            }
        }
        if chosen.is_none() {
            if let Some(done) = chain.take() {
                query.emit(contig, done, qend, tmoving, min_block);
            }
            let c = p & !NODE_EXTRA;
            last = i64::from(c >> 2) - 1;
            flipped = (c & 1 != 0) ^ reversed;
            let walk = reference.walk_of(last as usize);
            let t = i64::from(reference.offsets[last as usize]);
            chain = Some(Chain {
                lo: walk.lo,
                hi: walk.hi,
                contig: walk.contig,
                flipped,
                qstart: q,
                tfixed: if flipped { t + length } else { t },
                runs: vec![(length, MATCH)],
            });
            qend = q + length;
            tmoving = if flipped { t } else { t + length };
            step4 = if flipped { -4 } else { 4 };
            edge = if flipped {
                walk.lo as i64
            } else {
                walk.hi as i64 - 1
            };
            expect = packed_after(last, edge, step4);
        }
        q += length;
    }
    if let Some(done) = chain {
        query.emit(contig, done, qend, tmoving, min_block);
    }
    query.walks += 1;
    query.anchors += anchors;
    Ok(q)
}
