use std::collections::{HashMap, HashSet};

use crate::names::Names;
use crate::nodes::Nodes;

pub const NODE_EXTRA: u32 = 2;
const MAX_RANK: usize = (u32::MAX >> 2) as usize - 1;

pub struct Walk {
    pub lo: usize,
    pub hi: usize,
    pub contig: usize,
}

// Every reference walk laid end to end as one ranked step list. A node's
// `pos` packs its first visit's rank + 1 above two flag bits: reversed, and
// NODE_EXTRA when later visits wait in `extra`.
#[derive(Default)]
pub struct Reference {
    pub pos: Vec<u32>,
    pub visited: Vec<u8>,
    pub offsets: Vec<u32>,
    extra: HashMap<usize, Vec<u32>>,
    pub walks: Vec<Walk>,
    pub contigs: Vec<Vec<u8>>,
    contig_ids: Names,
    pub lengths: Vec<i64>,
}

impl Reference {
    pub fn grow(&mut self, nodes: usize) {
        if self.pos.len() < nodes {
            self.pos.resize(nodes, 0);
            self.visited.resize(nodes, 0);
        }
    }

    // Ranks the walk's steps after every earlier reference walk, and returns
    // how many of its steps land on nodes an aligned query walked as private.
    pub fn index_walk(
        &mut self,
        contig: &[u8],
        start: i64,
        steps: &[i32],
        nodes: &Nodes,
    ) -> Result<u64, String> {
        self.grow(nodes.len());
        let lo = self.offsets.len();
        let mut rank = lo;
        let mut offset = start;
        let mut late = 0;
        for &step in steps {
            let visit = nodes.visit(step)?;
            let node = visit.node;
            if rank >= MAX_RANK {
                return Err("the reference has more than 2^30 steps".to_string());
            }
            let packed = (((rank + 1) << 2) as u32) | u32::from(step < 0);
            if self.pos[node] != 0 {
                self.extra.entry(node).or_default().push(packed);
                self.pos[node] |= NODE_EXTRA;
            } else {
                self.pos[node] = packed;
            }
            late += u64::from(self.visited[node]);
            self.offsets.push(u32::try_from(offset).map_err(|_| {
                format!(
                    "reference offset {offset} on {} does not fit 32 bits",
                    String::from_utf8_lossy(contig)
                )
            })?);
            offset += visit.length;
            rank += 1;
        }
        let id = self.contig_ids.id(contig);
        if id.new {
            self.contigs.push(contig.to_vec());
            self.lengths.push(0);
        }
        self.walks.push(Walk {
            lo,
            hi: rank,
            contig: id.id,
        });
        self.lengths[id.id] = self.lengths[id.id].max(offset);
        Ok(late)
    }

    pub fn occurrences(&self, node: usize, first: u32) -> impl Iterator<Item = u32> + '_ {
        let extra = if first & NODE_EXTRA != 0 {
            self.extra[&node].as_slice()
        } else {
            &[]
        };
        std::iter::once(first & !NODE_EXTRA).chain(extra.iter().copied())
    }

    // Whether a reference walk steps between two segment ends (slot times 2,
    // plus 1 for the segment's end).
    pub fn joins(&self, a: usize, b: usize) -> bool {
        // ranks of the steps that leave (or enter) through an end
        let ranks = |end: usize, leaving: bool| {
            let first = self.pos.get(end / 2).copied().unwrap_or(0);
            let reversed = u32::from((end % 2 == 1) != leaving);
            (first != 0)
                .then(|| self.occurrences(end / 2, first))
                .into_iter()
                .flatten()
                .filter(move |packed| packed & 1 == reversed)
                .map(|packed| (packed >> 2) as usize - 1)
        };
        [(a, b), (b, a)].into_iter().any(|(from, to)| {
            let next: HashSet<_> = ranks(to, false).collect();
            ranks(from, true)
                .any(|rank| next.contains(&(rank + 1)) && self.walk_of(rank).hi > rank + 1)
        })
    }

    pub fn walk_of(&self, rank: usize) -> &Walk {
        &self.walks[self.walks.partition_point(|walk| walk.lo <= rank) - 1]
    }
}
