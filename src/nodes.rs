use std::collections::HashMap;

const MAX_NODES: usize = 1 << 31;
const UNDEFINED: u32 = u32::MAX;
const SLACK: usize = 1 << 16;

// A segment's slot is its integer id less `base` while the ids stay within a
// window a few times the segment count; any other name moves every later
// lookup to `index`, and slots already handed out keep their meaning.
pub struct Nodes {
    lengths: Vec<u32>,
    base: Option<usize>,
    index: Option<HashMap<Vec<u8>, u32>>,
    reach: usize,
    pub count: usize,
}

#[derive(Debug)]
pub struct Visit {
    pub node: usize,
    pub length: i64,
}

impl Nodes {
    pub fn new() -> Self {
        Nodes {
            lengths: vec![UNDEFINED],
            base: None,
            index: None,
            reach: 0,
            count: 0,
        }
    }

    pub fn len(&self) -> usize {
        self.lengths.len()
    }

    pub fn add(&mut self, name: &[u8], length: usize) -> Result<(), String> {
        let length = u32::try_from(length)
            .ok()
            .filter(|&length| length != UNDEFINED)
            .ok_or_else(|| {
                format!(
                    "segment {} has length {length}",
                    String::from_utf8_lossy(name)
                )
            })?;
        self.count += 1;
        match self.window_slot(name) {
            Some(slot) => {
                if slot >= self.lengths.len() {
                    self.lengths.resize(slot + 1, UNDEFINED);
                }
                self.lengths[slot] = length;
                Ok(())
            }
            None => self.add_indexed(name, length),
        }
    }

    fn window_slot(&mut self, name: &[u8]) -> Option<usize> {
        let id = integer_id(name).filter(|_| self.index.is_none())?;
        let base = *self.base.get_or_insert(id.saturating_sub(SLACK));
        id.checked_sub(base)
            .filter(|&slot| slot > 0 && slot < 4 * self.count + SLACK)
    }

    fn add_indexed(&mut self, name: &[u8], length: u32) -> Result<(), String> {
        if self.index.is_none() {
            if self.reach >= self.lengths.len() {
                return Err(format!(
                    "a walk visits a segment before its S line, and segment {} is outside the \
                     run of integer ids before it; move the S lines ahead of the walks",
                    String::from_utf8_lossy(name)
                ));
            }
            let base = self.base.unwrap_or(0);
            self.index = Some(
                self.lengths
                    .iter()
                    .enumerate()
                    .filter(|&(_, &length)| length != UNDEFINED)
                    .map(|(slot, _)| ((slot + base).to_string().into_bytes(), slot as u32))
                    .collect(),
            );
        }
        let lengths = &mut self.lengths;
        let index = self.index.as_mut().unwrap();
        match index.get(name) {
            Some(&slot) => lengths[slot as usize] = length,
            None => {
                if lengths.len() >= MAX_NODES {
                    return Err("more than 2^31 segments".to_string());
                }
                index.insert(name.to_vec(), lengths.len() as u32);
                lengths.push(length);
            }
        }
        Ok(())
    }

    // The slot of a segment whose S line has been read.
    pub fn slot(&self, name: &[u8]) -> Option<usize> {
        let slot = match &self.index {
            Some(index) => index.get(name).map(|&slot| slot as usize),
            None => integer_id(name)?.checked_sub(self.base?),
        }?;
        self.lengths
            .get(slot)
            .filter(|&&length| length != UNDEFINED)
            .map(|_| slot)
    }

    fn step(&mut self, name: &[u8], reversed: bool) -> Result<i32, String> {
        let slot = match &self.index {
            Some(index) => index.get(name).map(|&slot| slot as usize),
            None => self
                .base
                .and_then(|base| integer_id(name)?.checked_sub(base))
                .filter(|&slot| slot > 0),
        }
        .ok_or_else(|| {
            format!(
                "a walk visits segment {}, which no S line before it defines",
                String::from_utf8_lossy(name)
            )
        })?;
        self.reach = self.reach.max(slot);
        Ok(if reversed {
            -(slot as i32)
        } else {
            slot as i32
        })
    }

    pub fn walk_steps(&mut self, walk: &[u8], steps: &mut Vec<i32>) -> Result<(), String> {
        steps.clear();
        let is_separator = |b: &u8| *b == b'>' || *b == b'<';
        if walk.first().is_some_and(|b| !is_separator(b)) && walk != b"*" {
            return Err(format!(
                "walk {:?} does not start with > or <",
                String::from_utf8_lossy(&walk[..walk.len().min(80)])
            ));
        }
        let mut rest = if walk == b"*" { &[] } else { walk };
        while let Some((&separator, tail)) = rest.split_first() {
            let end = tail.iter().position(is_separator).unwrap_or(tail.len());
            steps.push(self.step(&tail[..end], separator == b'<')?);
            rest = &tail[end..];
        }
        Ok(())
    }

    pub fn path_steps(&mut self, path: &[u8], steps: &mut Vec<i32>) -> Result<(), String> {
        steps.clear();
        for token in path.split(|&b| b == b',') {
            let step = match token.split_last() {
                Some((b'+', name)) => self.step(name, false),
                Some((b'-', name)) => self.step(name, true),
                _ => Err(format!(
                    "path step {:?} does not end in + or -",
                    String::from_utf8_lossy(token)
                )),
            }?;
            steps.push(step);
        }
        Ok(())
    }

    pub fn visit(&self, step: i32) -> Result<Visit, String> {
        let node = step.unsigned_abs() as usize;
        match self.lengths.get(node) {
            Some(&length) if length != UNDEFINED => Ok(Visit {
                node,
                length: i64::from(length),
            }),
            _ => Err(format!(
                "a walk visits segment {}, whose S line is missing or comes after the walk",
                self.base.map_or(node, |base| node + base)
            )),
        }
    }
}

fn integer_id(name: &[u8]) -> Option<usize> {
    (!name.is_empty() && name.len() < 10 && name[0] != b'0' && name.iter().all(u8::is_ascii_digit))
        .then(|| {
            name.iter()
                .fold(0, |id, &b| id * 10 + usize::from(b - b'0'))
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn nodes(segments: &[(&[u8], usize)]) -> Nodes {
        let mut nodes = Nodes::new();
        for &(name, length) in segments {
            nodes.add(name, length).unwrap();
        }
        nodes
    }

    #[test]
    fn integer_ids_then_names() {
        let mut nodes = nodes(&[(b"1", 3), (b"2", 4), (b"4", 1)]);
        let mut steps = Vec::new();
        nodes.walk_steps(b">1<2>4", &mut steps).unwrap();
        assert_eq!(steps, [1, -2, 4]);
        assert!(nodes.visit(3).is_err());
        nodes.add(b"s9", 2).unwrap();
        nodes.walk_steps(b">s9<4>1", &mut steps).unwrap();
        assert_eq!(steps, [5, -4, 1]);
        assert_eq!(nodes.visit(-5).unwrap().length, 2);
        for bad in [&b">s10"[..], b">3", b">>1", b">-4"] {
            assert!(nodes.walk_steps(bad, &mut steps).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn ids_far_from_zero_cost_no_memory() {
        let mut high = nodes(&[(b"61717541", 3), (b"61717543", 4)]);
        assert!(high.len() < 2 * SLACK);
        let mut steps = Vec::new();
        high.path_steps(b"61717541+,61717543-", &mut steps).unwrap();
        assert_eq!(high.visit(steps[1]).unwrap().length, 4);
        assert!(high.path_steps(b"61717542+", &mut steps).is_ok());
        assert!(
            high.visit(steps[0])
                .unwrap_err()
                .contains("segment 61717542")
        );

        let scattered = nodes(&[(b"5", 1), (b"900000000", 2), (b"3", 3)]);
        assert_eq!(scattered.len(), 8);
    }

    #[test]
    fn a_walk_ahead_of_its_s_line() {
        let mut nodes = nodes(&[(b"1", 3)]);
        let mut steps = Vec::new();
        nodes.walk_steps(b">1>2", &mut steps).unwrap();
        assert!(nodes.visit(steps[1]).is_err());
        nodes.add(b"2", 7).unwrap();
        assert_eq!(nodes.visit(steps[1]).unwrap().length, 7);

        nodes.walk_steps(b">9", &mut steps).unwrap();
        assert!(nodes.add(b"named", 1).is_err());
    }

    #[test]
    fn a_walk_starts_with_an_orientation() {
        let mut nodes = nodes(&[(b"1", 3), (b"2", 4)]);
        let mut steps = Vec::new();
        for bad in [&b"1>2"[..], b"1", b"1,2"] {
            assert!(nodes.walk_steps(bad, &mut steps).is_err(), "{bad:?}");
        }
        nodes.walk_steps(b"*", &mut steps).unwrap();
        assert!(steps.is_empty());
    }

    #[test]
    fn path_steps_need_an_orientation() {
        let mut nodes = nodes(&[(b"1", 3)]);
        let mut steps = Vec::new();
        assert!(nodes.path_steps(b"1", &mut steps).is_err());
        assert!(nodes.path_steps(b"", &mut steps).is_err());
    }
}
