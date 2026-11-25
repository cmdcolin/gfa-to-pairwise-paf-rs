use std::collections::HashMap;

#[derive(Default)]
pub struct Names {
    ids: HashMap<Vec<u8>, usize>,
}

pub struct Id {
    pub id: usize,
    pub new: bool,
}

impl Names {
    pub fn id(&mut self, name: &[u8]) -> Id {
        match self.ids.get(name) {
            Some(&id) => Id { id, new: false },
            None => {
                let id = self.ids.len();
                self.ids.insert(name.to_vec(), id);
                Id { id, new: true }
            }
        }
    }

    pub fn contains(&self, name: &[u8]) -> bool {
        self.ids.contains_key(name)
    }
}
