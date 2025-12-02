use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

struct UnionFind {
    parent: Vec<usize>,
    size: Vec<usize>,
    node_to_id: HashMap<String, usize>,
    next_id: usize,
}

impl UnionFind {
    fn new() -> Self {
        Self {
            parent: Vec::new(),
            size: Vec::new(),
            node_to_id: HashMap::new(),
            next_id: 0,
        }
    }

    fn get_id(&mut self, node: &str) -> usize {
        if let Some(&id) = self.node_to_id.get(node) {
            id
        } else {
            let id = self.next_id;
            self.node_to_id.insert(node.to_string(), id);
            self.parent.push(id);
            self.size.push(1);
            self.next_id += 1;
            id
        }
    }

    fn find(&mut self, x: usize) -> usize {
        if self.parent[x] != x {
            self.parent[x] = self.find(self.parent[x]);
        }
        self.parent[x]
    }

    fn union(&mut self, x: usize, y: usize) {
        let rx = self.find(x);
        let ry = self.find(y);
        if rx != ry {
            if self.size[rx] < self.size[ry] {
                self.parent[rx] = ry;
                self.size[ry] += self.size[rx];
            } else {
                self.parent[ry] = rx;
                self.size[rx] += self.size[ry];
            }
        }
    }

    fn component_sizes(&mut self) -> Vec<usize> {
        let mut root_sizes = HashMap::new();
        for i in 0..self.next_id {
            let root = self.find(i);
            *root_sizes.entry(root).or_insert(0) += 1;
        }
        let mut sizes: Vec<usize> = root_sizes.values().cloned().collect();
        sizes.sort_unstable_by(|a, b| b.cmp(a));
        sizes
    }
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        eprintln!("Usage: {} <graph.abc>", args[0]);
        return Ok(());
    }

    let file = File::open(&args[1])?;
    let reader = BufReader::new(file);
    let mut uf = UnionFind::new();

    let mut edge_count = 0;
    for line in reader.lines() {
        let line = line?;
        let parts: Vec<&str> = line.trim().split('\t').collect();
        if parts.len() >= 2 {
            let id1 = uf.get_id(parts[0]);
            let id2 = uf.get_id(parts[1]);
            uf.union(id1, id2);
            edge_count += 1;
        }
    }

    let total_nodes = uf.next_id;
    println!("Total nodes: {}", total_nodes);
    println!("Total edges: {}", edge_count);

    let sizes = uf.component_sizes();
    if !sizes.is_empty() {
        let largest_pct = sizes[0] as f64 / total_nodes as f64 * 100.0;
        println!("Largest component: {} nodes ({:.2}%)", sizes[0], largest_pct);
        for (i, &size) in sizes.iter().take(5).enumerate() {
            let pct = size as f64 / total_nodes as f64 * 100.0;
            println!("Component {}: {} nodes ({:.2}%)", i + 1, size, pct);
        }
    }

    Ok(())
}