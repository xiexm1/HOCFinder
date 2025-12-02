use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use clap::Parser;
use ahash::{AHashMap, AHashSet};
use std::collections::HashSet;
use rayon;

#[derive(Parser)]
#[command(author, version, about)]
struct Args {
    /// Directory containing .one2many files
    #[arg(long)]
    one2many_dir: String,

    /// Directory containing .bed files (named as Species.bed)
    #[arg(long)]
    bed_dir: String,

    /// Directory containing .i1.blocks files
    #[arg(long)]
    iblocks_dir: String,

    /// Subgenome config file: Species<tab>subgenome<tab>chr1,chr2,...
    #[arg(long)]
    subgenome_file: String,

    /// Output directory
    #[arg(long)]
    output_dir: String,

    /// MCL inflation parameter
    #[arg(long, default_value_t = 2.0)]
    mcl_inflation: f64,

    /// Max tandem distance (in genes)
    #[arg(long, default_value_t = 5)]
    max_tandem_dist: usize,

    /// Output prefix (e.g., HOC)
    #[arg(long, default_value = "HOC")]
    output_prefix: String,

    /// Number of threads
    #[arg(long, default_value_t = 14)]
    threads: usize,
}

// Gene info: (chr, start, end, species)
type GeneInfo = (String, u64, u64, String);
// (species, chr) -> subgenome
type ChrSubgenomeMap = AHashMap<(String, String), String>;
// gene_id -> full_genome_name (e.g., "Glycine_max_subG")
type GeneGenomeMap = AHashMap<String, String>;

fn main() -> std::io::Result<()> {
    let args = Args::parse();
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .unwrap();

    std::fs::create_dir_all(&args.output_dir)?;

    // Step 1: Build Homology-Synteny graph and get gene_genome mapping
    let abc_path = format!("{}/homology_graph.abc", args.output_dir);
    let gene_genome_map: GeneGenomeMap;
    if !Path::new(&abc_path).exists() {
        eprintln!("==== Building Homology-Synteny graph ====");
        let start = std::time::Instant::now();
        gene_genome_map = build_homology_graph(
            &args.one2many_dir,
            &args.bed_dir,
            &args.iblocks_dir,
            &args.subgenome_file,
            args.max_tandem_dist,
            &abc_path,
        )?;
        eprintln!("Graph building completed in {:?}", start.elapsed());
    } else {
        eprintln!("Using existing homology graph: {}", abc_path);
        let chr_subg_map = load_chr_subgenome_map(&args.subgenome_file)?;
        let (_, gg_map) = load_gene_positions_and_genome_map(&args.bed_dir, &chr_subg_map)?;
        gene_genome_map = gg_map;
    }

    // Step 2: Run MCL
    let mcl_path = format!("{}/mcl_clusters.txt", args.output_dir);
    if !Path::new(&mcl_path).exists() {
        eprintln!("==== Running MCL clustering ====");
        let start = std::time::Instant::now();
        run_mcl(&abc_path, &mcl_path, args.mcl_inflation, args.threads)?;
        eprintln!("MCL completed in {:?}", start.elapsed());
    } else {
        eprintln!("Using existing MCL clusters: {}", mcl_path);
    }

    // Step 3: Build all HOC output files
    let ordered_genomes = load_ordered_genomes(&args.subgenome_file)?;
    build_hoc_outputs(
        &mcl_path,
        &gene_genome_map,
        &ordered_genomes,
        &args.output_dir,
        &args.output_prefix,
    )?;

    eprintln!("==== GoldMiner-HOCFinder Pipeline Completed Successfully ====");
    Ok(())
}

fn load_chr_subgenome_map(path: &str) -> std::io::Result<ChrSubgenomeMap> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut map = AHashMap::new();

    for line in reader.lines() {
        let line = line?;
        let parts: Vec<&str> = line.trim().split('\t').collect();
        if parts.len() < 3 {
            continue;
        }
        let species = parts[0].to_string();
        let subg = parts[1].to_string();
        let chr_list = parts[2];
        for chr in chr_list.split(',') {
            let chr = chr.trim().to_string();
            let key = (species.clone(), chr);
            map.insert(key, subg.clone());
        }
    }
    Ok(map)
}

fn load_species_list(subgenome_file: &str) -> std::io::Result<HashSet<String>> {
    let file = File::open(subgenome_file)?;
    let reader = BufReader::new(file);
    let mut species_set = HashSet::new();

    for line in reader.lines() {
        let line = line?;
        let parts: Vec<&str> = line.trim().split('\t').collect();
        if parts.len() >= 2 {
            let species = parts[0].to_string();
            species_set.insert(species);
        }
    }
    Ok(species_set)
}

fn load_ordered_genomes(subgenome_file: &str) -> std::io::Result<Vec<String>> {
    let file = File::open(subgenome_file)?;
    let reader = BufReader::new(file);
    let mut genomes = Vec::new();
    let mut seen = std::collections::HashSet::new();

    for line in reader.lines() {
        let line = line?;
        let parts: Vec<&str> = line.trim().split('\t').collect();
        if parts.len() >= 2 {
            let species = parts[0];
            let subg = parts[1];
            let genome = format!("{}_{}", species, subg);
            if seen.insert(genome.clone()) {
                genomes.push(genome);
            }
        }
    }
    Ok(genomes)
}

fn load_gene_positions_and_genome_map(
    bed_dir: &str,
    chr_subg_map: &ChrSubgenomeMap,
) -> std::io::Result<(AHashMap<String, GeneInfo>, GeneGenomeMap)> {
    let mut gene_info = AHashMap::new();
    let mut gene_genome = AHashMap::new();
    
    let mut species_set = HashSet::new();
    for ((species, _), _) in chr_subg_map.iter() {
        species_set.insert(species.clone());
    }
    
    for entry in std::fs::read_dir(bed_dir)? {
        let entry = entry?;
        let path = entry.path();
        if let Some(ext) = path.extension() {
            if ext == "bed" {
                let species = path.file_stem().unwrap().to_str().unwrap().to_string();
                
                if !species_set.contains(&species) {
                    continue;
                }
                
                let file = File::open(&path)?;
                let reader = BufReader::new(file);
                for line in reader.lines() {
                    let line = line?;
                    let parts: Vec<&str> = line.trim().split('\t').collect();
                    if parts.len() >= 4 {
                        let chr = parts[0].to_string();
                        let start = parts[1].parse::<u64>().unwrap_or(0);
                        let end = parts[2].parse::<u64>().unwrap_or(0);
                        let gene_id = parts[3].to_string();

                        gene_info.insert(gene_id.clone(), (chr.clone(), start, end, species.clone()));

                        if let Some(subg) = chr_subg_map.get(&(species.clone(), chr)) {
                            let genome_name = format!("{}_{}", species, subg);
                            gene_genome.insert(gene_id, genome_name);
                        }
                    }
                }
            }
        }
    }
    Ok((gene_info, gene_genome))
}

fn build_homology_graph(
    one2many_dir: &str,
    bed_dir: &str,
    iblocks_dir: &str,
    subgenome_file: &str,
    max_tandem_dist: usize,
    output_abc: &str,
) -> std::io::Result<GeneGenomeMap> {
    let chr_subg_map = load_chr_subgenome_map(subgenome_file)?;
    let species_set = load_species_list(subgenome_file)?;
    let (gene_info, gene_genome) = load_gene_positions_and_genome_map(bed_dir, &chr_subg_map)?;
    eprintln!("Loaded {} genes", gene_info.len());

    let file = File::create(output_abc)?;
    let mut writer = BufWriter::new(file);
    let mut seen_edges = AHashSet::default();

    let mut write_edge = |g1: &str, g2: &str, weight: f64| -> std::io::Result<()> {
        if g1 == g2 {
            return Ok(());
        }
        let (a, b) = if g1 <= g2 { (g1.to_string(), g2.to_string()) } else { (g2.to_string(), g1.to_string()) };
        if seen_edges.insert((a.clone(), b.clone())) {
            writeln!(writer, "{}\t{}\t{:.4}", a, b, weight)?;
        }
        Ok(())
    };

    eprintln!("Adding tandem edges...");
    add_tandem_edges_streamed(&gene_info, max_tandem_dist, &mut write_edge)?;

    eprintln!("Adding homology edges...");
    add_homology_edges_streamed(one2many_dir, &species_set, &mut write_edge)?;

    eprintln!("Adding synteny edges...");
    add_synteny_edges_streamed(iblocks_dir, &species_set, &mut write_edge)?;

    writer.flush()?;
    Ok(gene_genome)
}

fn add_tandem_edges_streamed<F>(
    gene_info: &AHashMap<String, GeneInfo>,
    max_dist: usize,
    mut write_edge: F,
) -> std::io::Result<()>
where
    F: FnMut(&str, &str, f64) -> std::io::Result<()>,
{
    let mut genome_chr_genes: AHashMap<(String, String), Vec<String>> = AHashMap::new();
    for (gene, (chr, _, _, genome)) in gene_info {
        genome_chr_genes.entry((genome.clone(), chr.clone())).or_default().push(gene.clone());
    }

    for (_, genes) in genome_chr_genes.iter_mut() {
        genes.sort_by_key(|g| gene_info[g].1);

        for i in 0..genes.len() {
            for j in (i + 1)..std::cmp::min(i + 1 + max_dist, genes.len()) {
                let g1 = &genes[i];
                let g2 = &genes[j];
                let gap = j - i;
                let weight = 1.0 / (gap as f64);
                write_edge(g1, g2, weight)?;
            }
        }
    }
    Ok(())
}

fn is_species_in_filename(filename: &str, species_set: &HashSet<String>) -> bool {
    let parts: Vec<&str> = filename.split(&['.', '_']).collect();
    for part in parts {
        if species_set.contains(part) {
            return true;
        }
    }
    false
}

fn add_homology_edges_streamed<F>(
    one2many_dir: &str,
    species_set: &HashSet<String>,
    mut write_edge: F,
) -> std::io::Result<()>
where
    F: FnMut(&str, &str, f64) -> std::io::Result<()>,
{
    for entry in std::fs::read_dir(one2many_dir)? {
        let entry = entry?;
        let path = entry.path();
        if let Some(filename) = path.file_name() {
            if let Some(filename_str) = filename.to_str() {
                if filename_str.ends_with(".one2many") && is_species_in_filename(filename_str, species_set) {
                    let file = File::open(&path)?;
                    let reader = BufReader::new(file);
                    for line in reader.lines() {
                        let line = line?;
                        let parts: Vec<&str> = line.trim().split('\t').collect();
                        if parts.len() >= 3 {
                            let g1 = parts[0];
                            let g2 = parts[1];
                            let score: f64 = parts[2].parse().unwrap_or(0.0);
                            write_edge(g1, g2, score / 100.0)?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn add_synteny_edges_streamed<F>(
    iblocks_dir: &str,
    species_set: &HashSet<String>,
    mut write_edge: F,
) -> std::io::Result<()>
where
    F: FnMut(&str, &str, f64) -> std::io::Result<()>,
{
    for entry in std::fs::read_dir(iblocks_dir)? {
        let entry = entry?;
        let path = entry.path();
        if let Some(filename) = path.file_name() {
            if let Some(filename_str) = filename.to_str() {
                if filename_str.ends_with(".i1.blocks") && is_species_in_filename(filename_str, species_set) {
                    let file = File::open(&path)?;
                    let reader = BufReader::new(file);
                    for line in reader.lines() {
                        let line = line?;
                        let parts: Vec<&str> = line.trim().split('\t').collect();
                        if parts.len() >= 2 && parts[1] != "." {
                            let g1 = parts[0];
                            let g2 = parts[1];
                            write_edge(g1, g2, 2.0)?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn run_mcl(input_abc: &str, output_clusters: &str, inflation: f64, num_threads: usize) -> std::io::Result<()> {
    let output = std::process::Command::new("mcl")
        .arg(input_abc)
        .arg("--abc")
        .arg("-I")
        .arg(inflation.to_string())
        .arg("-te") 
        .arg(num_threads.to_string())
        .arg("-o")
        .arg(output_clusters)
        .output()
        .expect("Failed to execute MCL");

    if !output.status.success() {
        eprintln!("MCL stderr: {}", String::from_utf8_lossy(&output.stderr));
        eprintln!("MCL stdout: {}", String::from_utf8_lossy(&output.stdout));
        panic!("MCL failed");
    }
    Ok(())
}

fn build_hoc_outputs(
    mcl_path: &str,
    gene_genome: &GeneGenomeMap,
    ordered_genomes: &[String],
    output_dir: &str,
    output_prefix: &str,
) -> std::io::Result<()> {
    let mcl_file = File::open(mcl_path)?;
    let mcl_reader = BufReader::new(mcl_file);

    let gene_path = format!("{}/{}.gene.tsv", output_dir, output_prefix);
    let count_path = format!("{}/{}.matrix.multi.count.tsv", output_dir, output_prefix);
    let list_path = format!("{}/{}.matrix.multi.list.tsv", output_dir, output_prefix);
    let singleton_path = format!("{}/{}.singleton.tsv", output_dir, output_prefix);

    let mut gene_writer = BufWriter::new(File::create(&gene_path)?);
    let mut count_writer = BufWriter::new(File::create(&count_path)?);
    let mut list_writer = BufWriter::new(File::create(&list_path)?);
    let mut singleton_writer = BufWriter::new(File::create(&singleton_path)?);

    writeln!(gene_writer, "HOC_id\tGenome\tGene_id")?;
    writeln!(singleton_writer, "HOC_id\tGenome\tGeneList")?;

    write!(count_writer, "HOC_id")?;
    write!(list_writer, "HOC_id")?;
    for genome in ordered_genomes {
        write!(count_writer, "\t{}", genome)?;
        write!(list_writer, "\t{}", genome)?;
    }
    writeln!(count_writer)?;
    writeln!(list_writer)?;

    for (i, line) in mcl_reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let genes: Vec<&str> = line.trim().split_whitespace().collect();
        let hoc_id = format!("HOC{:06}", i + 1);

        let mut genome_genes: AHashMap<String, Vec<&str>> = AHashMap::new();
        for &gene in &genes {
            if let Some(genome) = gene_genome.get(gene) {
                genome_genes.entry(genome.clone()).or_default().push(gene);
            }
        }

        let num_genomes = genome_genes.len();

        for (genome, gene_list) in &genome_genes {
            for &gene in gene_list {
                writeln!(gene_writer, "{}\t{}\t{}", hoc_id, genome, gene)?;
            }
        }

        if num_genomes == 1 {
            for (genome, gene_list) in genome_genes {
                let gene_str = gene_list.join(",");
                writeln!(singleton_writer, "{}\t{}\t{}", hoc_id, genome, gene_str)?;
            }
        } else if num_genomes >= 2 {
            write!(count_writer, "{}", hoc_id)?;
            write!(list_writer, "{}", hoc_id)?;

            for genome in ordered_genomes {
                if let Some(gene_list) = genome_genes.get(genome) {
                    let count = gene_list.len();
                    let gene_str = gene_list.join(",");
                    write!(count_writer, "\t{}", count)?;
                    write!(list_writer, "\t{}", gene_str)?;
                } else {
                    write!(count_writer, "\t0")?;
                    write!(list_writer, "\t")?;
                }
            }
            writeln!(count_writer)?;
            writeln!(list_writer)?;
        }
    }

    gene_writer.flush()?;
    count_writer.flush()?;
    list_writer.flush()?;
    singleton_writer.flush()?;

    eprintln!("Outputs written:");
    eprintln!("  - Gene mapping: {}", gene_path);
    eprintln!("  - Multi-genome count matrix: {}", count_path);
    eprintln!("  - Multi-genome gene list matrix: {}", list_path);
    eprintln!("  - Singleton HOCs: {}", singleton_path);
    Ok(())
}