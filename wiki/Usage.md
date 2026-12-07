# Usage

## Quick start
```
genome-comparator -i /input/folder/ -o /output/folder/ -t 48 --nj --pcoa
```

## Input files
* The input folder is searched recursively for `.fasta`, `.fa`, `.fna`, `.fas`, `.fastq` and `.fq` files,
  optionally gzipped (`.gz`). Other files are ignored.
* The sample name is the file name without its extension. Dots elsewhere in the name are kept
  (`E.coli_K12.v2.fasta.gz` → `E.coli_K12.v2`).
* For fastq files, read suffixes are also removed (`_R1`, `_R2`, `_1`, `_2`, `_R1_001`, `_R2_001`), then the Illumina
  sample number and lane (`Iso1_S12_L001_R1_001.fastq.gz` → `Iso1`). All the fastq files of a sample (e.g. paired-end
  reads, lanes) are combined in a single sketch.
* For fasta files, the `.contigs` added by MEGAHIT is also removed (`Iso1.contigs.fa` → `Iso1`).
* Samples that would have the same name without their sample number or `.contigs` keep it, with a warning:
  `Farm_S1_R1.fastq.gz` and `Farm_S2_R1.fastq.gz` are two samples, `Farm_S1` and `Farm_S2`.
* Ambiguous sample names stop the run with an error instead of being silently merged:
  * two fasta files with the same sample name (e.g. `S1.fasta` and `S1.fna`),
  * a sample with both fasta and fastq files,
  * the same file name in several subfolders.
* Files that Mash cannot read are reported, flagged as `failed` in `sample_stats.tsv` and left out of the analysis.
* At least 3 samples are required.

### Options that go together
* `--color-by` needs `--pcoa`, and a column of the `--metadata` file or a cluster column from `--clusters`
  (`cluster_0.05` for `--clusters 0.05`).
* `--metadata` is used by `--pcoa` and `--itol`.
* `--itol` needs `--metadata` or `--clusters`: they provide the columns.

## Options
```
  -i, --input           Folder containing the fasta or fastq files (searched recursively)
  -o, --output          Folder to hold the result files
  -t, --threads         Number of threads (default: all available CPUs)
  -k, --kmer-size       k-mer size used by Mash, 1 to 32 (default: 21)
  -s, --sketch-size     Number of min-hashes per sketch (default: 10000)
  -m, --min-copies      Reads only: minimum copies of a k-mer to be kept, filters out sequencing
                        errors (default: 2)
  -b, --bootstrap N     Add bootstrap support values from N replicates to all the trees (default: 0)
  --phylip              Also save the distance matrix in phylip format
  --force               Sketch all samples again, even if up-to-date sketches exist
  --clean               Remove the individual sketch files at the end
  -v, --verbose         Show debug messages
  --version             Show the version and exit

Trees and ordination:
  --linkage             Clustering method for the "_hc" tree: average (UPGMA, default), ward,
                        complete, single or weighted
  --nj                  Also build a neighbour joining tree
  --me                  Also build a balanced minimum evolution tree (with NNI), faster than NJ on
                        very large datasets
  --pcoa, --pca         Also run a principal coordinates analysis (PCoA) and save an interactive plot
  --metadata            Tab-separated file (first column = sample name) shown when hovering over
                        PCoA points and saved as iTOL files
  --color-by            Metadata or cluster column (e.g. cluster_0.05) used to colour the PCoA points
  --clusters DISTANCE   Also group the samples into clusters at one or more distance thresholds
                        (single linkage) and save a table with one column per threshold
  --itol                Also save one iTOL annotation file (colour strip) per metadata and cluster
                        column
```
Run `genome-comparator -h` for the full help.

## Reusing sketches and distances
Sketches are kept in `<output>/sketches/` and reused on the next run into the same output folder if the input
files, k-mer size, sketch size and `--min-copies` did not change.

Distances are reused too. When genomes were only **added** since the last run, the distances between the other
genomes are read back from `all_dist.tsv` and only those of the new genomes are measured (`mash dist` of the new
genomes against all of them). Adding 10 genomes to 5,000 measures 50,000 distances instead of 12.5 million. The
matrix is exactly the same as when measuring everything again. All the distances are measured again if:
* a genome was removed, or its files changed (it is sketched again),
* the k-mer size, sketch size or `--min-copies` changed,
* `all_dist.tsv` was modified since the last run,
* `--force` is used.

Which sketches the matrix was made from is saved in `sketches/distances.json`. Use `--force` to sketch and measure
everything again, or `--clean` to delete the sketches at the end (the next run then starts from scratch).

## Choosing parameters
* **k-mer size**: 21 works well for bacterial genomes. Larger values are more specific but more sensitive to
  sequencing errors and divergence.
* **Sketch size**: larger sketches give more precise distances between closely related genomes, at the cost of
  time and disk space. The default of 10,000 is 10 times Mash's own default.
* **Tree method**: the `_hc` tree (UPGMA) is always built and is very fast. NJ and minimum evolution trees do not
  assume a molecular clock and are usually preferred for phylogenetic interpretation.
* The log reports the largest Mash p-value. A warning is shown above 0.01: some samples may be unrelated or the
  sketches too small for reliable distances.

## Examples
Assemblies, all trees, PCoA coloured by serovar:
```
genome-comparator -i assemblies/ -o results/ --nj --me --pcoa --metadata metadata.tsv --color-by serovar
```

Paired-end reads, keeping only k-mers seen at least 3 times:
```
genome-comparator -i reads/ -o results/ -m 3
```

Trees with 100 bootstrap replicates:
```
genome-comparator -i assemblies/ -o results/ --nj --me --bootstrap 100
```

Species-level (~95% ANI) and strain-level clusters, see [Clusters](Output-files#clusters):
```
genome-comparator -i assemblies/ -o results/ --clusters 0.001 0.05
```

Trees annotated with the metadata and the clusters in [iTOL](https://itol.embl.de/):
```
genome-comparator -i assemblies/ -o results/ --nj --metadata metadata.tsv --clusters 0.05 --itol
```

Matrix for another tree program (e.g. [rapidNJ](https://github.com/somme89/rapidNJ)):
```
genome-comparator -i assemblies/ -o results/ --phylip
rapidnj results/all_dist.phylip -i pd > results/rapidnj.nwk
```

### Metadata file format
Tab-separated; the first column holds the sample names as they appear in the results:
```
sample	serovar	source
S1	Enteritidis	poultry
S2	Typhimurium	swine
```
