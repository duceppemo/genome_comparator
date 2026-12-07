# FAQ

### How do I add new genomes to an existing analysis?
Put the new files in the input folder and run the same command with the same output folder. Only the new genomes are
sketched, and only their distances to the other genomes are measured: the others are read back from the previous
`all_dist.tsv`. Trees, PCoA and clusters are then rebuilt for all genomes. See
[Reusing sketches and distances](Usage#reusing-sketches-and-distances).

### Can I mix assemblies and reads?
Yes, as long as each sample is either assemblies or reads. Read sketches can include sequencing errors: use
`--min-copies` (default 2) to filter k-mers seen only once, and expect distances involving low-coverage samples to be
slightly larger.

### How are sample names chosen?
From the file names, without the extension. Read suffixes (`_R1`/`_R2`) and the Illumina sample number and lane
(`_S12_L001`) are also removed from fastq files, and `.contigs` (MEGAHIT) from fasta files.
See [Usage](Usage#input-files).

### Why is a sample missing from the results?
Check `sample_stats.tsv`: a `failed` sample could not be read by Mash (empty, truncated or not a fasta/fastq file).
Also check the log for "Ambiguous sample names".

### How do I root the NJ or ME tree?
They are unrooted. Root them in your tree viewer on an outgroup (a genome from a related species) or on the midpoint.
The UPGMA tree (`_hc.nwk`) is already rooted.

### Why is the bootstrap support low?
Usually because the genomes are very closely related: their sketches differ by very few hashes. See
[Bootstrap support](Bootstrap-support#interpreting-support-values).

### Can I get ANI values?
ANI is roughly 1 − Mash distance for related genomes. For accurate ANI values, use skani or FastANI
(see [Related tools](Related-tools)).

### Which k-mer size and sketch size should I use?
The defaults (k = 21, 10,000 hashes) work well for bacterial genomes. A larger sketch gives more precise distances
between very close genomes. See [Usage](Usage#choosing-parameters).

### Can I use a distance matrix from another tool?
Yes: `dendrogram-from-matrix` builds the same trees and PCoA from any square distance matrix
(see [Other tools](Other-tools)).

### Can I colour the PCoA by my own groups?
Yes: `--pcoa --metadata metadata.tsv --color-by COLUMN`. To colour by cluster, use a cluster column, e.g.
`--pcoa --clusters 0.05 --color-by cluster_0.05` (no metadata file needed). The first column of the metadata file must hold the sample
names. Each group gets its own colourblind-friendly colour and marker shape.

### How do I split my genomes into groups (species, lineages)?
Use `--clusters` with one or more distance thresholds, e.g. `--clusters 0.05` for species (~95% ANI). Genomes linked
by distances at or below the threshold share a cluster. See [Clusters](Output-files#clusters).

### How do I show my metadata on the trees?
Add `--itol`: one annotation file per metadata and cluster column is saved next to the trees. Open a tree in
[iTOL](https://itol.embl.de/) and drag and drop the files on it. See [iTOL annotations](Output-files#itol-annotations).

### Can I use it on something other than bacteria?
Mash works with any genomes, but genome_comparator has mostly been used and tested on bacterial genomes.
