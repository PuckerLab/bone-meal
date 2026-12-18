# BoneMeal

BoneMeal searches plant proteomes for proteins related to a set of bait sequences and infers a comparative gene-family tree. Use the resulting trees and sequence mappings to investigate the distribution of homologues and to choose genes for closer phylogenetic, synteny, or expression analysis.

## Install

BoneMeal runs on Linux with Python 3.11 or later and Biopython. The search needs NCBI BLAST+ (`blastp` and `makeblastdb`). Alignment requires MAFFT, and tree inference requires FastTree, IQ-TREE, or both, depending on the selected method.

From the repository directory, create the Conda environment once. The `environment.yml` file installs Biopython, BLAST+, MAFFT, FastTree and IQ-TREE.

```bash
conda env create -f environment.yml
conda activate bonemeal
python3 bonemeal.py --help
```

BoneMeal uses FastTree by default. It looks for `FastTree` or `fasttree` on `PATH`. To use IQ-TREE, add `--treemethod iqtree`. The default executable name for that method is `iqtree2`. In a Conda environment where the command is `iqtree`, add `--iqtree-bin iqtree`. For an executable installed outside `PATH`, provide its full path with `--fasttree-bin` or `--iqtree-bin`. Catalog previews and runs ending at `--stop-after search` skip tree inference. [IQ-TREE in Bioconda](https://bioconda.github.io/recipes/iqtree/README.html)

If you manage the external programs separately, you can install Biopython in a Python virtual environment with `python3 -m pip install biopython`. BoneMeal records the path, version and checksum of each executable it uses. You can run the Python script by its absolute path from any working directory.

## Start an analysis

Prepare a protein FASTA with the sequences you want to use as baits. Use unique identifiers in the first whitespace-delimited field of each FASTA header. One proteome can be supplied as a FASTA. For a collection, put one proteome in each `.fa`, `.faa`, or `.fasta` file (case-insensitive). Use uncompressed input. Each file is a separate search and hit-ranking unit, even if several files represent the same species. Replace placeholders such as `<bait_fasta>` with your own paths or values, omitting the angle brackets.

```bash
python3 bonemeal.py --baits <bait_fasta> --subject <proteome_fasta> --out <output_dir> --cpu 4
python3 bonemeal.py --baits <bait_fasta> --subjectdir <proteome_dir> --out <output_dir> --cpu 8 --treemethod both --references <references_tsv>
```

For example, to infer an IQ-TREE phylogeny from local sequences when the executable is named `iqtree`, run the following.

```bash
python3 bonemeal.py --baits <bait_fasta> --subject <proteome_fasta> --out <output_dir> --cpu 4 --treemethod iqtree --iqtree-bin iqtree
```

The optional reference TSV describes evidence you have already curated. Use `tree_id` for the bait FASTA identifier or the normalized ID of a known tip. The columns `species` and `evidence_level` are used for annotation if present. Set `use_as_bait` to `yes` for a row that must resolve to a bait. The existing `metadata/FAMILY_references.tsv` and `metadata_examples/` are compatible. With no table, all baits are marked with uncertain evidence. A row identifying a missing or ambiguous sequence is reported as an error.

## Use BoGAPlant

BoneMeal can read the peptide layout used by a local BoGAPlant collection. Use the root containing `pep/`, the `pep/` directory itself, or a root with peptides stored one directory per assembly. A peptide file named `species__accession__vN.pep.fasta` identifies an annotation version for one assembly. Both NCBI `GCA`/`GCF` and dataset-specific `PBB` accession prefixes are supported. FASTAs are read in place. [BoGAPlant documentation](https://github.com/PuckerLab/BoGAPlant)

Preview the selection before running the search. Without selectors, the catalog lists all available proteomes and an analysis uses all of them.

```bash
python3 bonemeal.py --bogaplant <bogaplant_path> --genus <genus> --list-proteomes
python3 bonemeal.py --bogaplant <bogaplant_path> --assembly <assembly_accession> --baits <bait_fasta> --out <output_dir> --cpu 4
```

Repeat `--species`, `--genus`, `--family`, `--order`, or `--assembly` to match any of the values for that field. Different fields must all match. Spaces and underscores are equivalent in names and comparisons are case-insensitive. `--species-list` and `--assembly-list` take one value per line and also accept blank lines and lines beginning with `#`. By default all matching assemblies and annotation versions are retained. Use `--assembly-policy unique` to require at most one selected proteome per species, or specify the accessions to compare.

Family, order, and BUSCO completeness require an assembly-keyed TSV supplied with `--taxonomy`. Start from `metadata/bogaplant_taxonomy.tsv`. Each row is keyed by the exact versioned `assembly` accession. Optional fields are `species`, `genus`, `family`, `order` and `busco_complete`. If populated, the species and genus must agree with the catalog. BUSCO completeness is a percentage from 0 to 100. `--min-busco` excludes unknown scores. Keep the BUSCO lineage and version with the source metadata and compare percentages only when the underlying assessments are comparable.

```bash
python3 bonemeal.py --bogaplant <bogaplant_path> --taxonomy <taxonomy_tsv> --order <order> --list-proteomes
```

### Retrieve BoGAPlant proteomes from bonndata

Use `--bogaplant-remote` to select proteomes from the released BoGAPlant dataset. The default release is `1.0`. Set `--bogaplant-version <version>` to pin a release explicitly. Species, genus, family, order, assembly and protein BUSCO completeness come from the release catalog and metadata. The selectors work as in local mode, and an optional `--taxonomy` TSV can supplement or override the published fields. [BoGAPlant dataset](https://doi.org/10.60507/FK2/RCVDCT)

Preview the selected files before downloading any species archives. The first preview retrieves the release catalog and metadata table. The output shows each file’s archive size, expected download bytes, checksum and source (`local`, `cache` or `download`).

```bash
python3 bonemeal.py --bogaplant-remote --bogaplant-version 1.0 --order <order> --min-busco 70 --list-proteomes
python3 bonemeal.py --bogaplant-remote --bogaplant-version 1.0 --species <species> --proteome-cache <cache_dir> --baits <bait_fasta> --out <output_dir> --cpu 4
python3 bonemeal.py --bogaplant-remote --bogaplant-version 1.0 --assembly <assembly_accession> --bogaplant-local <bogaplant_path> --proteome-cache <cache_dir> --max-download-mib 0 --list-proteomes
```

Supply `--bogaplant-local` if you already have BoGAPlant peptides. BoneMeal reuses a local file only when its checksum matches the selected release. Otherwise it checks the persistent cache, then retrieves the species archive if needed. The default cache is `$XDG_CACHE_HOME/bonemeal/bogaplant` or `~/.cache/bonemeal/bogaplant`. Different releases use separate subdirectories. Keep the cache separate from the output directory so multiple jobs can use it.

The release publishes species archives containing the genome, GFF, CDS and protein FASTA. BoneMeal requests only the selected archives through the Dataverse Data Access API. It verifies the archive checksum, extracts the expected peptide FASTA, verifies the published peptide checksum, and retains the FASTA with its original headers. Archives are temporary. BoneMeal avoids writing the genomes, GFFs and CDSs to disk. [Dataverse Data Access API](https://guides.dataverse.org/en/latest/api/dataaccess.html)

`--max-download-mib` limits the sum of the archive sizes in the catalog before transfer. The default is 1,024 MiB. A value of zero permits only local or cached peptide FASTAs. Estimates exclude the small metadata request, the Dataverse ZIP wrapper and any retransmitted bytes. For a retryable transfer failure, BoneMeal makes up to three attempts and respects short `Retry-After` delays. A retried transfer starts again at the beginning of that archive because the tested bonndata ZIP endpoint streams whole files. Validated proteomes remain available across interruptions. The version, source file IDs, URLs and checksums are recorded in `run.json`, and retrieval events are recorded in `commands.jsonl`.

## Search, alignment, and inference

1. **Search and ranking.** BLASTp searches each proteome separately with an E-value threshold of 0.001 by default. BoneMeal then filters the reported local alignments (HSPs) by amino-acid identity (`--simcut`, default 30%) and alignment length (`--lencut`, default 30 columns including gaps). For each bait and proteome, it ranks the passing HSPs by bitscore and keeps up to `--number` (default 10), using the lab’s `load_best_blast_hits()` function from `scripts/collect_best_BLAST_hits.py`. Multiple HSPs from the same protein can occupy several places. BoneMeal writes that protein once per proteome and records each selected HSP in the hit table.
2. **Optional filters.** Query and subject coverage thresholds apply to one HSP at a time. Coverage is the inclusive coordinate span divided by the full protein length with terminal stops removed. Enter `0`–`100` for `--query-coverage` and `--subject-coverage`. `--min-protein-length` is the minimum full subject length in residues. All three are disabled by default.
3. **Dataset.** Baits and homologues are exported with unique, Newick-safe IDs. Identical sequences from different loci or files are kept. Duplicate first-token IDs within the same input fail because their origins cannot be resolved. Terminal stop symbols are removed before alignment. Internal stops and the uncommon symbols U, O and J are represented by X in the tree input, and the changes are counted in the mapping. The original selected sequences remain in the search FASTAs.
4. **Alignment and trimming.** MAFFT runs in protein mode. Use `--alnmethod mafft-auto` to let MAFFT choose a strategy by alignment size. Trimming retains columns with a non-gap fraction of at least `--occupancy` (0.1 by default). Sequences that become entirely gaps are listed in `trim/excluded.tsv`. Losing a bait is an error.
5. **Trees.** FastTree (default) uses LG and `-gamma`. IQ-TREE uses `LG+G` by default, with optional model selection via `--iqtree-model MFP`. If resources allow, request IQ-TREE SH-aLRT and ultrafast bootstrap with `--alrt 1000 --ufboot 1000`. Use `--seed` for reproducibility within the limits of the selected software and hardware. Both tree methods are available via `--treemethod both`. Each tree's terminal IDs must exactly match the retained alignment.
6. **Annotation.** BoneMeal adds reference styles and symbols for iTOL. Trees are unrooted by default. An explicit `--outgroup TREE_ID` produces a display copy and leaves the inferred tree in its original form. For a multi-tip outgroup, repeat the option. The selected tips must be exactly one side of an edge.

Similarity, detection by a particular bait, and proximity on an inferred protein tree are evidence to assess alongside other data. Orthology, substrate specificity, gene gains or losses, and gene-family expansions require additional evidence. Consider sampling, annotation quality, fragmentary sequences, isoforms and alternative models when interpreting a tree. Recovery depends on the HSPs returned under BLASTp's reporting defaults and on BoneMeal's subsequent filters and selection.

## Inspect an existing tree

After looking at the tree, you can supply `metadata/FAMILY_candidate_groups.tsv` with `clade_id`, semicolon-separated `anchors` (exact tree tip IDs), `color` and `label`. The anchor method returns the smallest side of an unrooted edge containing the anchors from the selected tree. Review the result on the tree with the branch support and surrounding topology. Tied memberships are written as alternatives and reported. Overlap between unique group assignments is rejected. Both the extracted tip lists and iTOL color strip use original normalized IDs.

```bash
python3 bonemeal.py inspect --tree <tree_file> --mapping <sequence_mapping_tsv> --candidate-groups <groups_tsv> --references <references_tsv> --out <inspection_dir>
```

The original scripts for inspecting reference neighborhoods and preparing candidate views remain in `scripts/`. Use `bonemeal.py` to run the full workflow.

## Results and restart

| Path inside the output directory | Contents |
| --- | --- |
| `run.json`, `status.json`, `commands.jsonl`, `logs/` | Input paths and checksums, parameters, versions, commands, durations, warnings, failures and stage counts |
| `inputs/baits.fasta`, `inputs/proteomes.tsv` | Snapshot of the baits and a list of the proteomes used, their metadata and checksums |
| `search/00001/`, etc. | Per-proteome checkpoints with ranked HSPs, selected proteins, and search counts, in the order of `inputs/proteomes.tsv` |
| `dataset/all.fasta`, `dataset/homologues.fasta` | Combined protein FASTA and homologues-only FASTA |
| `dataset/sequence_mapping.tsv` | Tree ID, original ID and header, source path, taxon, assembly, optional locus, and QC flags |
| `dataset/selected_hits.tsv`, `dataset/search_summary.tsv` | Selected HSPs linked to tree IDs and per-bait/per-proteome counts including zero results |
| `alignment/aligned.fasta`, `trim/trimmed.fasta` | MAFFT and occupancy-trimmed alignments, with excluded tips listed in `trim/excluded.tsv` |
| `trees/fasttree/tree.nwk`, `trees/iqtree/tree.nwk` | Inferred trees, one directory per method with its associated files |
| `itol/fasttree/`, `itol/iqtree/` | iTOL tracks, tip metadata, and optional root or candidate-split files |

Use a new or empty output directory. To restart, repeat the command with the same inputs and settings and append `--resume`. BoneMeal verifies input and completed-stage checksums. A failed stage is run again from the last published stage, including the last completed proteome in a search. An interrupted MAFFT or IQ-TREE stage restarts that stage. A `--stop-after search` or `--stop-after alignment` run can be continued by increasing the stop point on resume. Use another output directory for changed scientific settings, changed software, or inconsistent results.

Use `--cpu` for the total allocation. Proteomes are searched sequentially and BLASTp and MAFFT use that thread limit. IQ-TREE also receives that limit, and standard FastTree is single-threaded. Independent runs can use separate output directories. Databases and raw BLAST tables are temporary by default. Use `--db-cache <cache_dir>` to share matching database indexes across analyses and `--keep-raw-hits` to retain the raw tables.

## Running tests

```bash
python3 -m unittest discover -s tests -p test_bonndata.py -v
```

The provider tests run offline by default. To include a live test against bonndata, set `BONEMEAL_LIVE_BONNDATA=1`. That test downloads the release metadata and one archive, with an archive budget of 29 MiB.

## Using BoneMeal from a job worker

A job worker can call `BonndataProvider.inventory()`, `plan()` and `materialize()` independently of the CLI. The provider returns the same proteome records and local FASTA paths used by local runs. The job worker can then call `bonemeal_core.workflow.execute()` with the validated configuration and tools. The retrieval layer is independent of BLASTp, alignment and tree inference.

For a shared installation, agree on versioned storage for proteomes and search indexes, retention and backup policies, job scheduling, CPU and memory limits and workspaces for concurrent users. Define how users submit baits, how jobs resume or are cancelled, and how outputs and logs are retrieved. Shared BLAST indexes can already be configured with `--db-cache`. A shared DIAMOND database would require a separately validated search backend and per-proteome ranking semantics.
