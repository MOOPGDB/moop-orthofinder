# moop-orthofinder

OrthoFinder clade runs for MOOP.

Links the genes of every MOOP organism in one clade (planarians, bats, ray-finned fish, ...) into
homolog groups, for the gene page's "Homologs in <clade>" panel. MOOP IDs only: proteins come from
MOOP's build folder, one per gene (the longest), with MOOP gene IDs as FASTA headers.

This is part of MOOP. It reads MOOP's build folder; it is not useful on its own.

## Where this fits in MOOP

<!-- The same table is in every MOOP tool repo; keep them in step. -->
moop-pipeline builds each gene set (`organism.sqlite` and its files) and ships it to the site with copy2moop.

| Repo | Needs moop-pipeline results | moop-pipeline uses its results | Run it |
|---|---|---|---|
| moop-oma | — | ✓ names (human orthologs) and GO terms | before the gene set is built |
| moop-rosettastone | ✓ gene sets, names, organism.sqlite (MOOP mode) | ✓ crosswalk.sqlite, shipped by copy2moop | after all of an organism's gene sets are built |
| **moop-orthofinder** (this repo) | **✓ organism.sqlite and protein.aa.fa of the clade's gene sets** | **✓ homologs.sqlite per clade, shipped by copy2moop** | **after the clade's gene sets are built** |
| moop-expression | ✓ the built gene set | ✓ expression bundles, shipped by copy2moop | after the gene set is built |
| moop-orgdb | ✓ features.tsv and the GO files | — (not shipped) | after the gene set is built |

✓ = yes, — = no. moop-oma also calls moop-pipeline's `find_reference_genome.pl` (`MOOP_PIPELINE` in `oma.conf`).

## Use

From your working folder (the one with `orthofinder.conf`; or give `-c FILE` to any script):

```bash
OF=/path/to/moop-orthofinder
$OF/make_clade_set.py <clade> --list                   # who is in it, and which gene set each uses
$OF/make_clade_set.py <clade> --label <name>           # write $OF_ROOT/<name>/ and its run_orthofinder.sbatch
sbatch $OF_ROOT/<name>/run_orthofinder.sbatch          # OrthoFinder, then MOOP's homologs.sqlite
copy2moop_v2.sh --clades                               # ship it (moop-pipeline; or --all)
```

`<clade>` is an NCBI scientific name (`Actinopterygii`, `Chiroptera`, `Tricladida`, `Hexacorallia`)
or a taxon ID. Add `--display-label "Planarians (Tricladida)"` for the name shown in MOOP.

If a run stops after its searches (e.g. in its last steps), `RESUME=1 sbatch .../run_orthofinder.sbatch`
redoes only the gene trees and final files from the orthogroups it found.

## Why DIAMOND runs as well

OrthoFinder decides which genes belong together. It runs its own DIAMOND all-vs-all search, builds gene trees,
and calls orthologs from the trees. But OrthoFinder 3 keeps none of its search results. So for a pair of genes it
calls orthologs, it cannot say how well the two proteins actually align.

`run_clade_diamond.sh` searches again and keeps the results (`diamond/`): every member's proteins against every
other member's, in both directions. `build_clade_homologs.py` then puts the sequence evidence on each ortholog pair
in `homologs.sqlite` (format `clade_homologs/2`): the E-value, bitscore, percent identity, how much of each protein
the alignment covers, and a support label:

| Support | Meaning |
|---|---|
| `reciprocal_best` | passes the rule, and each protein is the other's best hit in that species |
| `co_ortholog` | passes the rule, but is not reciprocal best (e.g. one side duplicated) |
| `weak` | there is a hit, but it fails the rule |
| `no_hit` | no DIAMOND hit either way |

The rule: E-value <= 1e-5, and the alignment covers at least 50% of **both** proteins. Identity is reported, never
used as a cutoff (distant clade members can be true orthologs at low identity).

Why it matters: a tree can put two genes in one group even when they barely align, for example a fast-evolving
gene, a fragment, or a mis-predicted gene model. Those pairs stay in the group (that is OrthoFinder's call), but
their label shows it, so a reader can judge each pair rather than trust every link equally.

Search settings: `diamond blastp --sensitive`, E-value <= 1e-5 (`DIAMOND_EVALUE`), up to 25 targets per query; outgroups
are not searched. It runs in `/scratch`, and searches already done are skipped. `run_orthofinder.sh` runs it
after OrthoFinder; on its own, `run_clade_diamond.sh <run folder>`. To build without it, `build_clade_homologs.py --diamond none` writes the
older format `clade_homologs/1`, which has the groups but no evidence. The results are kept with the run, and
copied to the archive, so a clade's `homologs.sqlite` can be rebuilt without searching again.

## Outgroups

An outgroup is a species just outside the clade. It goes into the OrthoFinder run, and into the species tree,
so OrthoFinder can root each gene tree there and tell a duplication inside the clade (paralogs) from one
before it (separate genes all along). It is not a member: no DIAMOND searches, and it is left out of MOOP's
file (meta `outgroups` names it; the clade's node becomes N0).

```bash
make_clade_set.py Hexacorallia --label hexacorallia --outgroup Turritopsis_dohrnii            # a MOOP organism
make_clade_set.py Teleostei --label ray_finned_fish \
    --outgroup Lepisosteus_oculatus=/path/to/LEPOC.fa                                          # any protein FASTA
```

When to add one:
- the clade has few members (2-4): OrthoFinder cannot root a gene tree well from so few species, and a
  2-species run calls every within-species copy co-orthologous. Always add one here.
- the clade's members share a whole-genome duplication (teleosts): the outgroup must be from before it.
- many members (planarians, 18; bats): less needed; OrthoFinder roots well on its own.

How to pick one:
- outside the clade, but as close as you can get: the sister group, or the next branch out. Check
  `make_clade_set.py <clade> --list` and the NCBI lineage; the script refuses one inside the clade.
- a good, complete gene set (a RefSeq or an OMA reference proteome): a fragmented one adds noise.
- one is enough; two from different branches is better when the closest is poor.
- a MOOP organism keeps MOOP IDs; any other FASTA is fine too (an OMA `.splice` next to it keeps the
  longest protein per gene). The clade must be the NCBI taxon the members share (Teleostei, not
  Actinopterygii, when gar is the outgroup).

## Settings

Every script finds its settings the same way (as in every MOOP tool repo, `lib/conf.sh`): `-c FILE` or
`--conf FILE`, else `./orthofinder.conf` in the folder you run from. The path used is printed as
`config: <path>`. Start from `orthofinder.conf.example`; keep the file in your working folder, not here.
`make_clade_set.py` writes the settings path into each `run_orthofinder.sbatch` (`-c`), so the job finds
it wherever it runs.

| Key | What |
|---|---|
| `OF_ROOT` | run folders, `taxonomy/` and `geneset_choices.tsv` |
| `MOOP_DATA` | MOOP's build folder: the organisms, and `.clades/<clade>/homologs.sqlite` |
| `RS_CONFS` | the RosettaStone `*_moop.conf` files |
| `ORTHOFINDER_MODULE` | e.g. `orthofinder/3.1.2` |
| `DIAMOND_MODULE`, `DIAMOND_EVALUE` | DIAMOND evidence searches (optional; `diamond/2.1.13`, `1e-5`) |
| `OF_ARCHIVE`, `OF_ARCHIVE_JOB_NAME` | final location of finished clade runs (`archive_clade_runs.sh`), and its Slurm job name (optional) |

`fetch_taxonomy.sh` downloads the NCBI taxonomy into `$OF_ROOT/taxonomy/`; rerun it now and then.

## Members and gene sets

Members: every MOOP organism (its `organism.sqlite` `taxon_id`) whose NCBI lineage contains the clade.
One gene set per organism, chosen in this order:

1. `$OF_ROOT/geneset_choices.tsv` (`Organism<TAB>gene_set`). Several lines for one organism make each
   gene set its own member, named `<Organism>_<gene_set>` (e.g. two unnamed species under one genus folder).
2. the organism's RosettaStone reference (`REFERENCE_GENESETS` in its `*_moop.conf`), if it names one
3. the organism's only gene set

Anything else stops `make_clade_set.py`, which lists every organism that needs a choice.

## A run folder

| File | What |
|---|---|
| `input/<member>.fa` | one protein per gene, MOOP gene IDs |
| `members.tsv` | gene set, counts, source protein FASTA and its md5 (the md5 MOOP checks for staleness) |
| `gene_protein.tsv` | which protein stood in for each gene |
| `clade.tsv` | clade, NCBI taxon, display label |
| `outgroups.tsv` | outgroups (`--outgroup`): taxon, source FASTA and its md5; their FASTAs are in `input/` too |
| `diamond/` | DIAMOND evidence between members (`run_clade_diamond.sh`; outgroups skipped) |
| `species_tree.nwk` | from the NCBI taxonomy (members + outgroups), when it is fully resolved; otherwise OrthoFinder infers it |
| `run_orthofinder.sbatch` | runs `run_orthofinder.sh` |
| `results/Results_<date>_<job>/` | OrthoFinder's tables; the one-file-per-orthogroup folders are in `per_group_files.tar.gz` |

`run_orthofinder.sh` works in `/scratch` (on a network file system, OrthoFinder's last copy step can fail with
`[Errno 524]` and stop before its statistics are written, while still printing "finished"), checks the
run really completed, packs the per-orthogroup folders, copies the result back, and builds
`$MOOP_DATA/.clades/<clade>/homologs.sqlite` with `build_clade_homologs.py`
(format: `docs/CLADE_HOMOLOGS_FORMAT.md` in the MOOP website repository).

## Archive (final location)

When a clade is done (its `homologs.sqlite` is built), copy the run to `OF_ARCHIVE/<clade>/`:

```bash
bash $OF/submit_archive_clade_runs.sh --all          # or <clade> ...; one Slurm job
```

Kept: the results folder `homologs.sqlite` was built from (`meta.results`), `diamond/`, `input/`, `homologs.sqlite`,
the setup files (`members.tsv`, `clade.tsv`, ...), and the sbatch scripts and logs (`provenance/`). Each copy is
checked (files and bytes; `homologs.sqlite` identical) before its `README.md` is written; a clade with a `README.md`
is skipped (`FORCE=1` redoes it). The run folder is not changed. A rerun of a clade: archive it again with `FORCE=1`.

## OrthoFinder 3 notes

- `-b` does not reuse finished searches: it reruns an `-op` run's `blast_commands.txt`. To restart after
  the searches, use `-fg <Results folder>` (from groups; not listed in `-h`).
- Orthogroups that are single-copy in every species are left out of `Orthologues/`; the builder adds
  them as 1:1 pairs.
- A 2-species run writes no HOG files; the builder uses its orthogroups as N0 HOGs.
