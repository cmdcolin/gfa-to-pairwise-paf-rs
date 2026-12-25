# gfa-to-pairwise-paf-rs

`gfa-to-pairwise-paf` reads a pangenome graph's GFA once and writes PAF: one
record per chain of graph nodes a query haplotype shares with a reference path.
It needs no HAL, no MAF and no projection through the reference, and it reads
minigraph-cactus and pggb output alike (W or P paths, gzip accepted).

`gfa-to-pairwise-paf` began as a Rust port of the Python
[gfa-to-pairwise-paf](https://github.com/cmdcolin/gfa-to-pairwise-paf) v1.0.0
and takes the same flags. Development continues here, so the two tools' output
differs on the inputs listed under [Paths](#paths) and
[Line order](#line-order).

## Install

A static binary for Linux x86_64 or macOS on Apple silicon, from the
[releases](https://github.com/cmdcolin/gfa-to-pairwise-paf-rs/releases):

```bash
curl -fL https://github.com/cmdcolin/gfa-to-pairwise-paf-rs/releases/latest/download/gfa-to-pairwise-paf-x86_64-unknown-linux-musl.tar.gz | tar xz
```

or build it from crates.io with Rust 1.85 or later:

```bash
cargo install gfa-to-pairwise-paf
```

## Usage

```bash
# HPRC: two haplotypes against GRCh38, with a chrom.sizes per query
pigz -dc hprc-v2.1-mc-grch38.gfa.gz \
  | gfa-to-pairwise-paf --reference 'GRCh38#0' \
      --queries 'HG01109#1,HG01123#1' --chrom-sizes-dir sizes/ > hprc.paf

# any path can be the reference, so two strains align to each other directly
gfa-to-pairwise-paf ecoli.gfa.gz --reference 'Sakai#0' \
  --queries 'CFT073#0' > sakai_vs_cft073.paf
```

| Option                     | Effect                                                                                     |
| -------------------------- | ------------------------------------------------------------------------------------------ |
| `--reference <sample#hap>` | Required. A bare sample means `#0`, and `sample.N` means `sample#N`.                       |
| `--queries <list>`         | Comma-separated `sample#hap`s; default every other one in the file.                        |
| `--max-gap <bp>`           | Private bp a chain may skip on either side between two anchors (default 10000).            |
| `--min-block <bp>`         | Drop records spanning fewer reference bp.                                                  |
| `--chrom-sizes-dir <dir>`  | Write `<sample>.<hap>.chrom.sizes` per query.                                              |
| `--contig-lengths <file>`  | A chrom.sizes or `.fai` with exact contig lengths, keyed by contig or `sample#hap#contig`. |
| `--no-x`                   | Write private runs as `I` then `D` instead of pairing them as `X`.                         |
| `--hold-queries`           | Align every query walk after the whole file is read; see [Line order](#line-order).        |

### From a GBZ

The converter reads GFA only, so convert a `.gbz` with vg first:

```bash
vg convert -f graph.gbz | gfa-to-pairwise-paf --reference 'GRCh38#0' > out.paf
```

For one region rather than whole chromosomes,
[@gmod/gbz-base](https://github.com/GMOD/gbz-base-js) writes the same kind of
PAF from a gbz-base database, local or over HTTP, without reading the whole
graph. A [haplotype index](https://github.com/GMOD/gbz-haplotype-index) beside
the database names each haplotype:

```bash
gbz-base-query graph.gbz.db --haplotype-index graph.haplotype-index.db \
  --sample GRCh38 --contig chr6 --interval 31500000..31501000 \
  --against 'GRCh38#0' > region.paf
```

### Several targets: a series, or all against all

One run aligns against one reference. PAF has no header, so the rows of several
runs concatenate into one file holding every pair. For a stacked multi-way
synteny view, align each haplotype against the one before it:

```bash
(
  set -- 'GRCh38#0' 'HG01109#1' 'HG01109#2' 'HG01123#1'
  while [ $# -gt 1 ]; do
    gfa-to-pairwise-paf hprc.gfa --reference "$1" --queries "$2" \
      --hold-queries || exit
    shift
  done
) > series.paf
```

For all against all, make each haplotype the target of every one listed after
it:

```bash
(
  set -- 'K12#0' 'Sakai#0' 'CFT073#0' 'EDL933#0'
  while [ $# -gt 1 ]; do
    gfa-to-pairwise-paf ecoli.gfa --reference "$1" \
      --queries "$(IFS=,; shift; echo "$*")" --hold-queries || exit
    shift
  done
) > all_vs_all.paf
```

Both loops write each pair once, with the earlier haplotype in the list as the
target. The opposite direction of a pair is a separate alignment and not a
mirror image: chains follow the query's walk, and `--min-block` counts
reference bp.

Each loop stops at the first run that fails, as a run does when its reference
has no walk. The last haplotype in the list is only ever a query, so misspelling
it fails no run and shows only as `no walks for` on stderr.

The loops pass `--hold-queries` because a run without that flag stops when the
target has walks both before and after a query walk that shares the later
one's nodes; see [Line order](#line-order).

Every run reads the GFA again, so decompress a `.gz` once beforehand and save a
stream such as `vg convert` output to a file.

`--chrom-sizes-dir` writes sizes for queries only, and the first haplotype in
the list is never a query. One more run in the opposite direction writes its
sizes:

```bash
gfa-to-pairwise-paf hprc.gfa --reference 'HG01109#1' --queries 'GRCh38#0' \
  --chrom-sizes-dir sizes/ > /dev/null
```

## How records are built

The converter indexes each reference contig as node → (rank, offset,
orientation), then follows each query walk step by step. A step on a node the
reference visits is an anchor, and a chain is a run of anchors whose reference
ranks advance monotonically: increasing when the query traverses the nodes in
the reference's orientation, decreasing when it traverses them flipped. A chain
ends where the next anchor breaks monotonicity, changes relative orientation,
leaves the contig or sits past `--max-gap`.

Each chain becomes one PAF row: the query interval in forward coordinates
(strand `-` for a flipped chain), the reference interval, mapq 255, and a
`cg:Z:` CIGAR in the reference's forward direction, as minimap2 writes a `-`
row. A shared node is `<len>=`, since two paths through one node carry identical
sequence. The private bp between two anchors are `min(q,r)X`, then the remainder
as `I` (query only) or `D` (reference only).

**An `X` is not a base comparison.** It says the graph put different sequence
between the same two anchors; the converter never realigns the private runs.

A contig's length is the largest W `end` seen for it (a P path's is its walk
length). That is the true length only when the last piece reaches the contig's
end, so pass `--contig-lengths` when it matters. Rows go out once the input
ends, because that length sits in column 2 of every row.

Only the reference's walks and the requested queries' are parsed, and node
sequences are never kept, only their lengths. stderr reports progress per
reference walk, then per query the walks read, anchors, chains, `=` bp and total
columns.

### How close the rows are to a direct alignment

Every `=` base is identical in the two sequences, because both paths pass
through the same node. Which rows the converter writes depends on how the graph
was built. We compared its rows with `minimap2 -cx asm20` on the same pair of
sequences, counting the query bases both tools place and how many of those
they place on the same reference base:

| Graph                                                       | Rows, converter / minimap2 | Same reference base |
| ----------------------------------------------------------- | -------------------------- | ------------------- |
| Maize minigraph-cactus, 450 kb, query against the reference | 1 to 6 / 2 to 11           | 99 to 99.6%         |
| The same graph, two haplotypes that are not the reference   | 6 / 13                     | 99.9%               |
| pggb, C4 and LPA tandem repeats                             | 8 to 89 / 1                | 74 to 99%           |

- **A minigraph-cactus graph against its reference** is the case the converter
  handles best. The reference visits each node once, and the rows are longer
  than minimap2's.
- **Two haplotypes that are not the reference** share fewer nodes than their
  sequences have in common. On the maize pair the converter placed 66% of the
  query in `=` runs and minimap2 placed 80%.
- **A graph that merges the copies of a repeat**, as pggb does, has nodes the
  reference visits once per copy. A chain ends at each query node that the
  reference has in another copy, so one alignment arrives as many short rows,
  some of them on the other copy. `--min-block` drops the shortest.

### Paths

A W line is `sample hap contig start end walk`, and a contig may arrive as
several W lines with different starts (minigraph-cactus writes one per unclipped
stretch).

A P line's name is read as PanSN `sample#hap#contig`. A name with one `#` is
`sample#contig` on haplotype 0, and a name with no `#` is both sample and
contig, haplotype 0. A piece of a longer path keeps its place: the `[100-200]`
or `[100]` that vg appends and the `:100-200` that odgi and pggb append are
read as a 0-based start and removed from the contig name.

When no path matches `--reference`, the error lists the first sample#hap names
in the file.

### Overlaps

The converter joins whole segments, so every link a parsed path or walk uses has
to be `0M` or `*`, as minigraph-cactus, pggb, vg and Flye write them. SPAdes
writes overlapping links (`55M`), and when the reference or a query steps over
one, and no `L` line in the file is `0M`, the run stops with an error naming the
`L` line and both segments. Tools that remove overlaps, such as
[GetBlunted](https://github.com/vgteam/GetBlunted), do not carry the paths over.
If only some queries use overlapping links, name the others with `--queries`.

If the file also has `0M` links, the run goes on with a warning, because the same
join may have a `0M` line of its own. A `P` line's overlap column counts only
when no `L` line states an overlap and it has one entry per join, one fewer than
the segments. `C` and `J` lines are not read.

An `L` line may follow the paths that use it. The reference and held queries are
still checked at the end of the file. A query already aligned by then is not, and
if an overlapping `L` line came after one the run prints a warning;
`--hold-queries` checks them all.

### Line order

An S line has to come before the walks that visit its segment, and the
converter stops with a message when one comes later. One chromosome's S, L and
W lines may follow another's, as minigraph-cactus writes them. Lines may end in
LF or CRLF.

Segments named with integers are stored by id, in memory proportional to the
range of ids, when the ids are within a few times the segment count of each
other. Other names go through a hash table, which is slower per step.

A query walk arriving before any reference walk
waits until the end; one arriving after is aligned at once. That is right unless
a later reference walk visits a node the query walked as private, and the
converter stops with a message if one does. `--hold-queries` holds every query
walk until the file is read, which is always right and costs memory in
proportion to the walks held.

## Speed

Wall time and peak memory for one run of each tool on the same file, read
directly, on a shared 16-core Linux machine:

| Input                                                      | Python        | Rust           |
| ---------------------------------------------------------- | ------------- | -------------- |
| E. coli minigraph-cactus, 4 strains, gz, `--reference K12` | 3.2 s, 55 MB  | 0.36 s, 15 MB  |
| E. coli minigraph-cactus, 5 strains, BGZF, `--max-gap 0`   | 7.3 s, 141 MB | 0.73 s, 54 MB  |
| E. coli pggb, P lines, 47 MB                               | 3.7 s, 68 MB  | 0.17 s, 17 MB  |
| HPRC chr22 subgraph, 337 MB, 1.38 million query walks      | 29 s, 1.47 GB | 3.7 s, 1.50 GB |

On the last, memory goes to the per-query records both tools keep until the
input ends. With one query, the Rust tool reads that 337 MB file in 0.16 s, so
on a large gzipped GFA decompression sets the pace; `pigz -dc` into stdin moves
it to other cores.

## Tests

```bash
cargo test
```

The fixture is a graph small enough to work every row out by hand: a SNP, an
indel each way, an inversion, a contig in two W pieces, and a node the reference
visits twice. `tests/golden.rs` also runs every fixture under every flag set and
compares stdout, stderr, the exit code and the chrom.sizes files with
`tests/golden/`. After a change that is meant to alter the output,
`UPDATE_GOLDEN=1 cargo test --test golden` rewrites those files, and their diff
shows what changed.

## See also

- [jbrowse-plugin-graphgenomeviewer](https://github.com/GMOD/jbrowse-plugin-graphgenomeviewer) -
  JBrowse 2 plugin that browses these graphs by locus
- [gfa-to-tabix](https://github.com/GMOD/gfa-to-tabix) - indexes a GFA by genome
  coordinate

Tutorials on [jbrowse.org](https://jbrowse.org/jb2/docs/tutorials/)

- [HPRC part 2: haplotypes against each other](https://jbrowse.org/jb2/docs/tutorials/pangenome_hprc_haplotypes/)
- [Minigraph-Cactus](https://jbrowse.org/jb2/docs/tutorials/pangenome_cactus/)

## License

Apache 2.0.
