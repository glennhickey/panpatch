# panpatch

Use a pangenome graph to patch (slightly) fragmented assemblies into telomere-to-telomere (T2T) chromosomes. Taking the patch sequence from one or more donor assemblies, panpatch:

- fills gaps (`N`s) inside scaffolds,
- scaffolds disconnected contigs,
- completes missing terminal telomeres, and
- with `--error-bed`, replaces regions that QC flagged as assembly errors.

Gap filling, scaffolding and telomere completion are on by default; `--patch-types` selects a subset and `-T` additionally requires a telomere at both ends. Every candidate patch is a row in a report, with the reason when it is rejected.

It needs a **reference** with chromosome-scale scaffolds for orientation (`-r`), a **target** to patch (first `-s`), and one or more **donors** in priority order (subsequent `-s`). A chromosome-scale target can be its own reference.

> [!IMPORTANT]
> **The recommended way to run panpatch is [`cactus-panpatch`](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/pangenome.md#patching-assemblies-cactus-panpatch)**, now included in [Cactus](https://github.com/ComparativeGenomicsToolkit/cactus). It is a higher-level interface that builds the pangenome graph and runs panpatch for you in a single command — much simpler than the manual workflow below.

## Quick start

**1. Build a pangenome graph** of your assemblies with [Minigraph-Cactus](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/pangenome.md). The `--reference` and `--chrom-vg full` options are required. List the assemblies in a seqfile (the `.1`/`.2` suffix sets the [haplotype](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/pangenome.md#sample-names)):

```
hs1               https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz
PAN028-verkko.1   PAN028.hap1.verkko.fa
PAN028-verkko.2   PAN028.hap2.verkko.fa
PAN028-hifiasm.1  PAN028.hifiasm.hap1.fa
PAN028-hifiasm.2  PAN028.hifiasm.hap2.fa
```
```
cactus-pangenome ./js seqfile.txt --reference hs1 --chrom-vg full --outName mc --outDir mc   # + cluster options
```

**2. Run panpatch** over all the chromosome graphs in one command:
```
cd mc/mc.chroms
panpatch *.full.vg -r hs1 -s PAN028-verkko -s PAN028-hifiasm --bed patched.bed -f patched.fa > patched.report
```

This patches `PAN028-verkko`, using `PAN028-hifiasm` (and any later `-s` as backups), and writes three independent outputs:

- **`patched.report`** (stdout) — a TSV, one row per candidate patch (see [The report](#the-report));
- **`patched.bed`** — the patched-assembly intervals;
- **`patched.hap1.fa` / `patched.hap2.fa`** — one FASTA per target haplotype.

A chromosome that can't be patched keeps its input contig(s). The BED and FASTAs are written only after every graph succeeds, so a failure never leaves partial output. Add `-p` for progress on stderr.

You can pass one graph or many (`panpatch chr*.full.vg ...`); they are processed in sorted order of file name and their outputs concatenated. A graph without exactly one reference path (e.g. a `chrOther` bin of unplaced contigs) has its target contigs passed through unchanged, and a graph with no target contigs is skipped.

## Reference-free patching

panpatch can run with **no external reference** by using the target haplotype as its own reference — the donor then aligns directly to the target instead of through a third genome. Minigraph-Cactus references must be haploid, so build **one graph per haplotype** and pass that haplotype as both `-r` and the first `-s`. For `PAN028-verkko` haplotype 1, the seqfile drops the external reference and the other haplotype:

```
PAN028-verkko_1   PAN028.hap1.verkko.fa
PAN028-hifiasm.1  PAN028.hifiasm.hap1.fa
PAN028-hifiasm.2  PAN028.hifiasm.hap2.fa
```
```
cactus-pangenome ./js seqfile.txt --reference PAN028-verkko_1 --chrom-vg full --outName mc1 --outDir mc1
panpatch mc1/mc1.chroms/*.full.vg -r PAN028-verkko_1 -s PAN028-verkko_1 -s PAN028-hifiasm \
    --bed patched_1.bed -f patched_1.fa > patched_1.report
```

The target is haploid in this graph (haplotype 0), so its FASTA is `patched_1.hap0.fa`. Repeat with `_2` for haplotype 2. Here the graph's "chromosomes" are the assembly's own contigs, so panpatch fills gaps and completes telomeres within each contig but cannot scaffold across them.

## Building

```
git clone --recursive https://github.com/glennhickey/panpatch.git
cd panpatch && make
```

Missing system libraries are a subset of [vg's](https://github.com/vgteam/vg?tab=readme-ov-file#linux-install-dependencies). Prebuilt Linux binaries are on the [releases](https://github.com/glennhickey/panpatch/releases) page.

## Options

Inputs and outputs:

| option | description | default |
|---|---|---|
| `-r, --reference STR` | reference sample (required) | |
| `-s, --sample STR` | target to patch (first), then donors in priority order (required, repeatable) | |
| `-f, --fasta FILE` | write the patched assembly, one FASTA per target haplotype (`FILE.hap1.fa`, ...) | |
| `--bed FILE` | write the patched-assembly intervals (BED) | |
| `-p, --progress` | print progress to stderr | |
| `-t, --threads N` | threads | all |

`--bed` and `-f` files are written atomically, only on full success. The report always goes to stdout.

What to patch:

| option | description | default |
|---|---|---|
| `--patch-types LIST` | which of `{gap,telomere}` to attempt, comma-separated (scaffolding is always attempted) | `gap,telomere` |
| `-T, --require-telomeres` | require a telomere at both ends, else revert (see [Telomeres](#telomeres)); cannot be combined with a `--patch-types` that leaves out `telomere` | off |
| `--error-bed FILE` | assembly-error intervals on any input assembly, contigs named `SAMPLE#HAP#CONTIG` (see [Error regions](#error-regions)) | |
| `--error-bed-end-margin N` | make an `--error-bed` interval within N bp of either end of its contig a contig-end flag: ignored on the target, and on a donor by a telomere graft from that end (see [Error regions](#error-regions)); 0 makes none, so every flag counts | 0 |
| `--error-bed-max-len N` | ignore a target `--error-bed` interval longer than N bp, after joining intervals that touch or overlap; donor intervals are kept however long (0 keeps them all) | 1000000 |
| `-b, --exclude-bed FILE` | target regions to leave untouched (see [Excluding regions](#excluding-regions)) | |
| `-w, --window N` | window size (bp) for the identity used to match donor haplotypes to the target's | 1000 |

Contig ends (see [Telomeres](#telomeres)):

| option | description | default |
|---|---|---|
| `-M, --max-telomere-patch N` | max bp of target sequence a telomere graft or a tip graft may replace at a contig end (0: none, so a graft may only add sequence at the tip) | 20000 |
| `--max-subtelomere-graft N` | max bp of donor sequence a telomere graft may carry ahead of the donor's telomere, and max bp a telomere or tip graft may add to the end beyond the bp it replaces (0: no limit, and with an `--error-bed-end-margin` a donor's contig-end flags then block its telomere graft like any other) | 2000 |
| `--max-telomere-loss N` | max bp of telomere repeat (runs of `TTAGGG` or `CCCTAA`) a telomere or tip graft may take off the target's end beyond what it brings in (0: no net loss) | 1000 |
| `--min-telomere-graft N` | min bp of donor sequence a telomere or tip graft must bring in: with less it only cuts the target's end back, which is the assembler's to fix, and the end is left as it is (0: no minimum) | 500 |
| `--telomere-threshold F` | min telomere hexamer density to call a telomere | 0.8 |
| `--telomere-report FILE` | standalone: print the per-contig telomere status (`#Contig` lines) of a finished FASTA and exit | |

Patch checks (see [Why a patch is rejected](#why-a-patch-is-rejected)):

| option | description | default |
|---|---|---|
| `--min-cover F` | revert a patch shorter than this fraction of the target contigs it is made from | 0.95 |
| `--graft-recovery F` | reject an interior graft whose sequence shares less than this % of the k-mers it replaces | 50 |
| `--graft-min-bp N` | apply `--graft-recovery` only when at least this many non-N bp are replaced; a smaller graft (e.g. an N-gap fill) is judged without it, by flank anchoring and the size, complexity, no-patch and piece checks | 10000 |
| `--min-flank F` | reject an interior graft, or a donor bridge between two target contigs, whose donor shares less than this % of the target's flank on either side | 50 |
| `--flank-window N` | window (bp) each side over which flank anchoring is measured | 500000 |
| `--max-graft-size-change N` | reject an interior graft that makes its contig more than N bp longer or shorter; a gap fill that replaces mostly `N` only when it makes it shorter. A swap is held to the tighter `--max-swap-size-change`, so at the defaults this limits gap fills (0 disables) | 100000 |
| `--dedup-recovery F` | keep a gap fill that fails `--graft-recovery` when at least this % of the k-mers it replaces are in the target's own sequence either side: it removes one copy of sequence the target has on both sides of the gap, a copy `--max-graft-size-change` does not count (0 disables) | 95 |
| `--min-graft-complexity F` | reject an interior graft that replaces or inserts sequence whose distinct k-mer fraction (every k-mer counted) is below F, over all of it or in any `--graft-complexity-window`, or whose flank (the target's `--graft-complexity-window` beside either end of it) scores below F against a full window (0 disables) | 0.5 |
| `--graft-complexity-window N` | window (bp) in which `--min-graft-complexity` is also measured, so a satellite array inside a larger graft is not diluted, and the length of each flank it measures (0: whole graft only, no flanks) | 10000 |
| `--graft-complexity-min-bp N` | apply `--min-graft-complexity` only when at least this many non-N bp are replaced or inserted | 2000 |
| `--max-swap-size-change N` | excise a swap (a graft over sequence with no `N` gap, or an insertion) that changes its contig's length by more than N, and a gap fill that is shorter than the real sequence it replaces beside its gap by more than N (0 disables) | 10000 |
| `--min-swap-change N` | excise a swap whose donor sequence differs from the target sequence it replaces at fewer than N bases (edit distance) in every `--swap-change-window` of it: a near-identical donor only exchanges a few bases or short indels (0 disables) | 300 |
| `--swap-change-window N` | count `--min-swap-change` in any N bp of the replaced sequence, so that edits scattered over a long swap do not add up to a change (0 counts the whole swap) | 2000 |
| `--no-patch-fasta FILE` | more sequences no graft may replace or put in, besides the built-in rDNA unit (see below) | |
| `--no-patch-kmer-fraction F` | the share of a graft's k-mers (over all of it, or in any 10 kb window) in the no-patch sequences at which it is not made | 0.3 |
| `--patch-rdna` | let grafts take rDNA (the built-in human rDNA unit is otherwise a no-patch sequence) | off |
| `--other-contigs FILE` | the target's contigs that are in none of the input graphs, such as the small ones minigraph-cactus bins as `chrOther`: an interior graft that puts in sequence one of them has is checked (see [A contig the patch takes in](#a-contig-the-patch-takes-in)) | |
| `--contained-contigs MODE` | `move`: keep a graft that takes an `--other-contigs` contig in whole, and report the contig as moved (`moved` row), for the caller to leave its own record out; `reject`: do not make the graft | move |
| `--contained-fraction F` | the share of an `--other-contigs` contig's length that must lie in one piece of the patched record (the graft and 1 Mb of the target either side) for the graft to take it in whole | 0.95 |
| `--duplicate-kmer-fraction F` | the share of a graft's k-mers an `--other-contigs` contig must have for the graft to put in its sequence (and of the contig's k-mers the graft itself must hold to take it in) | 0.5 |
| `--max-graft-pieces N` | excise a graft (interior, tip, or scaffold bridge) spliced from more than N pieces of donor sequence (0 disables) | 1 |
| `--min-donor-fraction F` | make no patch (interior, telomere, tip, or scaffold bridge) from a donor contig, or the piece of one the graph holds, shorter than F of the target contig it would patch (0 disables) | 0.2 |
| `--max-chance-anchor N` | a join on N bp or less of the target that the donor reaches N bp or more out of line with it is a [chance match](#why-a-patch-is-rejected): at an `N` gap it is moved to the nearest node the two share in line, and a gap fill that cannot be moved so, or a swap, is not made (0 disables) | 100 |

## The report

The stdout report is a TSV with one row per candidate patch:

```
chrom  hap  type      target              target_bp  donor       donor_bp   replaced_bp  kmer%  flankL%  flankR%  decision  reason                                               target_start  target_end
chr12  2    gap-fill  haplotype2-0000064  132285855  CM088792.1  133100000  1175239      98.4   100.0    100.0    accepted  .                                                    63000000      64175239
chr14  1    gap-fill  haplotype1-0000004  101799395  CM090131.1  101948476  197297       0.4    98.1     100.0    rejected  k-mer recovery 0.4% < 50.0% (repeat-region misjoin)  101051458     101248755
```

(Shown aligned and with contig names shortened; the real output is tab-separated and uses full path names.)

- `type` is `gap-fill` (a donor graft inside a contig, or a [tip graft](#tip-grafts)), `telomere` (a telomere graft), `scaffold` (a join of two target contigs; `donor` is the bridging donor, or the second contig when they are joined directly), `passthrough` (a target contig written out unchanged, because it is not part of the patched contig or its graph has no reference chromosome) or `moved` (an `--other-contigs` contig that an accepted graft takes in whole: `target` is that contig, `donor` the contig the graft patches, and the caller leaves the moved contig's own record out; see [A contig the patch takes in](#a-contig-the-patch-takes-in)).
- `replaced_bp` is the target sequence replaced, and `target_start`/`target_end` its place on the target contig.
- `kmer%` is the percent of the replaced sequence's k-mers found in the graft (content); `flankL%`/`flankR%` are how much of the target's flank each side the donor shares (locus).
- `decision` is `accepted` or `rejected`, with the cause in `reason`. When a whole contig reverts, every patch accepted on it becomes `rejected` with `contig reverted: <cause>`.
- An `N` gap that is still in a patched contig, with no other row about it, gets a rejected `gap-fill` row of its own (`no donor could be threaded across this gap; kept as it is`, with the gap's place). A contig with gaps and no patch at all gets one row, `no patches from other assemblies were found; contig kept as it is`.
- A value that does not apply is `.`.

A contig that needs no patch has no row. After each haplotype's rows comes a `#Contig` line for every sequence written, with its length, whether each end has a telomere (and the hexamer density measured there), and how many `N` gaps (runs of `N`) it still holds:

```
#Contig NAME len=<N>bp left=YES|NO(<density>) right=YES|NO(<density>) gaps=<count>
```

These numbers let you scrutinise borderline calls and retune the checks. A sequence is telomere-to-telomere only with a telomere at both ends and `gaps=0`.

The `--bed` file lists, in order, the contig intervals (path, start, end, strand) that make up each output sequence:

```
#Patched assembly on chr8 for PAN028-verkko#1:
PAN028-hifiasm#2#h2tg000032l#0	2	27	+
PAN028-verkko#1#haplotype1-0000008#0	0	64821530	+
```

A patched sequence is named `<chrom>_hap_<N>` in the FASTA. A reverted or passed-through contig keeps its own name, under a `#Unpatched (input contig)` or `#Passthrough` header in the BED.

## Telomeres

Telomere completion is **on by default**; `--patch-types gap` turns it off (and `--patch-types telomere` turns gap filling off). If the target stops short of a telomere at an end, panpatch splices on a donor that does reach one. The handoff is made at the nearest graph node both assemblies share, so the target's tail past that node is replaced by the donor's run to its telomere. Each graft is a `telomere` row in the report.

Telomere grafts are kept small, because a telomere is missing from an assembly for a reason: reads represent it poorly, so neither the assembler nor read-based QC can vouch for much sequence at a contig end.

- `-M/--max-telomere-patch` caps how much target sequence a graft may replace.
- `--max-subtelomere-graft` caps how much donor sequence a graft may carry ahead of the donor's telomere array. It also caps how much longer the graft may make the end than it was, telomere included: where the target has nothing to replace, a graft adds at most this much.
- `--max-telomere-loss` caps how much more telomere repeat (runs of `TTAGGG` or `CCCTAA`) a graft may take off the target's end than it brings in: a capless tip can be junk over a longer array than the donor's. 0 allows no net loss. The repeat is counted the same way on both sides, as runs of two or more perfect units, so an array degraded by variant repeats counts for less than its length.
- `--min-telomere-graft` sets how much donor sequence a graft must bring in. Where the target has its own array under a capless tail, the nearest handoff is inside the two arrays, and the graft is the few bp from there to the donor's end: it only cuts the tail off. That is the assembler's to fix, and a handoff further in would only swap the donor's array for the target's, so the end is left as it is.

A donor whose graft is over the subtelomere cap, or whose run to its telomere contains an `N` or one of its own `--error-bed` intervals (other than, with an `--error-bed-end-margin`, a [contig-end flag](#error-regions) at that end), is skipped for the next one; such a donor is reported as a rejected row if no other donor completes the end. Over the other limits the end is left as it is, and the graft is reported as a rejected row: if the nearest usable handoff is further in than `-M`, or its graft would make the end too much longer, lose too much telomere repeat, or bring in less than `--min-telomere-graft`. The growth and loss limits say that the target's end and the nearest donor's disagree, and a further donor under the growth cap could simply be one with a shorter array.

A telomere graft therefore brings in the donor's telomere array, in place of at most `-M` bp of the target's end. It does not bring in a subtelomere the target lacks, add more than `--max-subtelomere-graft` where the target ends without a telomere, leave a much shorter array than the target had, or only cut the target's end back to an array it already has.

The limits on growth and on telomere loss come from the HPRC pilot, where ONT reads (which, unlike HiFi reads, reach into telomere arrays) were realigned to each patched end. Where a graft grew an end by 4.5 kb, the reads ran on 12 kb past the target's end, through a segment the donor lacks, before reaching their telomere. Where grafts left a target's array 2.6 to 8.8 kb shorter, the reads' telomeres were at least as long as the array the target had, and ran past the new tip.

The minimum comes from the same pilot, with TTT assemblies as targets. 23 of its 26 telomere grafts brought in 2 to 221 bp, each cutting 0.2 to 2.4 kb of capless tail off an array the target already had. In two of them, the end left was a 0.5 to 0.6 kb telomeric fragment that no read reaches, past 1.7 to 2.7 kb of non-telomeric sequence beyond the array where the reads stop. The other three brought in 0.9 to 11 kb of the donor's array.

A contig whose end can't be completed is **kept** as it is, with its other patches. `-T/--require-telomeres` makes this strict: each patched sequence must begin and end with a telomere (density ≥ `--telomere-threshold`), and one that doesn't reverts to its input. With `-T`, an end left uncapped is also reported, as having no donor that reaches a telomere or as a telomere that is present but buried or degraded.

Two checks apply with or without `-T`: a patch may never trim off an end of a target contig that already has a telomere, and (while telomere patching is on) a patched sequence with an internal telomere, the sign of a scaffold misjoin, reverts.

`--telomere-report FILE` prints the same `#Contig` lines as the report for any FASTA (plain or gzipped) and exits; it needs no graph, `-r` or `-s`. Use it to measure an assembly that was processed further after panpatch ran.

### Tip grafts

Where the target cannot reach one of its ends (an `N` gap or a flagged region near the tip) and a donor carries the patch out past the target's outermost piece, nothing anchors the far end of the graft. Such a tip graft is held to a telomere graft's limits:

- it may replace at most `--max-telomere-patch` bp of the target's end;
- it may add at most `--max-subtelomere-graft` bp more than it replaces;
- it may not take off a telomere the target has, or more than `--max-telomere-loss` bp more telomere repeat than it brings in;
- it must bring in at least `--min-telomere-graft` bp of donor sequence;
- it must be one piece of donor sequence (`--max-graft-pieces`);
- its donor may not be [too short to place](#why-a-patch-is-rejected) (`--min-donor-fraction`);
- neither the donor sequence it adds nor the target end it replaces may be rDNA, or other no-patch sequence.

One that fails is dropped and the target keeps its own end. The donor's end is taken only up to its first `N` or `--error-bed` interval, and no telomere graft is made on top of it. Tip grafts are gap filling: they are `gap-fill` rows in the report, and `--patch-types telomere` leaves them out.

## Error regions

`--error-bed FILE` lists intervals that QC flagged as assembly errors, on the target or on any donor. panpatch replaces the target's flagged sequence with a donor's where it can, and never uses a donor's.

Without it, panpatch has no way to tell an error in a donor's assembly from a real difference: it has neither reads nor annotation. On the HPRC pilot, with no error BEDs it filled 12 more `N` gaps, and the reads contradicted 7 of them (six near chr14's q end, one on chr22); the donors' QC flags kept all 12 out.

The graph must be built from the assemblies as they are, not with the flagged regions masked to `N`. A donor that agrees with a flagged stretch of the target then shares its nodes, and a patch differs from the target only where the donor does.

- **Contig names** are those of the graph: `SAMPLE#HAP#CONTIG` (`HAP` is 0 for a haploid sample), or a full path name. Coordinates are on the whole contig; where the graph holds only a subrange of it, they are shifted to match. A sample that is in no input graph gets a warning.
- **Contig ends**: nearly every contig end is flagged, mostly because read coverage falls off there, and the flag often runs far in. By default such a flag counts like any other. A donor's flagged end goes into no patch, so no telomere graft takes it. A target's flagged end is replaced only by a graft whose flanks can anchor it, so not by a swap whose only anchor past it is the telomere array (an [unanchored flank](#why-a-patch-is-rejected)). On the HPRC pilot (TTT targets, hprc-r2 donors of the same samples), each of the three telomere grafts that brought in donor sequence took a donor end its own QC had flagged, and the targets' ONT reads bore the flags out: none reached the outer 4.5 kb of one graft, they spanned 0.6 kb at the start of another with a deletion, and the third changed nothing they could see.
  - `--error-bed-end-margin N` makes an interval within N bp of either end of its contig a contig-end flag, after joining intervals that touch or overlap, so a flag split over several lines counts as one. On the target, a contig-end flag is then ignored, however far in it runs, and the end is left to [telomere patching](#telomeres) and its limits. On a donor, it is ignored only by a telomere graft from that end, which takes just the donor's telomere and at most `--max-subtelomere-graft` ahead of it. Every other patch respects it, a donor flagged from end to end stays flagged, and with `--max-subtelomere-graft 0` (no limit) telomere grafts respect every donor flag.
  - Where the graph holds only a piece of a contig, only the contig's start can count as an end.
- **Long intervals**: a target interval longer than `--error-bed-max-len` (1 Mb), after joining, is ignored. A QC call that long only says that something is wrong somewhere in it, and replacing all of it cannot be verified: a donor of the same haplotype passes every test while it changes bases scattered over megabases. On the HPRC pilot, one error-class interval in the QC consensus ran 34.9 Mb (HG00350 hap1 chr5). Only 8 kb at its edge was flagged by two tools; the rest was one tool's misjoin call. A donor of the same haplotype then replaced 23.4 Mb of it, differing at 145 bases and in no structural way. A donor's intervals are kept, however long.
- **On the target**, a flagged region is replaced where a donor can thread across it, and kept where none can. The target takes over again at the last node it shares with the donor, so the swap ends with the flagged region.
- **On a donor**, flagged sequence never goes into a patch: not in a gap fill or scaffold bridge, and not in a telomere or tip graft (except, with an `--error-bed-end-margin`, for a contig-end flag, which a telomere graft from that end ignores).
- A flag is on a path, not a node: where the target's flagged sequence is aligned to a donor's unflagged copy, the donor's can be used.
- A donor that spells exactly the sequence it would replace is reported as rejected, `nothing to patch`. One that differs from it at fewer than `--min-swap-change` bases in every `--swap-change-window` is not used either (a [near-identical swap](#why-a-patch-is-rejected)).
- A replacement is checked like any other graft (see [Why a patch is rejected](#why-a-patch-is-rejected)), and one that runs off the end of the target is a [tip graft](#tip-grafts).

## Excluding regions

`-b/--exclude-bed FILE` lists target regions panpatch must leave untouched (it keeps the original target sequence there, never substituting a donor). Coordinates are in the first `-s` sample, and the first column is the full target-contig path name as it appears in panpatch output. This is handy for acrocentric rDNA-adjacent gaps that would otherwise be overfilled:

```
echo -e "PAN027-verkko-1#0#PAN027.chr22.paternal\t11000000\t13000000" > exclude.bed
panpatch chr22.full.vg -r PAN027-verkko-1 -s PAN027-verkko-1 -s PAN027-herro -b exclude.bed
```

## Why a patch is rejected

panpatch errs on the side of leaving the target as it is. A patch that fails a check is either dropped on its own, the rest of the contig's patches being kept, or reverts the whole contig to the target's input contig(s). Either way it is a report row with `decision` `rejected` and the cause in `reason`.

**A patch dropped on its own**

A donor's `N`s and `--error-bed` intervals are never used (except, with an `--error-bed-end-margin`, for a [contig-end flag](#error-regions) in a telomere graft from that end): a donor is not threaded across them, and only the target is, keeping its own gap or flagged sequence where no donor can replace it.

An interior graft, a donor run between two pieces of the same target contig, is excised and the target's own sequence restored if it is:

- **A misjoin by content** — it replaces ≥ `--graft-min-bp` non-N bp and its sequence shares < `--graft-recovery` % of their k-mers. A gap fill that [removes a duplicate](#duplicates-either-side-of-a-gap) passes.
- **A misjoin by locus** — its donor shares < `--min-flank` % of the target's flank, within `--flank-window`, on either side: the graft is at the wrong locus, or its donor runs out or diverges just past it. This is the only test an `N`-gap fill can be given. A swap is held to it as well as to k-mer recovery, which checks the swap's content but not how it is anchored; a swap close to the end of its donor contig therefore fails it.
- **Unverifiable by size** — it changes the contig's length by more than `--max-graft-size-change` (a satellite array or rDNA gap swapped for the donor's). A gap fill that replaces mostly `N` (no more real sequence than gap) is held to it only when it makes the contig shorter, not counting a copy it [removes as a duplicate](#duplicates-either-side-of-a-gap): an `N` gap's length is only a placeholder, so a fill longer than the gap says nothing by its length, while one that shortens the contig drops real sequence, or finds the gap shorter than its placeholder. On HPRC Verkko assemblies, a 100 kb placeholder can hide 214 kb. A fill that replaces mostly real sequence is held to it both ways, as any graft.
- **Swap changing the length** — a graft over sequence with no `N` gap (or a pure insertion) that changes the contig's length by more than `--max-swap-size-change`: a copy-number change in an array or a tandem duplication, which k-mer recovery cannot check. An `N` gap's length is only a placeholder, so a gap fill is held to it only on the real sequence it also replaces (a flagged interval beside the gap): a fill shorter than that sequence by more than `--max-swap-size-change` drops at least that much of it.
- **rDNA, or other no-patch sequence** — the replaced or inserted sequence, over all of it or in any 10 kb window, shares at least `--no-patch-kmer-fraction` of its distinct (sampled) k-mers with the no-patch sequences: the human rDNA unit (GenBank KY962518.1, built into panpatch; `--patch-rdna` turns it off) and any `--no-patch-fasta`. rDNA units are near-identical, so any copy shares their k-mers and k-mer recovery passes whichever copy is swapped in, and a unit (about 45 kb) is too long for the windowed complexity test to see it repeat. The windows keep a unit inside a longer graft from being diluted by the sequence around it. Tip grafts are held to it on both sides, and a scaffold bridge that fails it reverts the scaffold. Telomere grafts are not checked: within their limits (`-M`, `--max-subtelomere-graft`) one cannot reach from a telomere to the rDNA array. On the HPRC pilot, with error BEDs that leave satellites in, a prototype of this test (over whole grafts) caught all 77 rDNA swaps at 30%, and only one other swap among 659.
- **Spliced from several donor pieces** — the graft is more than `--max-graft-pieces` pieces of donor sequence: pieces of two donor contigs, or of one contig on both strands or out of its order. Each piece is anchored where it switches, so the tests above can pass, but the graft spells sequence that no donor has in one piece. On the HPRC pilot such grafts were the largest length changes in a recipe's swaps (+44 kb, +27 kb, −19 kb, +13 kb), in pericentromeric segmental duplications. A scaffold bridge of several pieces reverts the scaffold.
- **Donor too short to place** — the graft's donor contig, or the piece of one the graph holds, is shorter than `--min-donor-fraction` of the target contig it patches. A donor that short has too little sequence around the patch for the alignment to show where it belongs, and in sequence several chromosomes share it can be aligned to the wrong one; a contig that is not placed on a chromosome is often that short. The measure is relative, so it holds for any genome size. On the HPRC pilot, the one swap from a donor under 0.2 of its target contig (a 6 Mb unplaced contig, 0.13 of a 47 Mb chr21 contig) put chr13 short-arm sequence on chr21: its donor piece matches chr13 with 4 differences in 33 kb, and the chr21 sequence it replaced with 374, and HiFi reads backed the target 49 to 0. The two telomere grafts it stops were from donors at 0.02 and 0.04 of their targets; by ONT reads, one made its array 4 kb longer than any read's. Every other patch's donor was at least 0.38 of its target contig. Telomere and tip grafts are held to it too, and a scaffold bridge that fails it reverts the scaffold.
- **Joined on a chance match** — at either end the graft joins its donor on a node of at most `--max-chance-anchor` bp of the target that the donor reaches at least that much further out of line with it: the node's few bases matched the donor by chance, somewhere other than their own copy in it, and the graft would drop the donor's sequence between. At an `N` gap the join is first moved to the nearest node the two share in line (see [Algorithm](#algorithm)), so a fill is rejected only when the donor does not come back in line with the target within 100 kb. A swap's join is not moved, since that would replace target sequence outside its flagged interval, and k-mer recovery and `--max-swap-size-change` can miss what it drops. On the HPRC pilot, cactus had aligned a target's last 2 bp before an `N` gap to the donor 9,985 bp past their own copy, and the fill dropped those 9,985 bp: the other haplotype and the donor both have them, and the 51 ONT reads that cross them carry them. With the join moved, the fill has them, and HiFi and ONT reads cross both its ends. No accepted swap had such a join; two candidates that other tests rejected did.
- **Unverifiable by content** — it replaces or inserts ≥ `--graft-complexity-min-bp` of low-complexity sequence: a distinct k-mer fraction < `--min-graft-complexity` over all of it, or in any `--graft-complexity-window`, so an array inside a larger graft is caught. Every k-mer is counted: an array with a short unit has only as many distinct k-mers as its unit is long, so a sample of k-mers could miss them all. Any tandem array of the same satellite family shares its k-mers, so k-mer recovery cannot tell a faithful copy from a different one.
- **Unanchored flank** — the target's sequence beside either end of the graft, the `--graft-complexity-window` (10 kb) next to the junction, has a distinct k-mer fraction < `--min-graft-complexity`, counted against a full window: it is a tandem repeat, or the contig ends before the window does. Flank anchoring counts the nodes a flank shares with the donor, and a telomere array shares its nodes with every haplotype's array at that end (cactus aligns each to a synthetic telomere for its chromosome arm), but a tandem array pins no position: nothing says where along it the donor's sequence joins the target's. On the HPRC pilot, with no contig-end exemption, 32 swaps of flagged sequence at contig ends were made, and 30 of them were anchored on their outer side only by the telomere; the reads contradicted 10 of them. This test rejects those 30 and keeps the other two, which the reads support. A subtelomere swap needs unique sequence between it and the telomere.
- **Identical** — the donor spells exactly the sequence it replaces: `nothing to patch`. This is judged before every other test, so a no-op is not counted as a rejected patch.
- **Near-identical swap** — a swap whose donor differs from the target sequence it replaces at fewer than `--min-swap-change` bases (edit distance) in every `--swap-change-window` bp of it. Read QC flags mostly structural errors (collapses, false duplications, misjoins), which a donor that agrees with the target almost everywhere cannot be fixing; such a swap only exchanges a few bases or short indels. A swap that differs at `--min-swap-change` bases or more in all is counted again in windows of the replaced sequence, on an alignment through the 31-mers the two sequences each have once (in runs of 10 on one diagonal, as a single 31-mer in a tandem repeat can pair different copies), so that a long swap does not pass on differences scattered over it: a donor of the other haplotype differs at about one base per kb, which over a few hundred kb adds up past any count of the whole. On the HPRC pilot (TTT targets, hprc-r2 donors of the same samples), about 95% of swaps changed 100 bases or fewer. At the bases they changed (6 haplotypes of 3 samples), HiFi reads backed the target's base in 52 swaps and the donor's in 21, plus 19 at holes in the target's read coverage (17 to 1 for the target among uniquely placed reads), and some swaps copied the other haplotype's allele into the target, erasing heterozygous sites. At the old default (100, over the whole swap), 7 BED swaps of 41 to 297 kb in the pilot passed on 102 to 296 edits; none has more than 178 in any 2 kb. At the largest changes of 6 of them, the reads backed the donor at 2 (a VNTR and a pentanucleotide repeat, lengthened), only the target at 2 (each of these swaps put in a 110 or 125 bp deletion that no read carries), and were split at 2. The 27 other BED swaps each replace a 2 to 21 kb block, with 537 or more edits in some 2 kb; reads run through every new block and almost none through the blocks they replaced. It is judged right after an identical donor.
- **Part of a contig outside the graph** — with `--other-contigs`, the graft puts in sequence one of those contigs has (at least `--duplicate-kmer-fraction` of the graft's k-mers), but does not take that contig in whole: the output would hold that sequence twice, and moving the contig would cut it. With `--contained-contigs reject`, a graft that does take one in whole is not made either. See [A contig the patch takes in](#a-contig-the-patch-takes-in).
- **Not asked for** — gap filling is turned off by `--patch-types`.

At a contig end:

- **Tip graft** — one over its [limits](#tip-grafts) is dropped, and the target keeps its own end.
- **Telomere graft** — one that would replace more than `--max-telomere-patch` of the target, carry more than `--max-subtelomere-graft` ahead of the donor's telomere or grow the end by more than that, take off more than `--max-telomere-loss` more telomere repeat than it brings in, bring in less than `--min-telomere-graft` of donor sequence (it would only cut the target's end back), or take in a donor's `N`s or flagged sequence (other than, with an `--error-bed-end-margin`, a contig-end flag at that end) is not made (see [Telomeres](#telomeres)). A donor too short to place (`--min-donor-fraction`) is passed over, as one with `N`s is, and the next donor tried. Where both ends' grafts would cross on a short contig, neither is made.

**The whole contig reverts**

- **Too short** — the patch is shorter than `--min-cover` of the target contigs it is made from.
- **Same-sample interior splice** — one of the target's own spare fragments is stitched into the middle of a contig that already spans the region (a repeat-region misjoin).
- **Low k-mer recovery** — the donor sequence still inside a target contig, taken together, fails `--graft-recovery`; a backstop for grafts the excision above does not handle. A gap fill kept as a duplicate removed is left out of it.
- **Wrong-locus scaffold bridge** — a donor bridging two target contigs shares < `--min-flank` % of either contig's flank.
- **Discarded telomere** — the patch trims off an end of a target contig that has a telomere, however little it trims.
- **Sequence written twice or out of order** — a final check: the patch uses a stretch of a path twice, uses a target contig on both strands or out of its own order, or puts donor sequence where a target contig it does not use (and which is written out as it is) already has it.
- **Internal telomere** (unless `--patch-types gap`) — a telomeric run of 1 kb or more lies at a scaffold join: either contig's end there, or the donor bridge between them.
- **With `-T`: a missing telomere** — the patched sequence does not begin and end with a telomere, e.g. because the only graft for an end is too large.

A target that shares too few anchors with the reference to be threaded is also left as it is, as is a contig with gaps that no donor can patch; each gets a row saying so.

Quality control is heuristic — these checks catch the common misjoins, but there is no full alignment-based scoring of a patch.

### Duplicates either side of a gap

Where the two pieces of an assembly path either side of a gap overlap, the sequence just before the gap is there again just after it. A donor that spans the gap has it once, and its fill removes one of the target's copies. The fill shares few of the k-mers it replaces, since they are in the copy kept beside it, not in the donor sequence, and it fails k-mer recovery. Such a gap fill is kept when at least `--dedup-recovery` % of the k-mers it replaces are in the target's own sequence either side (as far as the replaced length, and at least 50 kb, each way). The copy an assembler makes of the same reads twice is all but exact, while a paralog nearby, such as a segmental duplication or a satellite array, shares fewer; the donor sequence is not counted, since k-mer recovery judges what it puts back. Its report row says `removes a duplicate`. The copy it removes is not counted against `--max-graft-size-change`, but the `N` gap it fills still is, so a donor that finds a long gap placeholder nearly empty is held to the limit as any other fill is. The fill must pass every other test, flank anchoring included. A fill that also removes sequence found nowhere else nearby fails, however large its duplicated part.

On Verkko assemblies of 18 HPRC samples, scored against their curated (TTT) assemblies, this kept 13 deduplications, each with 99.6–100% of the k-mers it replaces in the target's sequence either side; no candidate it turned down there had more than 88% (on the curated assemblies, one had 91.5%: see below). Of the four at gaps the curation also closed, three match the curation (0–17 differences over 112–434 kb). The fourth makes the same change, but the copy it keeps differs from the curation at 2,327 bases, as both of the target's copies did: the target had the other haplotype's allele there, which the curation rebuilt. The other nine are at gaps the curation left open. The three fills that differed from the curation with k-mer recovery off are turned down (2.4%, 8.1% and 59.9%). On the curated assemblies themselves it makes no fill: four candidates that pass it would fill `N` gaps of 189–305 kb with nothing, over `--max-graft-size-change`, and one beside a centromere's array has 91.5%.

### A contig the patch takes in

minigraph-cactus builds one graph per chromosome, and bins the target's contigs too small to place on one (and any it cannot place) into a graph of their own, `chrOther`. So when panpatch fills a gap in a chromosome, it cannot see a small contig of the target's that already holds the sequence it puts in: an assembler often leaves the contents of a gap it could not close as a contig of their own. The fill is then right, but the output has that sequence twice, once in the gap and once as the small contig. (Within a graph, panpatch reverts a contig whose patch puts donor sequence where another target contig already has it: *Sequence written twice or out of order*, above.)

With `--other-contigs`, each interior graft (a gap fill or a swap) is checked against those contigs, by their (sampled, canonical) 31-mers. One that has at least `--duplicate-kmer-fraction` of the graft's k-mers is a contig whose sequence the graft puts in. The graft takes the contig in whole if at least `--contained-fraction` of the contig lies in one piece of the patched record, over the graft and up to 1 Mb of the target either side (a contig left beside a gap often overlaps the target's sequence there a little, which is why the flanks count), and the graft itself holds at least `--duplicate-kmer-fraction` of the contig's k-mers. "In one piece" is judged on the contig's k-mers: that share of them must have a copy on one diagonal of the record (on either strand, within a few kb), repeated k-mers included, as their true copy is on it. Every k-mer of a contig can be in the record without the contig being there: in a segmental duplication, its pieces can lie apart, in another order or number, and leaving such a contig out would lose sequence. On the HPRC pilot (reference-free, TTT targets, no error BEDs), the four gap fills that take a small contig in whole had 100.0% of it in one piece (contigs of 274–618 kb, which whole-contig alignments confirm), and the three that put in part of one had 35–62%: the gap fills are kept and the contigs moved, and those three are not made. All three are on chr14 near its q-arm end, where a contig's pieces lie apart in the record. By default (`--contained-contigs move`) such a graft is kept, and a `moved` row names the contig, which is now redundant; panpatch writes no record for a contig that is in none of its graphs, so the caller leaves the contig's own record out (cactus-panpatch does). With `--contained-contigs reject` the graft is not made, and the gap stays. A graft that puts in sequence of a contig it does not take in whole is never made: moving the contig would cut it, and keeping it would leave that sequence twice. If the patched contig later reverts, its `moved` rows are rejected with it, and the contig stays.

## Algorithm

All contigs are first binned by haplotype (the input need not be trio-phased) using average alignment identity in the graph over `-w` windows, so e.g. verkko's haplotype 1 is matched to the right hifiasm haplotype.

<img src="panpatch-1.png" height=60% width=60%>

The reference path is then scanned left-to-right for *anchors* — nodes where an assembly path starts, ends, or branches — and a path is threaded through them from the first to the last anchor, staying on the highest-priority assembly at each junction. That path is the patched, ideally T2T, contig.

<img src="panpatch-2.png" height=60% width=60%>

The threading is conservative about donors. A donor is followed only on the strand the reference runs and only forwards: it stops at an anchor that is behind it or that it crosses in the opposite direction to the reference (an inversion). A path is not taken up at a node it visits more than once. A donor is never followed across its `N`s or its `--error-bed` intervals, while the target is, when no donor gets past them. Where a donor is taken up at an `N` gap, or the target taken up again after one, on a few of the target's bases that match the donor by chance, out of line with it, the two are joined instead at the nearest node they share in line (`--max-chance-anchor`), so the fill keeps the donor sequence between.

The threaded path is then checked in stages (see [Why a patch is rejected](#why-a-patch-is-rejected)): tip grafts are limited, missing telomeres grafted on, bad interior grafts excised, and the result checked as a whole.

Running time: `cactus-pangenome` takes a couple of hours on a cluster; the single `panpatch` command over all chromosome graphs takes ~2 minutes on a desktop.

**Limitations:** entirely reference-based (no anchors are found where the graph doesn't align contigs to the reference, e.g. some acrocentric short arms); the left-to-right search is simple and some cases would benefit from a more general graph search.

## Citation

If you use panpatch, please cite:

> Cechova M, Potapova TA, Rechtsteiner A, Hickey G, *et al.* Complete genomes of a multi-generational pedigree to expand studies of genetic and epigenetic inheritance. *bioRxiv* (2025). [doi:10.64898/2025.12.14.693655](https://doi.org/10.64898/2025.12.14.693655)
