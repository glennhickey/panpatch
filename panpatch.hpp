#pragma once

#include <unordered_map>
#include <map>
#include <string>
#include <fstream>
#include "handlegraph/path_handle_graph.hpp"

using namespace std;
using namespace handlegraph;

// BED regions parsed from file: contig_name -> vector of [start, end) intervals
using BedRegions = unordered_map<string, vector<pair<int64_t, int64_t>>>;

// Sorted, merged intervals in reference coordinates representing excluded regions
using ExcludedRefRegions = vector<pair<int64_t, int64_t>>;

// Assembly-error intervals (--error-bed) on the paths of one graph: path -> sorted, merged [start, end)
// offsets along the path.  A step that overlaps one cannot be used to patch: the target's flagged steps
// are replaced by donor sequence where a donor can thread across them (and kept where none can), and a
// donor's flagged steps never go into a patch.  Unlike masking the assemblies to N before the graph is
// built, the flagged sequence is still aligned, so a donor that agrees with the target shares its nodes
// and the patch differs from the target only where the donor does.
using ErrorRegions = unordered_map<path_handle_t, vector<pair<int64_t, int64_t>>>;
// the --error-bed intervals telomere patching respects, by the end of the donor path a graft runs to: each leaves
// out a donor's contig-end flag at that end (see error_bed_to_paths)
struct TelomereErrorRegions {
    ErrorRegions to_start;   // a graft that runs to its donor path's start
    ErrorRegions to_end;     // a graft that runs to its donor path's end
};

// Sequences no graft may replace or put in (the built-in rDNA unit, --no-patch-fasta), as (sampled, canonical) 31-mers:
// a graft whose replaced or inserted sequence, as a whole or in any `window`-bp window, shares at least
// `fraction` of its k-mers with them is not made.  For high-copy sequence whose k-mers any copy shares, so a
// swap of it cannot be verified: the rDNA unit
struct NoPatch {
    unordered_set<uint64_t> kmers;
    double fraction = 0.3;
    int64_t window = 10000;
};
// load a (plaintext) FASTA into a NoPatch's k-mer set; returns the number of sequences read, -1 on error
int64_t load_no_patch_fasta(const std::string& path, NoPatch& no_patch);
// add one sequence (such as the built-in rDNA unit) to a NoPatch's k-mer set
void add_no_patch_sequence(const std::string& seq, NoPatch& no_patch);
// the fraction of the distinct sampled k-mers of s found in no_patch, the highest over the whole of s and its
// no_patch->window-bp windows; -1 when s has too few to judge (or no_patch is empty)
double no_patch_fraction(const std::string& s, const NoPatch* no_patch);

// The target's contigs outside these graphs (--other-contigs), as (sampled, canonical) 31-mers.  minigraph-cactus
// bins each of the target's contigs too small to be a chromosome into one unplaced graph (chrOther), apart from the
// chromosome graph a gap fill is made in, so the gap fill cannot see a small contig that already holds the sequence
// it puts in.  An interior graft whose inserted sequence shares at least `shared` of its k-mers with one of them
// puts in sequence the target already has.  When the contig lies in one piece of the patched record (the graft and
// `window` bp of the target either side) over at least `contained` of its length, and the graft itself holds at
// least `shared` of its k-mers, the graft takes the contig in whole: it is kept, with a "moved" report row naming the
// contig, whose own record the caller leaves out (or, with `reject`, it is not made).  A graft that puts in part of a
// contig without taking all of it in is not made: moving the contig would cut it.  "In one piece" is judged on their
// sampled k-mers: that share of the contig's must have a copy on one diagonal of the record, on either strand.  The
// k-mers alone could be in the record in scattered copies (a segmental duplication), which the contig would hold in an
// order, or a number, the record does not
struct OtherContigs {
    std::vector<std::string> names;                                // in file order
    std::vector<int64_t> lengths;
    // each contig's sampled k-mers in order along it: (start, hash, whether the k-mer, not its reverse complement, is
    // the canonical one)
    std::vector<std::vector<std::tuple<int64_t, uint64_t, bool>>> kmers;
    std::unordered_map<uint64_t, std::vector<int32_t>> index;      // a k-mer -> the contigs with it, in file order
    double contained = 0.95;
    double shared = 0.5;
    int64_t window = 1000000;
    bool reject = false;
};
// load a (plaintext) FASTA of the target's other contigs; returns the number of contigs read, -1 on error
int64_t load_other_contigs(const std::string& path, OtherContigs& other);
// one of the target's other contigs that a graft puts in sequence of
struct OtherContigMatch {
    int32_t contig = -1;     // index in OtherContigs
    double graft_share = 0;  // of the graft's distinct sampled k-mers, the fraction the contig has
    double in_graft = 0;     // of the contig's distinct sampled k-mers, the fraction in the graft
    double one_piece = 0;    // the fraction of the contig's sampled k-mers in one piece of the graft and the window either side
    bool contained = false;  // taken in whole: one_piece >= other.contained and in_graft >= other.shared
};
// the other contigs that share at least other.shared of a graft's inserted k-mers, in file order; none when the
// graft is too short to judge.  record_window: the patched record over the graft and up to other.window bp either
// side, in the record's own orientation (the target's flank either side, reverse-complemented if the target contig
// is threaded in reverse, around the inserted sequence)
std::vector<OtherContigMatch> match_other_contigs(const std::string& inserted, const std::string& record_window,
                                                  const OtherContigs& other);

// Path order.  panpatch never relies on the order in which the graph lists paths, or the steps on a
// node: that order belongs to the graph implementation, it changes between libbdsg versions, and the
// position overlay builds it in parallel (so it can even change with the thread count).  Paths are
// sorted by name instead, so every tie-break and every output order is the same whatever the graph.

// sort paths by name, in place
void sort_paths_by_name(const PathHandleGraph* graph, vector<path_handle_t>& paths);

// the paths of a sample, sorted by name
vector<path_handle_t> sample_paths(const PathHandleGraph* graph, const string& sample);

// compute overlap identity between set of ref_paths (treated colletively) with each path in the
// other_paths 
// the identity is computed in windows of size w. for a given window the identity is
// #exact matchces / w
// the overall identity  is average over all windows, excluding empty windows
unordered_map<path_handle_t, double> compute_overlap_identity(const PathHandleGraph* graph,
                                                              const vector<path_handle_t>& tgt_paths,
                                                              const vector<path_handle_t>& other_paths,
                                                              int64_t w=1000);

// process the above coverage map to select which paths for each sample best cover the input
// path.  in other words, it tries to find the best haplotype for each other sample (the lowest
// haplotype number on a tie).  each sample's paths are sorted by name
unordered_map<string, vector<path_handle_t>> select_sample_covers(const PathHandleGraph* graph,
                                                                  const unordered_map<path_handle_t, double>& coverage_map);

// parse a BED file into regions keyed by contig name
// skips comment/header lines (starting with #, track, browser)
BedRegions parse_bed_file(const string& bed_filename);

// map --error-bed regions onto the paths of one graph.  a BED contig names a path as SAMPLE#HAP#CONTIG
// (PanSN, as the graph names it: HAP is 0 for a haploid sample) or by its full path name; a path's
// subrange, if it has one, shifts the coordinates.  intervals are merged and clipped to the path.
// a contig-end flag -- a merged interval that starts within end_margin bp of its contig's start, or ends within
// end_margin bp of its end (0: none is) -- is flagged mostly because read coverage falls off there.  on a path of
// target_sample it is dropped, however far in it runs, leaving the end to telomere patching.  on a donor it is
// kept, but left out of telomere_regions (if given) for a graft that runs to that end: telomere patching takes
// only a donor's telomere-capped end, and little ahead of the telomere.  a donor interval that runs from end to
// end (the whole contig is flagged) is kept for every patch.  a target interval longer than max_target_len bp
// (0: none is) is dropped too: a QC call that long says only that something is wrong somewhere in it
ErrorRegions error_bed_to_paths(const PathHandleGraph* graph, const BedRegions& error_bed, int64_t end_margin,
                                int64_t max_target_len, const string& target_sample,
                                TelomereErrorRegions* telomere_regions = nullptr);

// true if this step's node overlaps an error interval of the step's own path
bool step_in_error(const PathHandleGraph* graph, const step_handle_t& step, const ErrorRegions& error_regions);

// convert BED regions (in target assembly coordinates) to reference coordinate ranges
// using the anchor map to map between coordinate systems
ExcludedRefRegions bed_to_ref_regions(const PathHandleGraph* graph,
                                      const vector<path_handle_t>& tgt_paths,
                                      const unordered_map<int64_t, int64_t>& ref_anchors,
                                      const BedRegions& bed_regions);

// find a series of anchors along the reference path
// anchors have this property:
// 1) they overlap other path(s)
// 2) they are not redundant (ie there are never more than two consecutive anchors)
//    that overlap the same paths
// these anchors will be the basis of the cover search
// maps reference position to anchor
unordered_map<int64_t, int64_t> find_anchors(const PathHandleGraph* graph,
                                             const path_handle_t& ref_path,
                                             const vector<path_handle_t>& tgt_paths,
                                             const unordered_set<path_handle_t>& path_set);

// search along a path to the next anchor
// the bool flag returned is true if search went backwards on path
// direction: -1 backward, 0 both, 1 forward
// unless cross_Ns, the search may not start on or pass a step it cannot use: an N in its node (an
// assembly gap) or an --error-bed interval on its path (error_regions)
// strict (a donor): the search stops at the first anchor it would reach that is not ahead of pos, or that it
// traverses the opposite way to the reference (anchor_rev: the orientation the reference traverses each
// anchor's node in), instead of passing up to `bound` anchors behind it
pair<step_handle_t, bool> find_next_anchor_on_path(const PathHandleGraph* graph,
                                                   const unordered_map<int64_t, int64_t>& anchors,
                                                   step_handle_t step,
                                                   int64_t pos,
                                                   int64_t direction,
                                                   bool cross_Ns,
                                                   int64_t bound=10000,
                                                   const ErrorRegions* error_regions=nullptr,
                                                   const unordered_map<int64_t, bool>* anchor_rev=nullptr,
                                                   bool strict=false);

// thread the anchors using the paths
// return a set of intervals that represent the patched genome
// the bool flag is true if the interval is reversed on the path
// algorithm:
// for every interval, scan along the input paths (in order of priority) until one is found that hits a
// subsequent anchor.  add the interval found and repeat. 
vector<tuple<step_handle_t, step_handle_t, bool>> thread_intervals(const PathHandleGraph* graph,
                                                                   const path_handle_t& ref_path,
                                                                   const unordered_map<int64_t, int64_t>& ref_anchors,
                                                                   const vector<path_handle_t>& tgt_paths,
                                                                   const vector<path_handle_t>& other_paths,
                                                                   const ExcludedRefRegions& excluded_regions = {},
                                                                   const ErrorRegions* error_regions = nullptr);

// smooth out the threaded intervals
vector<tuple<step_handle_t, step_handle_t, bool>> smooth_intervals(const PathHandleGraph* graph,
                                                                   const vector<tuple<step_handle_t, step_handle_t, bool>>& intervals);

// extend the intervals to the telomeres where appropriate
vector<tuple<step_handle_t, step_handle_t, bool>> extend_intervals(const PathHandleGraph* graph,
                                                                   const vector<tuple<step_handle_t, step_handle_t, bool>>& intervals,
                                                                   const vector<path_handle_t>& tgt_paths,
                                                                   const ErrorRegions* error_regions = nullptr);

// patch a missing telomere onto a terminal end by handing off to a foreign cover that has one.
// for each terminal end lacking a telomere, walk inward from the tip to the nearest node also
// visited by a foreign cover, and if that cover runs outward to a real telomere and the patched
// end would pass the -T telomere check, splice it on (replacing the target's capless tail beyond
// the shared handoff node).  a handoff replacing more than max_handoff bp of target, grafting more
// than max_subtelomere bp of donor sequence ahead of the donor's telomere or beyond the target bp it
// replaces (0: no limit), or taking off more than max_telomere_loss bp more telomere repeat than it
// brings in, is not taken.  nor is one from a donor path shorter than min_donor_fraction of the target
// contig (0: no limit): that cover is skipped.  nor is one that brings in fewer than min_graft bp of donor
// sequence (0: no limit): it would only cut the target's end back, and the end is left as it is.
vector<tuple<step_handle_t, step_handle_t, bool>> extend_to_telomeres(const PathHandleGraph* graph,
                                                                      const vector<tuple<step_handle_t, step_handle_t, bool>>& intervals,
                                                                      const unordered_map<string, vector<path_handle_t>>& sample_covers,
                                                                      const vector<string>& sample_names,
                                                                      double telo_threshold=0.8,
                                                                      int64_t max_handoff=20000,
                                                                      int64_t max_subtelomere=2000,
                                                                      int64_t max_telomere_loss=1000,
                                                                      bool verbose=false,
                                                                      bool report_failures=false,
                                                                      const ErrorRegions* error_regions=nullptr,
                                                                      // if given, the intervals a graft respects
                                                                      // instead, by the end of the donor it runs to
                                                                      const TelomereErrorRegions* telomere_regions=nullptr,
                                                                      double min_donor_fraction=0.0,
                                                                      int64_t min_graft=0);

// one row of the patch report: a candidate patch (telomere completion, gap-fill, or scaffold join),
// with its similarity metrics and the accept/reject decision.  Accumulated in g_patch_records during a
// run and printed as a TSV table to stdout by main.  chrom/hap are stamped by main; metrics default to
// -1 ("n/a", e.g. flanks for a 1-sided telomere patch, or k-mer for a mostly-N gap fill).
struct PatchRecord {
    std::string chrom;
    int64_t hap = 0;
    std::string type;            // "telomere" | "gap-fill" | "scaffold" | "passthrough" | "moved" (an --other-contigs
                                 // contig a gap fill takes in whole: target is that contig, donor the patched one)
    std::string target;          // target contig name
    int64_t target_bp = 0;
    std::string donor = ".";     // donor contig name
    int64_t donor_bp = 0;
    int64_t replaced_bp = -1;    // target bp replaced/trimmed
    double kmer = -1;            // k-mer recovery %
    double flankL = -1, flankR = -1;  // flank anchoring % on each side
    bool accepted = true;
    std::string reason;          // why rejected ("" if accepted)
    int64_t target_start = -1, target_end = -1;  // replaced region in the target contig (fwd coords; -1 = n/a)
};
extern std::vector<PatchRecord> g_patch_records;

// revert_bad_patch's reason when a contig with gaps has no patch from any donor (main reports it as a row)
static const char* const NO_DONOR_PATCH_REASON = "no patches from other assemblies were found";

// total sequence length (bp) of a path
int64_t path_bp(const PathHandleGraph* g, path_handle_t p);

// final consistency guard on a patch (after excise_bad_interior_grafts): true, with detail, if writing it
// would put sequence in twice or out of order -- two intervals of one path covering the same bp, a target
// contig used on both strands or out of its own order, or donor sequence covering a target contig that the
// patch does not use (so that contig is also written through as it is).  the contig is then reverted
bool patch_reuses_sequence(const PathHandleGraph* graph,
                           const std::vector<std::tuple<step_handle_t, step_handle_t, bool>>& intervals,
                           const std::string& target_sample,
                           const std::vector<path_handle_t>& tgt_paths,
                           const std::unordered_set<path_handle_t>& threaded_tgt_paths,
                           std::string& detail);

// record scaffold joins (patch spanning >1 target contig) as report rows; flank-guard foreign-bridged
// joins.  returns true (+ bridge_detail) if any foreign bridge is a wrong-locus misjoin, or is from a
// donor path shorter than min_donor_fraction of the target contig (0: no limit) -> revert.
bool record_scaffolds(const PathHandleGraph* graph,
                      const std::vector<std::tuple<step_handle_t, step_handle_t, bool>>& intervals,
                      const std::string& target_sample, double min_flank, int64_t flank_window,
                      std::string& bridge_detail, int64_t max_graft_pieces = 0,
                      const NoPatch* no_patch = nullptr, double min_donor_fraction = 0.0);

// a report row for every N gap of a target contig the patch uses that is still in the output and that no
// row already covers (no donor could be threaded across it), so a gap left as it is is never silent
void report_unfilled_gaps(const PathHandleGraph* graph,
                          const std::vector<std::tuple<step_handle_t, step_handle_t, bool>>& intervals,
                          const std::string& target_sample);

// print the intervals in a bed-like format
void print_intervals(const PathHandleGraph* graph,
                     const vector<tuple<step_handle_t, step_handle_t, bool>>& intervals,
                     std::ostream& out = std::cout);

// get the dna sequence of a list of intervals (ie the patched assembly for a contig)
string intervals_to_sequence(const PathHandleGraph* graph,
                             const vector<tuple<step_handle_t, step_handle_t, bool>>& intervals);

// run the patching for a single chromosome (ref_path) for a given haplotype (tgt_paths)
// returns the intervals forming the patched assembly
vector<tuple<step_handle_t, step_handle_t, bool>> greedy_patch(const PathHandleGraph* graph,
                                                               const path_handle_t& ref_path,
                                                               const vector<path_handle_t>& tgt_paths,
                                                               const vector<string>& sample_names,
                                                               const unordered_map<string, vector<path_handle_t>>& sample_covers,
                                                               const BedRegions& bed_regions = {},
                                                               bool patch_ends = false,
                                                               double telo_threshold = 0.8,
                                                               int64_t max_telomere_patch = 20000,
                                                               int64_t max_subtelomere_graft = 2000,
                                                               int64_t max_telomere_loss = 1000,
                                                               bool verbose = false,
                                                               bool report_telomere_failures = false,
                                                               unordered_set<path_handle_t>* threaded_tgt_paths = nullptr,
                                                               const ErrorRegions* error_regions = nullptr,
                                                               bool patch_gap = true,
                                                               int64_t max_graft_pieces = 0,
                                                               const NoPatch* no_patch = nullptr,
                                                               // the --error-bed intervals telomere patching respects
                                                               // (error_regions if null)
                                                               const TelomereErrorRegions* telomere_error_regions = nullptr,
                                                               // no tip or telomere graft from a donor path shorter
                                                               // than this fraction of the target contig (0: no limit)
                                                               double min_donor_fraction = 0.0,
                                                               // a donor taken up (or handed back) at an N gap on a
                                                               // chance match of at most this many bp, out of line
                                                               // with it, joins where they share a node in line
                                                               // instead (--max-chance-anchor; 0: off)
                                                               int64_t max_chance_anchor = 0,
                                                               // no telomere or tip graft that brings in fewer than
                                                               // this many bp of donor sequence, which would only cut
                                                               // the target's end back (--min-telomere-graft; 0: off)
                                                               int64_t min_telomere_graft = 0);

// partial-patch cleanup: excise repeat-region-misjoin foreign interior grafts in place (merging the
// flanking target pieces), keeping the rest of the patch.  reverts a graft on low k-mer recovery
// (content) or low flank anchoring (locus).  run before revert_bad_patch.
void excise_bad_interior_grafts(const PathHandleGraph* graph,
                                vector<tuple<step_handle_t, step_handle_t, bool>>& intervals,
                                const string& target_sample,
                                double min_recovery,
                                int64_t min_replaced,
                                double min_flank,
                                int64_t flank_window,
                                bool patch_gap,
                                std::unordered_map<path_handle_t, int64_t>& excised_nonN,
                                int64_t max_size_change = 0,
                                double min_complexity = 0.0,
                                int64_t complexity_window = 0,
                                int64_t complexity_min_bp = 10000,
                                int64_t max_graft_pieces = 0,
                                int64_t max_swap_size_change = 0,
                                int64_t min_swap_change = 0,
                                const NoPatch* no_patch = nullptr,
                                // keep a gap fill that removes a duplicate (--dedup-recovery; 0 disables), and
                                // record the target range it replaced, per contig, for revert_bad_patch
                                double min_dedup = 0.0,
                                std::unordered_map<path_handle_t, vector<pair<int64_t, int64_t>>>* dedup_ranges = nullptr,
                                // excise a graft from a donor path shorter than this fraction of the target
                                // contig (0: no limit)
                                double min_donor_fraction = 0.0,
                                // excise a graft (gap fill or swap) still joined to its donor on a chance match
                                // of at most this many bp, out of line with it (--max-chance-anchor; 0: off)
                                int64_t max_chance_anchor = 0,
                                // measure min_swap_change in windows of this many bp of the replaced sequence
                                // (--swap-change-window; 0: over the whole swap)
                                int64_t swap_change_window = 0,
                                // the target's contigs outside this graph (--other-contigs): a graft that takes one
                                // in whole is kept with a "moved" row (or not made, with --contained-contigs reject),
                                // one that puts in part of one is not made
                                const OtherContigs* other_contigs = nullptr);

// return the input intervals unmodified if it failed to find a reasonable patch
bool revert_bad_patch(const PathHandleGraph* graph,
                      const path_handle_t& ref_path,
                      const vector<path_handle_t>& tgt_paths,
                      const vector<string>& sample_names,
                      const vector<tuple<step_handle_t, step_handle_t, bool>>& in_intervals,                      
                      vector<tuple<step_handle_t, step_handle_t, bool>>& out_intervals,
                      double threshold,
                      double graft_recovery,
                      int64_t graft_min_bp,
                      double telo_threshold,
                      const std::unordered_map<path_handle_t, int64_t>& excised_nonN,
                      std::string& revert_reason,
                      // gap fills excise_bad_interior_grafts kept as duplicates removed, which the
                      // low k-mer recovery backstop leaves out
                      const std::unordered_map<path_handle_t, vector<pair<int64_t, int64_t>>>* dedup_ranges = nullptr);

// make sure all intervals have the correct orientation (and assert fail if not)
void check_intervals(const PathHandleGraph* graph,
                     const vector<tuple<step_handle_t, step_handle_t, bool>>& intervals);

// validate that intervals have telomeres at both ends and no internal telomeres
// returns true if valid, false otherwise (sets fail_reason on failure).
// an internal telomere (scaffold misjoin) always fails; require_ends additionally demands a telomere
// at both ends (-T) -- with require_ends=false (telomere patching alone) missing ends are allowed.
// if verbose is true, prints diagnostic messages
bool validate_telomeres(const PathHandleGraph* graph,
                        const vector<tuple<step_handle_t, step_handle_t, bool>>& intervals,
                        double threshold,
                        bool require_ends,
                        bool verbose,
                        string& fail_reason);

// Print the "#Contig" cap-status line for one named sequence: its length, whether each end has a
// telomere, and how many N gaps it holds.  Shared by main (one line per output record, measured on the
// sequence written to the FASTA) and telomere_report_fasta (which measures a finished FASTA), so
// telomere status is only ever decided in one place.
void print_contig_telomere_line(const std::string& name, const std::string& sequence, double threshold);

// Scan a plaintext FASTA and print a "#Contig" cap-status line per record, then return 0 (non-zero on
// a read error).  This is how a caller measures telomere completeness of a *finished* assembly -- in
// particular one that was post-processed after panpatch ran, which the in-graph measurement cannot see.
int telomere_report_fasta(const std::string& fasta_path, double threshold);
