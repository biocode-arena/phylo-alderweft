# AlderWeft 0.1.0

AlderWeft builds an unrooted binary maximum-likelihood tree on the CPU. The
standalone C++17 implementation uses OpenMP and eight-site SIMD vectors.
The build needs g++ with OpenMP support. The LG exchangeabilities and
frequencies are compiled in as numerical model parameters.

Run `treebuild/build.sh` once, then
`treebuild/run.sh alignment.fasta tree.nwk 8`. The final argument sets
the OpenMP thread count. The entry point also builds the executable on its
first invocation if needed.

## Inference

1. Read the FASTA, infer its alphabet, and use the full trimmed header as the
   taxon label. Collapse exact sequence duplicates. Keep one likelihood
   pattern for each distinct column and its multiplicity. Gaps and unknowns
   admit every state in the molecular likelihood. IUPAC and protein
   ambiguity codes admit their respective state sets.
2. Build a variance-weighted neighbor-joining tree from overlap-corrected
   distances. Packed bit planes count observations, identities and mismatches.
   For large taxon counts, merge disjoint reciprocal minima in batches. Fit
   the substitution model and gamma shape on a taxon-induced tree with up
   to 360 DNA taxa or 240 protein taxa. A second
   distance start profiles evolutionary distance using matches, within-class
   changes and between-class changes, conditional on inferred site-rate
   classes. Validated binary gap characters can also contribute to these pair
   distances. With zero observed overlap, short two-edge paths through common
   neighbors estimate a distance. The two starts compete on their likelihoods.
3. Use GTR for DNA and LG for protein. Molecular columns, including those
   in a concatenated alignment, share a substitution matrix and gamma
   shape. For protein, compare published and alignment frequencies. A
   symmetric eigendecomposition gives stochastic
   transition matrices and branch likelihood derivatives. Gamma categories
   use the conditional means between equal-probability quantiles. Start with
   four categories. Compare four and eight on the same induced tree after
   search, including a paired site-likelihood check. A bounded numerical
   optimizer fits gamma shape in [0.08, 20], overall length scale and
   DNA exchangeabilities.
   A later DNA fit uses the full taxon tree and a memory-limited sample
   of up to 1,800 patterns. It also optimizes the three independent
   equilibrium-frequency ratios. Branch lengths are in expected
   molecular substitutions per site and are bounded between 0.000001 and 8.
4. Cache directed, scaled Felsenstein partials. Compute each branch profile
   from products in the reversible eigenbasis. A safeguarded Newton search
   optimizes branch length. Damped simultaneous branch updates and batches of
   compatible topology moves undergo a whole-tree likelihood check. State
   vectors use single precision with separate scaling exponents for each
   site and rate. Likelihood sums, model fitting and eigendecomposition use
   double precision. The DNA and protein kernels run entirely on the CPU.
5. Profile both NNI alternatives, then optimize all five quartet lengths for
   plausible alternatives. Search SPR placements using Fitch sets on the
   pruned tree, sampled midpoint ancestral posteriors, and sister clades
   found in the other start. The local SPR likelihood carries the change in
   partials along the entire path and profiles the three lengths at the new
   attachment. A backbone search freezes coherent subtrees, computes pair
   distances between their likelihood profiles, and tries a new backbone
   under the original likelihood. Weak-edge perturbations provide additional
   starts near a local optimum. When the full tree fits in the search cache
   and has at least 160 distinct taxa and 64 patterns, run additional NNI
   and SPR searches on random subsets of columns. Restore all columns to
   evaluate both the resulting topology and its proposed sister clades.
   Accept a restart when it gains more than 0.10 log-likelihood units.
6. When short, nonoverlapping internal gap runs have matching endpoints and
   observed flanks, test their aggregate phylogenetic signal against row
   permutations. If the signal passes the test, include one binary character
   per selected interval under a separate two-state reversible model.
   Selection by observed gaps makes its fitted event rate descriptive of
   these markers. Exact matching gaps and fully observed intervals are
   scored. Partial overlaps and unobserved flanks are unknown. The fitted
   event scale is relative to the molecular branch lengths.
7. Bound the search cache for long alignments. Very high posterior probability
   permits a single rate category during search. For an initial reduced-site
   search, choose a stratified sample of pattern occurrences. When a long
   matrix would substantially exceed the cache budget, round posterior-mean
   rates to model categories in the initial search. Reserve some sampled sites
   for taxa with sparse observations. For full-site refinement, partition
   the tree at internal edges and stream sites to collect
   the exterior conditional likelihoods. Each region can then optimize
   branches and topology with the rest of the tree represented by profile
   tips. Repartition between passes. If boundary profiles would exceed the
   memory target, accumulate full-data derivatives and NNI likelihoods across
   site panels. Another site sample nominates long-range SPRs. Streamed
   full-alignment likelihoods and derivatives then verify these proposed grafts.
   Finish with an integrated rate-mixture check and polish when the run
   budget allows. Duplicate taxa expand into binary subtrees with
   lengths of one millionth of a substitution per site. Checkpoints replace
   the requested Newick atomically. An elapsed-time budget reserves time for
   full-site work on long alignments. The search budget is 6,500 seconds
   through 3,500 input taxa and 40,100 seconds above that size. The main
   directional cache target is at most 1.8 GB and at most approximately
   one quarter of detected memory.
   Boundary profiles and per-thread work arrays also contribute to peak RAM.

## Development measurements

The table uses the supplied mini DNA alignment, 60 taxa and 800 columns.
A local checker compared canonical unrooted bipartitions to its development
tree and checked the taxon set, binary resolution and finite branch lengths.
Normalized RF divides the split-set symmetric difference by twice the
number of nontrivial splits in a binary tree. GNU time measured wall time
and peak resident memory. The development runs
used g++ 15.3.0 on an AMD Ryzen Threadripper PRO 5975WX with eight allowed
CPUs. The table compares successive builds.

| Build | Shared splits of 57 | Normalized RF | Wall seconds | Peak KiB |
|---|---:|---:|---:|---:|
| Distance start | 39 | 0.315789 | <0.01 | 7,372 |
| NNI, initial GTR settings and fixed gamma shape | 54 | 0.052632 | 0.02 | 16,096 |
| NNI after model fitting | 51 | 0.105263 | 0.04 | 16,304 |
| Two starts, SPR, backbone and placement search | 51 | 0.105263 | 0.13 | 46,960 |
| Full-search build before column restarts, five-run median | 51 | 0.105263 | 0.17 | 41,440 |
| Submitted build, five-run median | 51 | 0.105263 | 0.15 | 28,672 |

The fitted model increased the molecular log likelihood on mini while three
fewer internal splits matched the truth. The submitted build fits its
parameters separately on each alignment. The final mini log likelihood
was -39416.12777 with gamma shape 0.62515. Five eight-thread release runs
produced byte-identical Newick files and each timed at 0.15 s to the
displayed precision. The one-thread run took 0.83 s and 20,820 KiB.
The six missed splits had a median true branch length of 0.03651, compared
with 0.10138 for the 51 recovered splits. On branches shared with the truth,
including tip branches, the mean absolute length error fell from 0.10988
for the distance start to 0.03779 for the submitted tree.
With topology held fixed and GTR parameters and lengths alternately
refitted, the submitted topology scored -39416.10, the initial fixed-model
NNI topology scored -39416.71, and the development truth scored
-39420.14. Thus RF and the fitted likelihood rank these topologies
differently on the observed sites.
The official scorer and competing executables were unavailable
in the development environment. Comparative speed and RF on hidden data
remain for the harness to measure.

Across the four disjoint 200-column slices of mini, the submitted search
recovered 41, 42, 36 and 40 splits. A fixed-setting NNI-only comparison
recovered 39, 35, 33 and 39. For the two 400-column halves the submitted
counts were 43 and 47, and the fixed-setting counts were 44 and 43.
All comparisons are against the same 57 reference splits. Shuffling the
FASTA row order on the unmodified alignment yielded the same topology.

Seven masks of the 60-taxon alignment tested sparse overlap. Individual
taxa had data in one locus and a subset of taxa had data in all loci. With
two alternating groups and seven taxa shared between loci, the fitted
tree recovered 18 splits. Under a full GTR and branch refit this topology scored -23921.47
and the reference topology scored -23944.48. Across the seven masks, the
two-start algorithm recovered 198 of 399 reference splits. A trial using
four-point distance completion recovered 202, and a trial adding a
coverage-ordered weighted least-squares starting tree recovered 196. On a
1,000-taxon four-locus projection, these variants changed the final
log likelihood by -19.41 and 0.00 respectively. The mask retained all
four loci with probability 0.10, two loci with probability 0.25 and
one locus otherwise, independently for each taxon. The submission retains
the two distance starts. Column-jackknife restarts gained 4.75 units on
that projection, from -306941.49 to -306936.74. The trial took 41.72 s
versus 31.37 s for the original search. On the small masks and slices,
all restart gains were below 0.10 units.

For kernel checks, local edge, optimized NNI and optimized SPR scores agreed
with a fresh full-tree calculation to within 0.00005 log-likelihood units,
including a codon translation of mini that exercises LG. Region likelihoods
with exterior profiles agreed with the global likelihood to within 0.00003.
The translated data are a code-path check and have a different evolutionary
process from a protein simulation. The final translation recovered 39 of 57
splits. Masking triplets according to observed variants in the DNA alignment
produced 33 retained gap markers and 52 recovered splits. A separate
Poisson-uniformization matrix exponential and scalar double-precision
pruning calculation exercised eight-category DNA, eight-category LG and
the mixed indel case. The largest
absolute matrix-entry error was 3.0e-8. The absolute differences in the
tested alignment log likelihoods were below 0.00003. AddressSanitizer and
UndefinedBehaviorSanitizer completed the mini, translated and masked checks.
Both sanitizers also completed the submitted column-restart path on
220-taxon DNA and protein projections at four threads. Both outputs had
437 finite branches and all 220 labels.

The development load tests resampled supplied columns with replacement.
Each successive block of 60 rows received a separate column draw from the
same Python random generator, seeded with 59033. Masked runs independently
replaced 37-site blocks in each row with gaps at the stated probability.
A 1,000-row, 800-column DNA run took 11.89 s with 198,104 KiB peak RAM. A 10,000-row,
300-column DNA run took 35.23 s with 803,684 KiB peak RAM. A 600-row,
3,800-column translated-protein projection with 70 percent block masking
took 174.09 s with 1,822,272 KiB peak RAM. These timings describe intermediate
builds. A source-only copy of an intermediate build also finished a 1,250-row,
41,000-column protein projection with 80 percent block masking in 1,322.45 s
and 3,852,324 KiB. All 1,250 tips and 2,497 finite branch lengths were verified.
The projections have no reference topology for RF evaluation.

The build before column restarts took 19.88 s on the 1,000-taxon DNA
projection and 48.83 s on the 10,000-taxon DNA projection. On the
10,000-taxon, 320-column protein projection with 35 percent block masking
it took 194.49 s with 1,296,400 KiB peak RAM. On the same 1,250-by-41,000
masked protein projection, it took 1,704.63 s and 3,820,060 KiB. It accepted six
long-range SPR moves in the full-site check and finished with integrated
log likelihood -22,920,545.43. The intermediate build scored
-22,924,571.78. The longer search thus gained 4,026.35 log-likelihood units
in an additional 382.18 s. The final tree contained all 1,250 labels and
2,497 finite branches.

The submitted source was built in a fresh directory with a space in its
path and invoked from a separate working directory. On the 1,000-taxon
and 10,000-taxon DNA projections it gained 6.10 and 21.30 integrated
log-likelihood units respectively over the preceding build. The
10,000-taxon protein result gained 253.36 units, and the four-locus DNA
result gained 5.61 units. All load-test trees had exactly the input labels.
The 41,000-column release run reproduced the preceding full-search tree
byte for byte and scored -22,920,545.43 under the fully integrated mixture.
In a second fresh copy, invoking the entry point directly built the
executable and recovered the same 51 mini splits at two threads.

| Release load test | Wall seconds | Peak KiB | Verified finite branches |
|---|---:|---:|---:|
| 1,000 taxa × 800 DNA columns | 37.34 | 406,100 | 1,997 |
| 10,000 taxa × 300 DNA columns | 58.87 | 809,020 | 19,997 |
| 10,000 taxa × 320 protein columns, 35% masking | 307.99 | 1,296,560 | 19,997 |
| 1,000 taxa × 800 DNA columns, four-locus mask | 42.66 | 225,616 | 1,997 |
| 1,250 taxa × 41,000 protein columns, 80% masking | 1,777.49 | 3,821,912 | 2,497 |

## Commands

Commands were issued in the writable work directory. Development-only checkers,
derived alignments, logs and self-score trees were kept there.

```sh
g++ --version | head -1
rg -m 1 'model name' /proc/cpuinfo
rg 'Cpus_allowed_list' /proc/self/status
chmod +x treebuild/run.sh treebuild/build.sh
./treebuild/build.sh
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta start.nwk 8
python3 check.py ../dev/mini/true.nwk start.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta nni.nwk 8 >nni.log 2>&1
python3 check.py ../dev/mini/true.nwk nni.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta fit.nwk 8 >fit.log 2>&1
python3 check.py ../dev/mini/true.nwk fit.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta spr.nwk 8 >spr.log 2>&1
python3 check.py ../dev/mini/true.nwk spr.nwk
python3 translate.py
g++ -std=c++17 -O3 -march=native -fopenmp kernels.cpp -o kernels
./kernels
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh mini-aa.fasta translated.nwk 8 >translated.log 2>&1
python3 check.py ../dev/mini/true.nwk translated.nwk
g++ -std=c++17 -O3 -march=native -fopenmp regioncheck.cpp -o regioncheck
./regioncheck
python3 check.py ../dev/mini/true.nwk region4.nwk region20.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta multistart.nwk 8 >multistart.log 2>&1
python3 check.py ../dev/mini/true.nwk multistart.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta rates.nwk 8 >rates.log 2>&1
python3 check.py ../dev/mini/true.nwk rates.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta backbone.nwk 8 >backbone.log 2>&1
python3 check.py ../dev/mini/true.nwk backbone.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta placement.nwk 8 >placement.log 2>&1
python3 check.py ../dev/mini/true.nwk placement.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh ../dev/mini/msa.fasta polish.nwk 8 >polish.log 2>&1
python3 check.py ../dev/mini/true.nwk polish.nwk
python3 variants.py
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh mini-gaps.fa indels.nwk 8 >indels.log 2>&1
python3 check.py ../dev/mini/true.nwk indels.nwk
./treebuild/run.sh ambiguity.fa ambiguous.nwk 8 >ambiguous.log 2>&1
python3 check.py ../dev/mini/true.nwk ambiguous.nwk
./treebuild/run.sh names.fa quoted.nwk 2 >quoted.log 2>&1
python3 loadcase.py ../dev/mini/msa.fasta 1000 800 0 dna-load.fa
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh dna-load.fa dna-load.nwk 8 >dna-load.log 2>&1
python3 loadcase.py mini-aa.fasta 600 3800 0.70 aa-load.fa
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh aa-load.fa aa-load.nwk 8 >aa-load.log 2>&1
python3 loadcase.py ../dev/mini/msa.fasta 10000 300 0 dna-large.fa
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./treebuild/run.sh dna-large.fa dna-large.nwk 8 >dna-large.log 2>&1
```

The editable development builds were recompiled with `./treebuild/build.sh`
between changes. In the submission build, compilation takes place inside
the copied tool directory and a successful compile installs the executable
by renaming its temporary file.

```sh
target="./.alderweft-build.$$"
g++ -std=c++17 -O3 -march=native -fopenmp -ffp-contract=fast -DNDEBUG main.cpp -o "$target"
mv -f "$target" alderweft
```

Additional development checks used these commands.

```sh
g++ -std=c++17 -O3 -march=native -fopenmp timing.cpp -o timing-before
./timing-before >timing-before.log
g++ -std=c++17 -O3 -march=native -fopenmp timing.cpp -o timing-after
./timing-after >timing-after.log
nice -n 19 ./treebuild/run.sh ../dev/mini/msa.fasta joint.nwk 1 >joint.log 2>&1
python3 check.py ../dev/mini/true.nwk joint.nwk
nice -n 19 g++ -std=c++17 -O2 -march=native -fopenmp oracle.cpp -o oracle
nice -n 19 ./oracle
nice -n 19 g++ -std=c++17 -O2 -march=native -fopenmp deepchecks.cpp -o deepchecks
nice -n 19 ./deepchecks
nice -n 19 g++ -std=c++17 -O1 -g0 -march=native -fopenmp -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer treebuild/main.cpp -o alder-check
ASAN_OPTIONS=detect_leaks=0 nice -n 19 ./alder-check ../dev/mini/msa.fasta sanitize-dna.nwk 1 >sanitize-dna.log 2>&1
ASAN_OPTIONS=detect_leaks=0 nice -n 19 ./alder-check mini-aa.fasta sanitize-aa.nwk 1 >sanitize-aa.log 2>&1
ASAN_OPTIONS=detect_leaks=0 nice -n 19 ./alder-check mini-gaps.fa sanitize-gap.nwk 1 >sanitize-gap.log 2>&1
python3 check.py ../dev/mini/true.nwk sanitize-dna.nwk sanitize-aa.nwk sanitize-gap.nwk
mkdir -p stress-copy
cp treebuild/*.hpp treebuild/main.cpp treebuild/*.sh treebuild/tool.json treebuild/NOTES.md stress-copy/
./stress-copy/build.sh
python3 loadcase.py mini-aa.fasta 1250 41000 0.80 aa-super.fa
/usr/bin/time -f 'wall=%e peak_KiB=%M' timeout 5300 ./stress-copy/run.sh aa-super.fa aa-super.nwk 8 >aa-super.log 2>&1
python3 validate.py aa-super.fa aa-super.nwk
mkdir -p 'clean check/treebuild' 'clean check/results'
cp -a treebuild/. 'clean check/treebuild/'
cd 'clean check/results'
nice -n 19 ../treebuild/build.sh
nice -n 19 ../treebuild/run.sh ../../../dev/mini/msa.fasta 'clean mini.nwk' 1 >clean.log 2>&1
python3 ../../check.py ../../../dev/mini/true.nwk 'clean mini.nwk'
cd ../..
for repeat in 1 2 3 4 5; do
    /usr/bin/time -f 'wall=%e peak_KiB=%M' './clean check/treebuild/run.sh' ../dev/mini/msa.fasta "final-mini-$repeat.nwk" 8 >"final-mini-$repeat.log" 2>&1 || exit 1
done
/usr/bin/time -f 'wall=%e peak_KiB=%M' './clean check/treebuild/run.sh' ../dev/mini/msa.fasta final-single.nwk 1 >final-single.log 2>&1
python3 check.py ../dev/mini/true.nwk final-mini-?.nwk final-single.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' './clean check/treebuild/run.sh' mini-aa.fasta final-aa.nwk 8 >final-aa.log 2>&1
/usr/bin/time -f 'wall=%e peak_KiB=%M' './clean check/treebuild/run.sh' mini-gaps.fa final-gap.nwk 8 >final-gap.log 2>&1
python3 check.py ../dev/mini/true.nwk final-aa.nwk final-gap.nwk
for num in 1 2 3 4; do
    './clean check/treebuild/run.sh' "unique$num.fa" "unique$num.nwk" 2 >"unique$num.log" 2>&1 && python3 validate.py "unique$num.fa" "unique$num.nwk" || exit 1
done
/usr/bin/time -f 'wall=%e peak_KiB=%M' './clean check/treebuild/run.sh' dna-load.fa final-dna-load.nwk 8 >final-dna-load.log 2>&1
python3 validate.py dna-load.fa final-dna-load.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' './clean check/treebuild/run.sh' dna-large.fa final-dna-large.nwk 8 >final-dna-large.log 2>&1
python3 validate.py dna-large.fa final-dna-large.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' timeout 4500 './clean check/treebuild/run.sh' aa-super.fa final-aa-super.nwk 8 >final-aa-super.log 2>&1
python3 validate.py aa-super.fa final-aa-super.nwk
python3 slices.py
python3 edgecheck.py ../dev/mini/msa.fasta ../dev/mini/true.nwk start.nwk nni.nwk final-mini-1.nwk
g++ -std=c++17 -O3 -march=native -fopenmp fixed.cpp -o fixed
for i in 0 1 2 3 4 5; do
    ./fixed "slice-$i.fa" "fixed-$i.nwk"
    './clean check/treebuild/run.sh' "slice-$i.fa" "ml-$i.nwk" 8 >"ml-$i.log" 2>&1
done
python3 check.py ../dev/mini/true.nwk fixed-?.nwk.start fixed-?.nwk ml-?.nwk
'./clean check/treebuild/run.sh' mini-reordered.fa reordered.nwk 8 >reordered.log 2>&1
python3 check.py final-mini-1.nwk reordered.nwk
'./clean check/treebuild/run.sh' mini-overlap.fa overlap.nwk 8 >overlap.log 2>&1
python3 check.py ../dev/mini/true.nwk overlap.nwk
g++ -std=c++17 -O3 -march=native -fopenmp refit.cpp -o refit
./refit ../dev/mini/msa.fasta true.nwk.edges start.nwk.edges nni.nwk.edges final-mini-1.nwk.edges
python3 loadcase.py mini-aa.fasta 10000 320 0.35 aa-large.fa
/usr/bin/time -f 'wall=%e peak_KiB=%M' timeout 2400 './clean check/treebuild/run.sh' aa-large.fa final-aa-large.nwk 8 >final-aa-large.log 2>&1
python3 validate.py aa-large.fa final-aa-large.nwk
```

The missing-overlap and column-resampling experiments used separate
copies of the source in the work directory.

```sh
python3 blockmasks.py
./overlap-study/build.sh
python3 edgecheck.py mini-overlap.fa ../dev/mini/true.nwk overlap.nwk
./refit mini-overlap.fa true.nwk.edges overlap.nwk.edges
for f in mini-overlap block-0 block-1 block-2 block-3 block-4 block-5; do
    './clean check/treebuild/run.sh' "$f.fa" "old-$f.nwk" 8 >"old-$f.log" 2>&1
    ./overlap-study/run.sh "$f.fa" "quart-$f.nwk" 8 >"quart-$f.log" 2>&1
done
python3 check.py ../dev/mini/true.nwk old-mini-overlap.nwk quart-mini-overlap.nwk old-block-?.nwk quart-block-?.nwk
./coverage-study/build.sh
for f in mini-overlap block-0 block-1 block-2 block-3 block-4 block-5; do
    ./coverage-study/run.sh "$f.fa" "cover-$f.nwk" 8 >"cover-$f.log" 2>&1
done
python3 check.py ../dev/mini/true.nwk cover-mini-overlap.nwk cover-block-?.nwk
python3 largeblocks.py dna-load.fa dna-blocks.fa 4
/usr/bin/time -f 'wall=%e peak_KiB=%M' './clean check/treebuild/run.sh' dna-blocks.fa orig-dna-blocks.nwk 8 >orig-dna-blocks.log 2>&1
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./overlap-study/run.sh dna-blocks.fa quart-dna-blocks.nwk 8 >quart-dna-blocks.log 2>&1
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./coverage-study/run.sh dna-blocks.fa cover-dna-blocks.nwk 8 >cover-dna-blocks.log 2>&1
python3 validate.py dna-blocks.fa orig-dna-blocks.nwk
python3 validate.py dna-blocks.fa quart-dna-blocks.nwk
python3 validate.py dna-blocks.fa cover-dna-blocks.nwk
./ratchet-study/build.sh
for f in mini-overlap block-0 block-1 block-2 block-3 block-4 block-5 slice-0 slice-1 slice-2 slice-3 slice-4 slice-5; do
    ./ratchet-study/run.sh "$f.fa" "jack-$f.nwk" 8 >"jack-$f.log" 2>&1
done
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./ratchet-study/run.sh ../dev/mini/msa.fasta jack-mini.nwk 8 >jack-mini.log 2>&1
python3 check.py ../dev/mini/true.nwk jack-mini.nwk jack-mini-overlap.nwk jack-block-?.nwk jack-slice-?.nwk
/usr/bin/time -f 'wall=%e peak_KiB=%M' ./ratchet-study/run.sh dna-blocks.fa jack-dna-blocks.nwk 8 >jack-dna-blocks.log 2>&1
python3 validate.py dna-blocks.fa jack-dna-blocks.nwk
cp ratchet-study/driver.hpp treebuild/driver.hpp
mkdir -p 'release check/treebuild' 'release check/results'
cp -a treebuild/. 'release check/treebuild/'
cd 'release check/results'
../treebuild/build.sh
for repeat in 1 2 3 4 5; do
    /usr/bin/time -f 'wall=%e peak_KiB=%M' ../treebuild/run.sh ../../../dev/mini/msa.fasta "mini-$repeat.nwk" 8 >"mini-$repeat.log" 2>&1
done
/usr/bin/time -f 'wall=%e peak_KiB=%M' ../treebuild/run.sh ../../../dev/mini/msa.fasta single.nwk 1 >single.log 2>&1
python3 ../../check.py ../../../dev/mini/true.nwk mini-?.nwk single.nwk
for dataset in dna-load dna-large aa-large dna-blocks; do
    /usr/bin/time -f 'wall=%e peak_KiB=%M' ../treebuild/run.sh "../../$dataset.fa" "$dataset.nwk" 8 >"$dataset.log" 2>&1
    python3 ../../validate.py "../../$dataset.fa" "$dataset.nwk"
done
/usr/bin/time -f 'wall=%e peak_KiB=%M' timeout 2750 ../treebuild/run.sh ../../aa-super.fa aa-super.nwk 8 >aa-super.log 2>&1
python3 ../../validate.py ../../aa-super.fa aa-super.nwk
```

The final sanitizer inputs used the first 220 rows and 160 columns of the
named development projections. These checks ran from the work directory.

```sh
sha256sum 'release check/results/aa-super.nwk' final-aa-super.nwk
python3 - <<'PY'
from pathlib import Path
for source, dest in [('dna-load.fa','san-many-dna.fa'),('aa-large.fa','san-many-aa.fa')]:
    rows=Path(source).read_text().splitlines()
    data=[]
    for i in range(0,440,2):
        data.extend([rows[i],rows[i+1][:160]])
    Path(dest).write_text('\n'.join(data)+'\n')
PY
g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only treebuild/main.cpp
g++ -std=c++17 -O1 -g0 -march=native -fopenmp -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer treebuild/main.cpp -o release-sanitized
ASAN_OPTIONS=detect_leaks=0 timeout 120 ./release-sanitized san-many-dna.fa san-release-dna.nwk 4 >san-release-dna.log 2>&1
python3 validate.py san-many-dna.fa san-release-dna.nwk
ASAN_OPTIONS=detect_leaks=0 timeout 160 ./release-sanitized san-many-aa.fa san-release-aa.nwk 4 >san-release-aa.log 2>&1
python3 validate.py san-many-aa.fa san-release-aa.nwk
```

The following direct-invocation and final accuracy checks each started in
the work directory.

```sh
mkdir -p 'fallback check/treebuild' 'fallback check/results'
cp -a treebuild/. 'fallback check/treebuild/'
cd 'fallback check/results'
../treebuild/run.sh ../../../dev/mini/msa.fasta 'first run.nwk' 2 >first.log 2>&1
python3 ../../check.py ../../../dev/mini/true.nwk 'first run.nwk'
```

```sh
cd 'release check/results'
for i in 0 1 2 3 4 5; do
    ../treebuild/run.sh "../../slice-$i.fa" "slice-$i.nwk" 8 >"slice-$i.log" 2>&1
done
../treebuild/run.sh ../../mini-aa.fasta translated.nwk 8 >translated.log 2>&1
../treebuild/run.sh ../../mini-gaps.fa masked.nwk 8 >masked.log 2>&1
../treebuild/run.sh ../../mini-reordered.fa reordered.nwk 8 >reordered.log 2>&1
python3 ../../check.py ../../../dev/mini/true.nwk slice-?.nwk translated.nwk masked.nwk
python3 ../../check.py mini-1.nwk reordered.nwk
```

The following Python retrieval supplied the numerical LG table during
development. The compiled header is part of the submission.

```sh
python3 - <<'PYLG'
from urllib.request import urlopen
from pathlib import Path
data=urlopen('https://giphy.pasteur.fr/empirical-models-of-amino-acid-substitution/LG.dat',timeout=15).read().decode()
rows=[l.split() for l in data.splitlines() if l.strip()]
assert len(rows)==20 and all(len(r)==i+1 for i,r in enumerate(rows))
text='// LG08 empirical parameters, in ARNDCQEGHILKMFPSTWYV order.\nconstexpr double lg_exchange[] = {\n'+''.join('    '+', '.join(r)+',\n' for r in rows[:-1])+'};\nconstexpr double lg_freq[] = {\n    '+', '.join(rows[-1])+'\n};\n'
Path('treebuild/lg.hpp').write_text(text)
PYLG
```

## Research references

- Felsenstein's conditional likelihood recurrence. [Felsenstein 1981](https://doi.org/10.1007/BF01734359)
- Conditional-mean discrete gamma rates. [Yang 1994](https://doi.org/10.1007/BF00160154)
- Variance-weighted neighbor joining. [Gascuel 1997](https://doi.org/10.1093/oxfordjournals.molbev.a025808)
- Protein substitution parameters. [Le and Gascuel 2008](https://doi.org/10.1093/molbev/msn067) and [published numerical LG table](https://giphy.pasteur.fr/empirical-models-of-amino-acid-substitution/LG.dat)
- Parsimony state sets. [Fitch 1971](https://doi.org/10.1093/sysbio/20.4.406)
- Likelihood hill climbing, SPR screening and stochastic tree search. [Guindon and Gascuel 2003](https://doi.org/10.1080/10635150390235520), [Hordijk and Gascuel 2005](https://doi.org/10.1093/bioinformatics/bti713) and [Nguyen et al. 2015](https://doi.org/10.1093/molbev/msu300)
- Coding indel endpoints. [Simmons and Ochoterena 2000](https://doi.org/10.1093/sysbio/49.2.369)
- Topology search with perturbed site weights. [Vos 2003](https://doi.org/10.1080/10635150390196993)
