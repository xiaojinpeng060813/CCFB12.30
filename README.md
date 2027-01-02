# Independent filters in edgewise butterfly counting

Compact replication package 10.2. Data tables retain the frozen version 10 measurements. Use the exact commit when citing this package. No DOI has been assigned by this package. The repository's default branch has a different snapshot.

## Run without any original datasets

Use a fresh checkout on 64-bit Linux with Bash, GNU coreutils and CPython 3.12. Install the Python packages once. Leave assertions enabled. Source files and supplied CSV files must keep their original line endings.

    python3 -m pip install -r requirements.txt
    bash check.sh

The test checks file integrity, exact synthetic instances, both stages of the seven-row rank calculation, the small pinning examples, all 4,096 labelled 4 by 3 graphs with all 128 filter pairs, alternative tie orders in the public eleven-edge example and rational ranks from a stored Gram matrix. It recalculates medians from the aggregate table. Gram data are inputs to the offline check. Rebuilding the entire large-matrix elimination and reproducing wall times are outside the scope of this compact snapshot.

## Exact record outputs

Run python3 code/ownership.py with no third-party modules. For each rectangle the code chooses its row pair or its column pair as owner. A record collects rectangles with the same owning pair. It constructs the ordinary and the record-specific response rows directly on two-vertex probes. It checks that the latter span exactly the aggregate rows plus unit vectors for pairs that own rectangles on the measured side. This is an additional output requirement, not a claim about the implementation of an external index.

For 512 labelled 3 by 3 graphs the script enumerates all 1,650 graph/assignment combinations including empty graphs. It checks the sum optimum by a separate cover calculation. For the complete 4 by 4 example it tests all 70 shore interleavings, fixing within-shore order by symmetry. Each result tuple gives aggregate left and right widths, separated left and right widths and the number of nonempty records. The seven-row example has row masks 3, 5, 6, 7, 7, 7, 7. See results/ownership.txt. The public example in theory/index_check.py and code/ties.py is from Chinese patent application publication CN119988459A, paragraphs 0044–0055 and 0091. The mathematical controls and extensions here were written independently.

## Optional data-dependent checks

Read metadata/SOURCES.md and metadata/sources.csv before obtaining data. Respect provider permissions and retain all required acknowledgments. No original incidence lists or rating files are distributed. Use a private workspace for intermediate files. The scripts below expect existing archives.

    bash run_fit.sh /path/to/lp_fit1d.tar.gz
    bash inputs.sh /path/to/authorized-cache

The first command checks the SHA-256 of the LPnetlib fit1d input before rebuilding local witnesses and verifying the budget transition with independent enumeration. See experiment/give/raw. The budget result is conditioned on the global rational rank recorded for fit-Y. The second command requires a C++17 compiler, the 19 selected archives with filenames specified in code/tables/transforms.csv, and sufficient RAM and temporary space. It checks normalized matrix hashes, two common-neighbor enumerations and two event projections. Do not publish the generated data directories. No online download is attempted by these commands. The folder reviewer contains two computational modules used by the checks. It contains no review correspondence.

## Interpreting the tables

Each row in analysis/updated.csv is one graph and one side. X and Y orientations share the same input. Qstar is the best initial fixed-name width. R is the exact unrestricted rational width. Lmin and Lmax are final widths associated with the smallest and largest minimizing projections, respectively. A larger projection can leave a smaller final width. Fstar is the least initial cost permitting exact repair. W and Wplus report sampled plans. Blank exact-price cells indicate unestablished optima. On the rows with Qstar greater than R, code/metrics.py compares (Qstar minus Lmax) divided by the gap or by Qstar. The two denominators answer different questions.

No blanket licence is granted. Third-party terms remain in force. This package is a versioned subset of the research materials.
