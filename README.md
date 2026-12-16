# RNG Screen

A deterministic filter for numerical source data. Find seeded random sequences, reconstruct transformations, and send reproducible leads to a reviewer. No LLM, API key or account is required. A match alone says nothing about whether the use was appropriate.

## Discover, download and screen

Use Python 3.10+ in a virtual environment. From the repository root run

    python -m pip install -r requirements.txt
    python ingest.py --limit 10

By default the pipeline searches Europe PMC for recent open-access Nature Communications articles with supplementary files. Specify a different Europe PMC query or bypass discovery with one or more direct PMC IDs.

    python ingest.py --query 'JOURNAL:"Nat Commun" AND FIRST_PDATE:[2024-08-01 TO 2024-08-15]' --limit 50
    python ingest.py --query 'DOI:"10.1038/s41467-024-50072-y"' --limit 1
    python ingest.py --pmcid PMC11315930

Search uses cursor pagination and skips records without a usable PMC ID. Direct IDs bypass the search limit. The downloader selects the highest numbered version from the PMC open-data bucket and packs supported spreadsheets, delimited tables and ZIP files into a local archive. On listing or transfer failure it attempts the Europe PMC supplementary archive. There are up to three attempts per request for transient failures. Limits include 100 selected objects and 128 MiB per paper for the primary route. Huge or inaccessible supplements may be skipped or fail. External repositories, PDFs and figures are outside coverage.

Open the timestamped directory printed at completion, under runs/reports by default.

- **review.json** ranks papers by matched cell count and includes reconstruction details, hashes and source locations. Send just this file to a reviewer after checking for sensitive information.
- **manifest.json** records the query, downloads, coverage and errors. Check complete, status and scanned. An empty queue with no supported files gives no evidence about the underlying paper.
- `PMC*/audit.json` records skipped members, short runs and suppressed matches for each processed paper.

The command exits nonzero on discovery, transfer or parsing errors and retains successful results. Reruns validate cached archives against local SHA-256 records, then rescan. Use --refresh to check for updated supplements or --root to separate collections. Repeating a query revisits the newest matching window. For backfills choose explicit date ranges and a sufficiently high limit. Avoid concurrent writers sharing the same root. Downloaded data and run reports under runs/ are ignored by Git. Keep custom roots outside the repository. No recurring job is enabled automatically.

Service references include the [Europe PMC REST API](https://europepmc.org/RestfulWebService) and [PMC open data](https://registry.opendata.aws/pmc-oa/).


## Screen local files

Use Python 3.10+ in a virtual environment. From the extracted folder run

    python -m pip install -r requirements.txt
    python screen.py /path/to/source_data --out results

Use a dedicated output directory. Each invocation replaces review.json and audit.json. A nonzero exit code signals errors. Inspect the audit even on success for unsupported inputs. For an automated batch, schedule the same command after an upstream download completes. Each run scans the entire supplied collection. Only pass review.json to reviewers.

Try the included synthetic demonstration and tests with

    python demo.py
    python screen.py demo_inputs --out results
    python -m unittest -v

The example directory contains output from that demonstration. The two review files are shared.csv (51,200 cells from 6,400 distinct draws) and clipped.csv (3,120 cells). controls.csv contains 1,000 off-bank series including random walks, rounded values and nonlinear transforms plus one deceptive 24-value prefix. The other two files test suppression. All examples are reconstructed from formulas or artificial controls. The example metrics describe synthetic tests only. Tests ran with NumPy 2.3.5, SciPy 1.17.0 and openpyxl 3.1.5.

## Decision rule

1. Read contiguous finite numeric column runs from CSV and TSV (UTF-8), XLSX cached values and one level of ZIP. Skip runs under 12 cells. File and expanded archive limits are 128 MiB each. Nested ZIPs are skipped. Use a resource-limited environment for untrusted files. The parser is not a security sandbox.
2. Generate normal and uniform streams from NumPy RandomState, NumPy PCG64 and R's default MT19937 initialization with inversion for normals. The default seed list includes 0 through 100 and selected common seeds. See audit.json for the exact list. Search draw offsets 0 through 1,024 inclusive. To change the bank, try --seeds 42,123,2025 --offset 4096. Index memory grows with seeds times offsets. Use smaller seed batches for wider searches.
3. Query the nearest normalized stream segment of either sign within Euclidean distance 0.115. Long runs use 12-cell anchors at starts 0, 1, every 32 cells and the last possible 48-cell window. Only one neighbor per sign is checked. Fit shift and scale on 24 values, using minimax regression and simple decimal coefficients for rounded observations. Infer repeated clipping bounds from training or a separate tail after the validation block.
4. Require the next 24 values to agree within tolerance, with at least 12 distinct values and 16 unclipped predictions. At least 65% of validation and 75% of the combined first 48 must also agree after rounding. Extend to the first tolerance failure. Tolerance is the largest of 0.82 rounding steps, 1e-11 and 1e-10 times absolute fitted scale. A separate exact half-unit grid check uses legacy seed 5489 and offsets through 4096, independent of bank options.
5. For 12–47 cells, use an 8-cell anchor at the beginning, fit at most 14 cells and reserve at least four. Apply the same tolerance and rounding thresholds across the appropriate blocks. Require three columns on one sheet with the same seed and engine and pairwise disjoint draw spans totaling at least 36 draws. A greedy longest-first selection establishes corroboration. Other matching columns in the confirmed group may reuse those draws.
6. Suppress common simulation labels in paths, sheet names and the last text cell above the run in its column. This heuristic can miss disclosures and suppress legitimate leads. Deduplicate identical file bytes within a batch by filename disclosure status. The audit records skipped entries, duplicate hashes, errors and suppression counts.

## Review and replay

Review entries are ordered by matched cell count, which measures extent only. Use the SHA-256 of the actual input or uncompressed ZIP member to check provenance. Cells are one-based spreadsheet addresses. Offsets are zero-based draws. For an affine hit h, generate its predictions in Python alongside screen.py with

    from screen import streams
    import numpy as np
    end = h['offset'] + h['n']
    z = dict(streams(h['seed'], end))[h['engine']][h['offset']:]
    p = h['intercept'] + h['scale'] * z
    if h['lower'] is not None: p = np.maximum(p, h['lower'])
    if h['upper'] is not None: p = np.minimum(p, h['upper'])
    if h['step']: p = p.round(int(round(-np.log10(h['step']))))

For grid hits check the distance of observed minus z to the nearest multiple of 0.5. The exact count uses rounded predictions with floating-point tolerance, while n includes near matches. max_error measures unrounded residuals or grid distances. Review the fraction exact/n and confirm the complete range independently. Report files omit raw cell arrays but may reveal filenames, sheet names and recoverable data through fitted parameters. Treat them as sensitive.

## Interpretation and blind spots

The queue identifies evidence of a seeded sequence. Check whether simulation, imputation, anonymization, jitter, randomization or a plotting artifact explains it. Compare with the article's claims and original data before drawing conclusions. Reused draws do not constitute independent evidence. Repeated searches and correlated windows mean the validation gate is a heuristic. No calibrated p-value, real-world precision or misconduct probability is claimed.

The scanner can miss unknown generators, seeds, offsets, horizontal series, reordered or missing values, heavy clipping, nonlinear trends such as exponential loss curves, and conditional binning such as filtered survival times. A clean scan cannot establish authenticity. Before scaling, evaluate on a blinded corpus of genuine measurements, disclosed simulations and independently verified seeded examples, keeping entire papers together. Track file errors, queue yield, precision and recall at the paper level.
