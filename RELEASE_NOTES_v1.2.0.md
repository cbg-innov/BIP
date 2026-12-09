BIP 1.2.0 makes consensus calling, indel correction and chimera removal more accurate, and makes runs easier to reproduce.

**Docker image:** `ghcr.io/cbg-innov/bip:1.2.0` (also `latest`), linux/amd64 and linux/arm64. It bundles **BOLDistilled_COI_Oct2026**.
**Galaxy:** `bip` 1.2.0 on the main Galaxy Tool Shed (owner `cbg-innov`).

## ⚠️ Before you upgrade

1. **Min / Max amplicon length now means the trimmed amplicon.**
   - These values now apply to each sample's reads *after* primers and UMIs are trimmed off, e.g. 640 / 670
     for a 658 bp COI-5P barcode.
   - Values set for whole reads under 1.1.0 (e.g. 700–900) would now remove every read. Update them in the
     `Dictionary Update` tab; a row there replaces the one saved in `dictionary_BIP.tsv`.
   - Whole reads get their own loose check, set with the new flags `--min_read_and_primer_length` /
     `--max_read_and_primer_length` (default 100 / 1000 bp).
2. **`BIN` on its own is no longer a BIN assignment.**
   - BIN matching now reports every COI OTU's nearest BOLD record.
   - Use the new `BIN_Match` column: `BIN_MATCH` means the identity reaches the BIN assign threshold,
     `NO_MATCH` means it doesn't.
3. **New reference library only after a volume reset.** With `docker compose`, the references live in the
   `bip_reflib` volume, which keeps whatever your first BIP image put there. To get BOLDistilled Oct2026,
   run this once after pulling 1.2.0:
   ```bash
   docker volume rm bip_reflib
   ```
   The next run rebuilds the BIN index, which takes a while. Copy any custom reference files back in.
4. **Expect more `N`s in consensus sequences.** Positions where reads genuinely disagree now become `N`
   instead of taking the majority base (see the consensus fix below). A few OTUs may go over the 1%
   ambiguous-base limit for a target.

## Fixes

- **Consensus rule.** DECIPHER's `threshold` and `minInformation` were swapped, so any base carried by
  ≥ 25% of the reads could be called.
  - A position now needs **60%** of the reads to agree (**51%** for `--platform nanopore`); otherwise it
    is `N`. Gaps count as characters.
- **Partial sequences padded to full length.**
  - Indel correction used to pad a partial sequence with up to ~150 `N`s.
  - Now only the 0–2 terminal `N`s needed to keep the reading frame are kept, so a partial sequence keeps
    its real length and becomes NTS.
  - The amplicon length check on trimmed reads (above) also stops short fragments from concatemers and
    internal primer-like sites before clustering.
- **Indel correction (bip2), brought in line with MAP's correction step:**
  - An extra base just to the right of a homopolymer (`adjacent-L`) was located but never deleted, and
    the sequence got no flag. It is now deleted and flagged `autoedit`.
  - The alignment-only ("second-tier") suggestion now covers every unresolved indel, not just the first.
  - When `N`s are deleted to resolve part of a gap, only the remaining positions go on to the
    homopolymer step, and later deletions shift past the deleted `N`s.
  - A crash (`OverflowError`) on noisy single-read OTUs, seen on PacBio runs with `--minreads 1`.
  - `Error_Correction_Uncertain_Edits.fasta` no longer contains alignment gaps or lower-case letters.
  - A reference header without a readable translation table falls back to table 5 instead of crashing.
- **Failed steps now stop the run.** Before, a crash in indel correction left SINTAX and barcode inference
  running on an empty file, and the run "finished" with no OTUs. Now indel correction, chimera screening,
  SINTAX, barcode inference or the report failing ends the run with an `ERROR:` message.
- **PacBio read IDs.** IDs were cut at the first `_`, so every read of a SMRT cell got the same name. They
  are now kept up to the first whitespace, and reads in `OTU_Component_Reads/` and
  `Individual_Raw_Fastq_Files` can be traced back to the raw data.

## New

- **Run-wide chimera check on every platform.**
  - The de novo check over the OTU consensus sequences of all samples of a primer pair (until now ONT
    only) also runs for PacBio and Illumina.
  - It catches chimeras whose parents are in other wells.
  - Removed OTUs are listed in `…__chimeras_removed.txt`, and their component reads are deleted.
- **Identical OTUs are merged.** After indel correction, OTUs of the same sample with identical sequences
  are merged into the one with the most reads, so they no longer split reads or produce false ties. Merges
  are logged in `…__merged_OTUs.tsv`.
- **Support-first target selection.** Among a sample's candidate OTUs, those with ≥ 10% of the best
  candidate's reads come first. A low-read OTU with a deeper taxonomy match can no longer outrank the well's
  main barcode.
- **Nearest-neighbour BIN matching.**
  - The search now goes down to `--bin_search_id` (new flag, default 0.75).
  - New columns: `BIN_Hit` (the record ID) and `BIN_Match`.
- **Primer cocktails.** The Forward/Reverse Primer Sequence fields accept several comma-separated sequences.
  Every combination is searched for, and the reads are reported as one primer pair.
- **Whole-read length flags.** `--min_read_and_primer_length` / `--max_read_and_primer_length`, as in MAP.
- **Fuller `publication_metrics.txt`.** It now records every setting the run used (defaults included) and
  the reference files each primer pair used, e.g. which BOLDistilled release, so a run can be repeated from
  that file.
- **`compose.yaml` can pin a version.** `BIP_VERSION=1.2.0 BIP_DATA="$(pwd)" docker compose -f compose.yaml run ...`
  runs that version. Without `BIP_VERSION` it runs `latest`.

## Documentation

- README updated throughout
- The demo `parameters.xlsx` now uses 640 / 670 for Min / Max amplicon length, and its Instructions tab says
  these apply to trimmed reads.

