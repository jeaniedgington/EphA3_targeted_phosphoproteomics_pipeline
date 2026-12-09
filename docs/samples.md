# Samples, construct and run inventory

## The construct

`inputs/FKBP_EphA3.fasta` — a 531-residue FKBP–EphA3 fusion: an FKBP domain
(rapamycin-inducible dimerisation), a glycine–serine linker, then the EphA3
cytoplasmic region.

| | |
|---|---|
| total length | 531 aa |
| EphA3 block | construct residues **124–531** = EphA3 **576–983** (408 residues) |
| numbering | **EphA3 residue = construct position + 452** |
| tyrosines in the EphA3 block | **14** |
| tyrosines in the FKBP half | 3 (construct 30, 84, 86) — not kinase substrates of interest |

The 14 candidate phosphosites, and what this analysis can say about each.
"pY targeted" means a phosphorylated form of a peptide covering the site was on
an inclusion list; "quantified" means that form survived to the production
quantification tables.

| construct | EphA3 | region | pY targeted | quantified |
|---|---|---|---|---|
| 144 | **Y596** | juxtamembrane | no | — |
| 150 | **Y602** | juxtamembrane | AspN | **yes** (`DPHTYE`, 1+ and 2+) |
| 207 | Y659 | kinase | no | — |
| 249 | Y701 | kinase | trypsin | no |
| 284 | Y736 | kinase | trypsin | no |
| 290 | Y742 | kinase | AspN | no |
| 327 | **Y779** | activation loop | trypsin | **yes** (`VLEDDPEAAYTTR`, 2+) |
| 346 | Y798 | kinase | trypsin | no |
| 358 | Y810 | kinase | no | — |
| 368 | Y820 | kinase | no | — |
| 373 | Y825 | kinase | trypsin | no |
| 389 | Y841 | kinase | trypsin, AspN | no |
| 402 | Y854 | kinase | trypsin, AspN | no |
| 485 | **Y937** | SAM domain | trypsin, AspN | **yes** (`EIFTGVEYSSCDTIAK`, 2+) |

So 10 of the 14 sites were targeted in a phosphorylated form, and **three
yielded a quantified phosphopeptide: Y602, Y779 and Y937.** Four sites (Y596,
Y659, Y810, Y820) were never targeted as phospho, because no peptide covering
them was both predictable and detected in the preparatory screen.

A site reaching neither column is **not** evidence that it is unphosphorylated.
It means no peptide covering it passed quantification — a limit of the digest,
the inclusion list and the detection sensitivity.

Of the entries on the lists, 19 of 30 (trypsin) and 12 of 24 (AspN) reached the
production quantification tables.

Bovine serum albumin is present as a carrier protein and contributes the
reference peptides labelled `ALBU_BOVIN`. It is used as a retention-time and
acquisition-health anchor only, **never as a normaliser** — see the README.

## The kinase reaction

A single in-vitro kinase reaction on the purified construct was quenched at six
timepoints. Each quench was split across three S-trap preparations, digested,
and acquired as an independent LC-MS run.

| | |
|---|---|
| timepoints | no-ATP control, T0, 30 s, 90 s, 6 min, 60 min |
| preparations per timepoint | 3 |
| runs per protease | 18 |
| proteases | trypsin, AspN |
| total targeted runs | **36** |

**The three replicates are preparation replicates, not biological
replicates.** One reaction was split after quenching, so their spread measures
digestion, cleanup and instrument variability and nothing about biological
reproducibility. The reaction is n = 1. Any figure or table derived from this
analysis must not present replicate spread as biological error.

The no-ATP control is the zero point of every curve, and it is a measured zero:
its window is integrated like every other, so an absent phosphopeptide reports a
small area with a background, not a missing value.

## Acquisition

| | trypsin series | AspN series |
|---|---|---|
| run date prefix | 261119 | 261125 |
| run stem | `261119_EphA3_trypsin_<tp>_rep<n>_targeted_0_2uL` | `261125_EphA3_AspN_<tp>_rep<n>_targeted_1uL` |
| timepoint labels | `noATP T0 30sec 90sec 6min 60min` | `noATP T0 30s 90s 6min 60min` |
| on-column load | 0.2 µL | 1 µL |
| inclusion-list entries | 30 (peptidoform × charge) | 24 |

Note the timepoint labels differ between the two series (`30sec` vs `30s`); the
scripts carry both spellings in their run inventories rather than normalising
them, so a stem always matches the file on disk.

| | |
|---|---|
| instrument | Thermo Stellar (linear ion trap, `ITMS`) |
| instrument software | 1.0.4354 |
| acquisition | unscheduled targeted MS2 against the inclusion list |
| normalised collision energy | 24 (instrument setting) |
| run length | ~67 min |

Each run was acquired as an unscheduled targeted method: retention times from
the earlier column did not transfer, so every list entry is visited throughout
the run rather than in a scheduled window. One consequence matters downstream —
the MS2 scans addressed to a masses-only inclusion list carry **no precursor
charge**, so charge is re-derived in analysis rather than read from the scan.

A DIA acquisition was collected alongside each targeted run. It is not used in
the quantification path in this repository.

## Runs held out or flagged

Exclusions are recorded, never silently dropped. Every script writes the runs it
excluded, with the reason, to an `exclusions_<protease>.tsv`.

| run | status | reason |
|---|---|---|
| trypsin `90sec_rep3` | **carried, flagged** | compositional failure: the early/late intensity ratio is extreme relative to the other runs. It contributed to the analysis and is flagged in every output rather than removed, pending a decision. |

The AspN series has no exclusions.
