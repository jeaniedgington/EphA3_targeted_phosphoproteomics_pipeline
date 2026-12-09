# Why these targets, and why these proteases

A targeted method measures only what its inclusion list asks for, so the list is
the single most consequential choice in the experiment. This document says how
the lists were arrived at. The lists themselves ship as
`inputs/targets_<protease>.parquet`; the script that generated them belongs to
the preparatory work and is not part of this pipeline.

## The site space

The construct is a 531-residue FKBP–EphA3 fusion whose EphA3 block spans
construct residues 124–531, i.e. EphA3 576–983 (**EphA3 residue = construct
position + 452**). That block contains **14 tyrosines**, and they are the entire
candidate space: nothing outside it is a site of interest, and the three
tyrosines in the FKBP half are not kinase substrates here.

Four of the 14 are the reason the experiment exists:

| site | why it matters |
|---|---|
| **Y596**, **Y602** | the juxtamembrane pair; phosphorylation here releases the autoinhibitory juxtamembrane segment and is the proximal activating event |
| **Y779** | the activation-loop tyrosine of the kinase domain |
| **Y937** | the SAM-domain site, implicated in downstream association rather than catalysis |

The list was built to interrogate these first and to cover as many of the
remaining ten as the digests allow. See [samples.md](samples.md) for the full
site table and which sites were reached.

## Protease choice

Trypsin and AspN were carried forward from a preparatory four-protease screen
(trypsin, chymotrypsin, AspN, GluC) run on the same construct. That screen
reached 87.5 % union coverage of the EphA3 block; GluC produced no usable digest
and was dropped, trypsin gave the broadest coverage, and AspN was retained
specifically because **it is the only one of the four that yields a tractable
peptide containing Y602** (`DPHTYE`). Chymotrypsin was the only route to Y596,
but only through peptides that *end* at the residue, which is a poor basis for
site localisation, and it was not carried into the time course.

The consequence is stated plainly because it bounds the result: **Y596 is not
measurable by this two-protease method.** Y602 is measurable by AspN alone.

## What is on a list, and why

Each list mixes four classes of entry. Every one is there for a reason that
survives into the analysis.

### 1. Tyrosine peptides as matched unmodified + phospho pairs

The pair is the design unit, not the phosphopeptide alone. The unmodified form
is abundant and reliably detected in every run, so it does two jobs the phospho
form cannot do for itself:

- it supplies the **retention anchor**. A phosphopeptide can be absent from the
  no-ATP control by design, so its retention time cannot be found by
  peak-picking in the runs where it is needed most. The unmodified partner is
  present in all of them.
- it is the **depletion channel**. If a site is being phosphorylated, its
  unmodified form should fall as the phospho form rises; measuring both makes
  that check available.

A phospho form quantified without its partner is not interpretable, so a pair is
added or neither is.

### 2. Non-tyrosine control peptides

Peptides from the same construct containing **no tyrosine at all**, so they
cannot respond to tyrosine-kinase activity whatever the reaction does. They do
double duty: they are the flat-line negative control, and they are the
**normalisation reference set** — see the normalisation decision in the README.

Using construct peptides rather than a spiked standard matters: they travel
through the same digestion and cleanup as the measurement, so they report the
load actually delivered.

### 3. BSA carrier peptides

Bovine serum albumin is present as a carrier. Its peptides are on the lists as
retention-time and acquisition-health anchors — they appear in every run at
useful intensity and confirm the method fired.

They are **not** normalisers, and this was tested rather than assumed: the
carrier's load response differs from the construct's (regression slope 1.33 for
trypsin, 0.85 for AspN), so normalising on it would inject error rather than
remove it. A carrier is not an internal standard.

### 4. Speculative in-silico entries

Tyrosine peptides predicted from regions of the construct that the preparatory
screen never observed were added at one charge each, flagged as speculative.
They cost little and occasionally recover a site that the screen missed.

## The rules that shaped the lists

Stated so that a reader can see where an entry came from:

- **Fully cleaved, detected peptides only** for the observed classes. A missed
  cleavage doubles the peptidoform space for no gain in site coverage.
- **Phosphorylation blocks cleavage after the tyrosine.** Where a peptide ends
  at a tyrosine, its phospho form is extended to the next cleavage site, because
  the unextended form cannot exist.
- Missed cleavages were counted under each protease's own specificity, and
  deliberately **not** under the search engine's broader rule, which would
  have admitted peptides the enzyme does not produce.
- Lists were filled to a **50-entry budget**, in priority order: pairs for the
  sites of interest, then controls and carrier anchors, then remaining detected
  peptides, then phospho forms at one charge lower.
- **Normalised collision energy 24**, chosen for this peptide class on the
  instrument.
- **Unscheduled acquisition.** Retention times from the earlier column did not
  transfer, so no entry carries a scheduled window. This is why retention-time
  alignment is a load-bearing step of the analysis rather than a formality, and
  why the inclusion-list scans carry no precursor charge.

## Both charge states of the Y602 phosphopeptide were acquired

`inputs/targets_AspN.parquet` carries `DPHTY[UNIMOD:21]E` — the Y602
phosphopeptide — at **two charge states, 1+ (*m/z* 841.276) and 2+
(*m/z* 421.142)**, and both reach the production tables.

This is worth stating explicitly because a 1+ precursor is unusual for a
targeted phosphopeptide method and invites the suspicion that the channel is an
artefact of extracting a mass that was never isolated. It is not. Both charges
have dedicated MS2 scans in every production run, with isolation windows of
1.400 Th centred on each precursor:

| form | isolation window | MS2 trace rows (one run) |
|---|---|---|
| 1+ | 840.576 – 841.976 | 20,250 (6,385 non-zero) |
| 2+ | 420.442 – 421.842 | 20,250 (9,159 non-zero) |

The 1+ entry is on the instrument method deliberately: `DPHTYE` is a short,
acidic peptide whose phosphorylated form distributes appreciable signal into the
singly charged state, and at six residues the 1+ precursor still falls inside
the scan range. Quantifying both charges and reporting them separately is
therefore a measurement, not a duplication — and it is why the Y602 result rests
on two independent precursor channels rather than one.
