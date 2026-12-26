# TP53 Cross-Policy Discordance Audit (Base R)

A lightweight, zero-dependency **base R** pre-screening and sensitivity-audit utility designed to quantify how ambiguous-base ('N') handling and variant-counting policies shift window-level risk classifications across aligned nucleotide sequences. Built as a reproducible methodological check alongside 'TP53' genomic analytics and multi-omics workflows.


## Background & Motivation

In computational genomics—particularly when inspecting transcript-level or targeted sequencing data such as 'TP53' ('ENST00000269305' / 'TP53-201')—early-stage triage scripts often rely on tacit preprocessing choices:
- Whether 'N' bases are masked before computing GC content or retained in the denominator.
- Whether mismatches involving 'N' are ignored (A/C/G/To nly) or counted as potential divergence.
- Whether fixed heuristics (GC% bounds, mismatch counts) silently drop low-quality windows or elevate sequencing artifacts into false-positive candidate lists.

When teams operate under tight compute budgets, legacy environments, or rapid QC checks, two seemingly minor conventions can produce **conflicting window priorities** from the exact same FASTA/aligned input. Rather than hiding that ambiguity inside a single aggregate score, this repository audits the **disagreement itself** and exports a structured triage ledger.


## What This Repo Actually Contributes (Scope & Novelty)

- **What it is:** A *pre-call / pre-triage discordance audit* that surfaces windows whose risk classification flips between a **strict** and a **lenient** policy, helping prioritize targeted re-sequencing, manual alignment/IGV review, or wet-lab validation resources.
- **What it is NOT:** It is **not** a replacement for read aligners (`BWA`, `minimap2`), haplotype/variant callers (`BCFtools`, `Freebayes`, `GATK`), structural domain annotations, or clinical pathogenicity frameworks (e.g., ACMG/AMP, ClinVar). Calling it a "novel variant caller" would be an overclaim; framing it as a **reproducible policy-sensitivity ledger** is accurate and defensible.

