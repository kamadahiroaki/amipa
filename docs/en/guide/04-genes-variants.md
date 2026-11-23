# Genes and variants

[日本語](../../ja/guide/04-genes-variants.md)

Gene bands per haplotype, what the outlines mean, and variants at the base level.

## Gene bands

Height: CDS, exon, UTR; thin line: intron. The reference shows all isoforms; other haplotypes show the one projected transcript.

## What the outlines mean

Red: possible loss of function. Orange dotted: differs from the reference but most haplotypes agree. None: not judged (partial etc.).

When the preprocessing computed sequence effects, the outline comes from two measures.

- Sequence differences: the reference transcript (MANE Select etc.) is projected onto the haplotype, its CDS is aligned to the reference CDS, and each codon is classified (synonymous, missense, stop gained, stop lost, start lost, in-frame insertion or deletion, frameshift).
- The haplotype's own annotation (when per-haplotype annotation such as HPRC CAT exists): its transcript is translated and checked for start, stop, internal stops and length.

Solid red: loss of function by sequence (start lost, stop gained that leaves the protein shorter than 90% of the reference, or a frameshift not restored within 20 codons), and the haplotype's own annotation is also broken or absent. Dotted red: loss of function by sequence, but the haplotype's own annotation keeps an open reading frame (the annotation moved exon boundaries).

Ticks inside a gene mark the differences. Orange: missense; blue: in-frame insertion or deletion; red: stop gained, frameshift, start lost; purple: stop lost; gray dot: synonymous (only when one codon is at least 2 pixels wide). Faint ticks are differences carried by most haplotypes (the reference is the minority). Hover shows counts per type and the first few positions (such as p.R267*).

## Switching between annotation and projection

Choose in Tracks, Genes, Source. Annotation: each haplotype's own annotation (haplotypes without one show the reference projection). Projection: the reference projected onto every haplotype. Both: each row shows the annotation (upper) and the projection (lower); the projection lane appears only for annotated haplotypes. Projections onto annotated haplotypes are made only when the preprocessing is run with `--gene-sets annot,proj`.

## Variants at the base level

Click a column header to sort rows by the base at that site.
