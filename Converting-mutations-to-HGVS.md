After we get mutations from the sam files, we want to convert the list of mutations for each read into hgvs format. Please read the other post regarding how to get mutations from sam files. 

How to read HGVS? - Notes from [Sequence Variant Nomenclature](https://varnomen.hgvs.org/)
---
#### DNA substitution
  > Substitution: a sequence change where, compared to a reference sequence, one nucleotide is replaced by one other nucleotide.
  Format: “prefix”“position_substituted”“reference_nucleotide””>”new_nucleotide”, e.g. g.123A>G
  “prefix” = reference sequence used = g.
  “position_substituted” = position nucleotide sustituted = 123
  “reference_nucleotide” = nucleotide at reference position = A
  ”>” = type of change is a substitution = >
  “new_nucleotide” = substituted nucleotide = G
##### Example

