After we get mutations from the sam files, we want to convert the list of mutations for each read into hgvs format. Please read the other post regarding how to get mutations from sam files. 

How to read HGVS? - Notes from [Sequence Variant Nomenclature](https://varnomen.hgvs.org/)
---
#### 1. DNA substitution
  > Substitution: a sequence change where, compared to a reference sequence, one nucleotide is replaced by one other nucleotide.

  > Format: “prefix”“position_substituted”“reference_nucleotide””>”new_nucleotide”, e.g. g.123A>G

  > “prefix” = reference sequence used = g.

  > “position_substituted” = position nucleotide sustituted = 123

  > “reference_nucleotide” = nucleotide at reference position = A

  > ”>” = type of change is a substitution = >

  > “new_nucleotide” = substituted nucleotide = G

**Example:** `c.[79G>T;96C>T]` `c.123=`

#### 2. Deletion
 > Deletion a sequence change where, compared to a reference sequence, one or more nucleotides are not present (deleted).
   Format: “prefix”“position(s)_deleted”“del”, e.g. g.123_127del
   “prefix” = reference sequence used = g.
   “position(s)_deleted” = position nucleotide or range of nucleotides deleted = 123_127
   “del” = type of change is a deletion = del 1

#### 3. Insertion


#### 4. Deletion-Insertion


Converting a list of mutations to HGVS
---
input mutations are 