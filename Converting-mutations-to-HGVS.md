After we get mutations from the sam files, we want to convert the list of mutations for each read into hgvs format. Please read the other post regarding how to get mutations from sam files. 

How to read HGVS? - Notes from [Sequence Variant Nomenclature](https://varnomen.hgvs.org/)
---
#### 1. DNA substitution
  > Substitution: a sequence change where, compared to a reference sequence, one nucleotide is replaced by one other nucleotide.

**Format:** “prefix”“position_substituted”“reference_nucleotide””>”new_nucleotide”

**Example:** `c.[79G>T;96C>T]` `c.123=`

#### 2. Deletion
 > Deletion: a sequence change where, compared to a reference sequence, one or more nucleotides are not present (deleted).

**Format:** “prefix”“position(s)_deleted”“del”, e.g. g.123_127del

**Example:** `c.3921del` `c.720_991del`

#### 3. Insertion
 > Insertion: a sequence change where, compared to the reference sequence, one or more nucleotides are inserted and where the insertion is not a copy of a sequence immediately 5'

**Format:** “prefix”“positions_flanking”“ins”“inserted_sequence”, e.g. g.123_124insAGC

**Example:** `c.169_170insA` `c.240_241insAGG`

#### 4. Deletion-Insertion
 > Deletion-insertion (delins): a sequence change where, compared to a reference sequence, one or more nucleotides are replaced by one or more other nucleotides and which is not a substitution, inversion or conversion.

 > Two variants separated by one or more nucleotides should preferably be described individually and not as a “delins”
exception: two variants separated by one nucleotide, together affecting one amino acid, should be described as a “delins” (e.g. c.142_144delinsTGG (p.Arg48Trp)).

**Format:** “prefix”“position(s)_deleted”“delins”“inserted_sequence”, e.g. g.123_127delinsAG

**Example:** `c.142_144delinsTGG`


Converting a list of mutations to HGVS
---

Input mutations are in the format: `[ref_base|ref_pos|alt_base] (for SNP)` `[ref_pos|ref_base|del] (For deletion)` `[ref_pos|ins_base|ins] (for insertion)`
