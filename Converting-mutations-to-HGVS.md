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

Pseudo code for converting SNP

```python
mut = [] # output mutations
concec_pos = []
combined_bases = ""
while i in range(len(mut_list)):
  ref_pos = int(mut_list[i][0])
  ref = mut_list[i][1]
  alt = mut_list[i][2]
  if concec_pos == []:
    concec_pos.append(mut_list[i])
    combined_bases += alt
  else:
    # check if this item is within the range for delins
    if mut_list[i] <= concec_pos[0] + 2:
      # update posisiton in concec_pos
      concec_pos[-1] = mut_list[i]
      # updata bases in combined_bases
      combined_bases += ref_seq[concec_pos[0]:mut_list[i]]
    else:
      # convert concec_pos into hgvs
      to_hgvs(concec_pos, combined_bases, mut)
      # update concec_pos with this position
      concec_pos = [mut_list[i]]
      combined_bases = alt

if concec_pos != []: # check if all the mutations are converted
  to_hgvs(concec_pos, combined_bases, mut)
```

Pseudocode for insertion and deletion 
* We need to keep track the most recent insertion or deletion happened 
* If the most recent ins/del happened within 2 bp before the current mutation we record this mutation
* Else we output ins and del separately

* Tricky part: what about consecutive ins del ins del... 

```python
if a given mutation is a deletion:
  # case 1: this is an independent deletion
  # we can output the hgvs string for this deletion and move to the next item
  hgvs = ***_***del

  # case 2: this is co-occurring with insertions within 2bp
  # the final hgvs would be delins
  # Example 1: 
  # Ref: 
```
