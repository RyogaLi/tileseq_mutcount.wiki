In this post, I would like to summary about how to get mutations from SAM file using CIGAR string and MD:Z string. ALl the functions here can be found in the python script `locate_mut.py`

CIGAR and MD:Z string in SAM file
---

1. How to read CIGAR string [Link](https://drive5.com/usearch/manual/cigar.html)
2. > MD:Z:[0-9]+(([A-Z]|\^[A-Z]+)[0-9]+)* String for mismatching positions.
The MD field aims to achieve SNP/indel calling without looking at the reference. For example, a string
‘10A5^AC6’ means from the leftmost reference base in the alignment, there are 10 matches followed
by an A on the reference which is different from the aligned read base; the next 5 reference bases are
matches followed by a 2bp deletion from the reference; the deleted sequence is AC; the last 6 bases are
matches. The MD field ought to match the CIGAR string.
3. For MD:Z tag, it ignores insertions. We can combine these two to call mutations in a given read 

The output contains 3 types of mutaitons 
---
1. Insertion: [ref_base|inserted_bases|ins]
2. Deletion: [ref_base|deleted_bases|del]
3. SNP: [ref_base|ref_pos|alt_base]

Parse MD:Z tag (without insertions)
---
* We can see if there is an insertion by checking the CIGAR tag
* Note here all the coordinates in output list are 1-based

1. In this example, base 141 was deleted. that would convert to the reference base 1939
```python
Example 1:
## cigar -- [(140, 'M'), (1, 'D'), (9, 'M')]
## MD:Z  -- 140^G9
# reference read
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGGCCTTTGC
# sam read pos: 1799
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGCCTTTGCC
# mutations: ['1939|G|del']
```

2. In this example, base 124 was deleted, 5bp after that, 3 bases were changed (ref:TGG)
```
Example 2: 
## cigar -- [(123, 'M'), (1, 'D'), (27, 'M')]
## MD:Z  -- 123^A5T0G0G19
# reference read
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGGCCTTTGCC
# sam read - pos: 1799
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCTGTTCGTTAAGGACGAGGCCTTTGCCC
# mutations: ['1922|A|del', 'T|1928|G', 'G|1929|T', 'G|1930|T']
```

3. In this example, base 69 was changed from `C` to `A`, followed by 73 bases match and 1bp deletion
```
Example 3: 
## CIGAR -- [(142, 'M'), (1, 'D'), (7, 'M')]
## MDZ   -- 68C73^C7
# reference read
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGGCCTTTGCC
# sam read - pos: 1799
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGAATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGGCTTTGCC
# mutations: ['C|1867|A', '1941|C|del']
```

* how to divide CIGAR into a list of tuples
```python
# can also do it with re
import cigar
CIGAR = "142M1D7M"
cigar_list = list(cigar.Cigar(CIGAR).items())
print(cigar_list)
# [(142, 'M'), (1, 'D'), (7, 'M')]
```

```python
def parse_mdz(cigar, mdz_raw, ref, read, pos, qual):
  """
  cigar: CIGAR string from SAM file [(142, 'M'), (1, 'D'), (7, 'M')]
  mdz: MD:Z:tag from SAM file '68C73^C7'
  ref: Reference sequence (template sequence) 
  read: Read from SAM file
  read_pos: Mapping position of this read. Where the first base maps to
  qual: Quality score sequence of this read
        
  Get mutation from MD:Z string
  Insertions are not represented by MD:Z tag
  Insertions are processed from CIGAR string
  """
  # check soft clipped bases
  # soft clipped means that the bases on the read were clipped when mapping
  clip = 0
  # We can use this to adjust the starting point of the sequence 
  # remove soft clipped bases and adjust for location 
  if cigar[0][1] =="S": # it always occurs in the beginning or at the end
     # adjust read position
     clip += cigar[0][0]

  # user regular expression to split the MD:Z string into chunks with mutations
  # i.e `13C14^T4T0G46` -- ['13C', '14^T', '4T', '0G']
  mdz = re.findall('.*?[.ATCG]+', mdz_raw)
  r = re.compile("([0-9]+)([a-zA-Z\^]+)")

  read_pos = 0 + clip # track positions on the read, it starts after the clipped region
  mut_list = [] # store mutations 
  deleted_len = 0 # track number of bases that were deleted
  for i in mdz: # parsing the read from left to right
      # for each item in the MD:Z string 
      # split the item into number and letter
      m = r.match(i)
      match_len = int(m.group(1))
      base = m.group(2)
      if "^" not in base:
         # this means a single nt change
         # base = reference base
         # pos+read_pos-clip = read starting point + # of bp mapped since that point - clipped base (because they are not on reference sequence)
         # read_pos-deleted_len = # of bases mapped since the beginnig of this read - number of bases deleted
         read_pos += match_len # update read position as we are moving to the right
         mut_list.append(base+"|"+str(pos+read_pos-clip)+"|"+read[read_pos-deleted_len])
         read_pos += 1
      else: # deletion
         read_pos += match_len # update read position as we are moving to the right
         # pos+read_pos-clip = read starting point + # of bp mapped since that point - clipped base (because they are not on reference sequence)
         # base[1:] = bases that were deleted
         mut_list.append(str(pos+read_pos-clip)+"|"+base[1:]+"|del")
         # update number of deleted bases
         deleted_len += len(base[1:])
         read_pos += len(base[1:])

   return mut_list

```

Parse MD:Z tag (with insertions)
---
* In this case, we need to parse CIGAR string with MD:Z tag
* For example, 
```
## CIGAR -- [(11, 'M'), (1, 'D'), (92, 'M'), (1, 'I'), (3, 'M'), (1, 'D'), (42, 'M')]
## MD:Z  -- 11^G95^G42
# reference read
# CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGGCCTTTGC
# sam read - pos: 1799
# CTTGTCAATGTAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAAGTGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGGCCTTTGCC
```

My approach is to get the insertion position and length first and store them into a list of lists. We can obtain this information by looking at the CIGAR string. In the example above, the insertion happened after the reference base `103(11+92)`

```python
# check CIGAR string and get a list contains the insertion position and inserted length

```


