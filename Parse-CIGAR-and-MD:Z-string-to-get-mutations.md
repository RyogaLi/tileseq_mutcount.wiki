In this post, I would like to summary about how to get mutations from SAM file using CIGAR string and MD:Z string. 

CIGAR and MD:Z string in SAM file
---

1. How to read CIGAR string [Link](https://drive5.com/usearch/manual/cigar.html)
2. > MD:Z:[0-9]+(([A-Z]|\^[A-Z]+)[0-9]+)* String for mismatching positions.
The MD field aims to achieve SNP/indel calling without looking at the reference. For example, a string
‘10A5^AC6’ means from the leftmost reference base in the alignment, there are 10 matches followed
by an A on the reference which is different from the aligned read base; the next 5 reference bases are
matches followed by a 2bp deletion from the reference; the deleted sequence is AC; the last 6 bases are
matches. The MD field ought to match the CIGAR string.
3. Note that for MD:Z tag, it ignores insertions. We can combine these two to call mutations in a given read 

Parse MD:Z tag (without insertions)
---
* We can see if there is an insertion by checking the CIGAR tag
```python
## [(140, 'M'), (1, 'D'), (9, 'M')]
## 140^G9
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGGCCTTTGC
CTTGTCAATGTGAAGGGTGAAAACATCACCAATGCCCCTGAACTGCAGCCGAATGCTGTCACTTGGGGCATCTTCCCTGGGCGAGAGATCATCCAGCCCACCGTAGTGGATCCCGTCAGCTTCATGTTCTGGAAGGACGAGCCTTTGCC
```

